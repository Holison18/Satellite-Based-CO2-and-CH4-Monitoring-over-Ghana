"""
experiment9_cross_instrument.py

Experiment 9: same-gas cross-instrument comparison. Which instrument is the
best basis for Ghana XCO2 and for Ghana XCH4?

Compared within each gas only (CO2: OCO-2, OCO-3, GOSAT, GOSAT-2;
CH4: TROPOMI, GOSAT, GOSAT-2), on QC-passed soundings, along four axes:

  1. Sampling   -- overpass days with data, revisit gap, months covered,
                   wet-season share of days, admin-1 regions reached
                   (>= MIN_REGION_DAYS overpass days).
  2. Precision  -- median reported 1-sigma retrieval uncertainty.
  3. Agreement  -- collocated paired differences against the densest
                   instrument of that gas (OCO-2 for CO2, TROPOMI for CH4),
                   plus every other instrument pair so no single reference
                   decides the verdict. Paired differences are averaged to
                   one value per target overpass day, and CIs resample days
                   (same pseudoreplication logic as Experiments 2 and 4).
                   Drift = slope of the daily paired difference vs time.
  4. Trend      -- growth rate from daily means fitted with a linear trend +
                   annual and semi-annual harmonics, compared with NOAA's
                   global-mean annual increase over 2019-2025.

Collocation: each target sounding is averaged into a (day, 0.25 deg cell)
unit; the matched reference value is the mean of all reference soundings
within COLOC[gas] = (+/- days, radius km) of that unit. Windows are chosen
per gas (CH4 has daily TROPOMI coverage, so can be tight); the sensitivity
grid SENS_WINDOWS is printed and saved so the choice can be challenged.

Outputs:
  - data/processed/covariates/cross_instrument_metrics.csv
  - data/processed/covariates/cross_instrument_pairs.csv
  - data/processed/covariates/cross_instrument_sensitivity.csv
  - figures/fig14_cross_instrument_co2.png (+ .svg)
  - figures/fig15_cross_instrument_ch4.png (+ .svg)
  - figures/fig16_instrument_scorecard.png (+ .svg)
"""

import os
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
import matplotlib.dates as mdates
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.dirname(HERE)
DATA_DIR = os.path.join(ROOT_DIR, "data", "processed")
COV_DIR = os.path.join(DATA_DIR, "covariates")

sys.path.insert(0, ROOT_DIR)
from figstyle import apply_style, save_figure, place_legend, zero_line, INK, MUTED, GRID  # noqa: E402
from experiment2_seasonal_retention import season_of  # noqa: E402  (same season definition)
from experiment3_regional_variation import load_ghana_regions, assign_region  # noqa: E402

PRODUCTS = {"CO2": ["OCO-2", "OCO-3", "GOSAT", "GOSAT-2"],
            "CH4": ["TROPOMI", "GOSAT", "GOSAT-2"]}
REFERENCE = {"CO2": "OCO-2", "CH4": "TROPOMI"}
UNIT = {"CO2": "ppm", "CH4": "ppb"}
GAS_TEX = {"CO2": "CO$_2$", "CH4": "CH$_4$"}
COLOC = {"CO2": (3, 300), "CH4": (0, 50)}  # (+/- days, km)
SENS_WINDOWS = {"CO2": [(0, 100), (0, 300), (1, 300), (3, 300), (3, 500), (7, 500)],
                "CH4": [(0, 25), (0, 50), (0, 100), (1, 100), (3, 300)]}
# NOAA GML global-mean annual increase, 2019-2025 (co2_gr_gl.txt / ch4_gr_gl.txt,
# fetched 2026-09-28): mean and min-max over those seven years.
NOAA_GROWTH = {"CO2": dict(mean=2.57, lo=2.06, hi=3.76), "CH4": dict(mean=10.93, lo=5.14, hi=17.70)}
# Estimator plotted in panel (e): "harm" = linear + annual/semi-annual harmonics on daily
# means (day-bootstrap 95% CI); "dlm" = local-linear-trend DLM on monthly means (Section 3.3).
TREND_ESTIMATOR = {"CO2": "harm", "CH4": "dlm"}
PERIOD = pd.period_range("2019-01", "2026-06", freq="M")  # months any product could cover
MIN_REGION_DAYS = 3
N_BOOT = 2000
CELL_DEG = 0.25

# Sensor palette validated colourblind-safe across all pairs (dataviz
# validate_palette.js --pairs all); keep in sync with generate_paper_figures.py.
STYLE = {"OCO-2": ("#1268CE", "s"), "OCO-3": ("#D5595F", "^"), "GOSAT": ("#884A07", "o"),
         "GOSAT-2": ("#A681CB", "D"), "TROPOMI": ("#388A12", "s")}
# Diverging: Experiment 2's validated poles (CVD dE 22.7) through a neutral grey.
DIVERGING = LinearSegmentedColormap.from_list("div", ["#2C5E9E", "#F3F4F6", "#B86E14"])


# ---------------------------------------------------------------- data

def load_passed(product: str, gas: str) -> pd.DataFrame:
    df = pd.read_parquet(os.path.join(DATA_DIR, f"{product}_{gas}_ghana.parquet"),
                         columns=["lat", "lon", "time", "value", "uncertainty", "quality_pass"])
    df = df[df["quality_pass"]].drop(columns="quality_pass").reset_index(drop=True)
    df["time"] = pd.to_datetime(df["time"])
    df["day"] = df["time"].dt.normalize()
    return df


def frac_year(ts) -> np.ndarray:
    ts = pd.DatetimeIndex(ts)
    start = pd.to_datetime(ts.year.astype(str) + "-01-01")
    length = np.where(ts.is_leap_year, 366.0, 365.0)
    return ts.year + (ts - start).days / length


def haversine_km(lat1, lon1, lat2, lon2):
    r = np.pi / 180
    a = (np.sin((lat2 - lat1) * r / 2) ** 2
         + np.cos(lat1 * r) * np.cos(lat2 * r) * np.sin((lon2 - lon1) * r / 2) ** 2)
    return 6371.0 * 2 * np.arcsin(np.sqrt(a))


# ---------------------------------------------------------------- metrics

def sampling_metrics(df: pd.DataFrame, regions) -> dict:
    days = pd.Series(np.sort(df["day"].unique()))
    gaps = days.diff().dt.days.dropna()
    months = df["time"].dt.to_period("M").unique()
    wet = sum(season_of(d.month) == "Wet" for d in days)
    tagged = assign_region(df[["lat", "lon", "day"]], regions)
    region_days = tagged.groupby("region")["day"].nunique()
    return dict(
        soundings=len(df), days=len(days),
        median_gap=float(gaps.median()), p90_gap=float(gaps.quantile(0.9)), max_gap=int(gaps.max()),
        months_covered_pct=100.0 * len(set(months) & set(PERIOD)) / len(PERIOD),
        wet_day_pct=100.0 * wet / len(days),
        regions_reached=int((region_days >= MIN_REGION_DAYS).sum()),
        median_uncertainty=float(df["uncertainty"].median()),
    )


def collocate(tgt: pd.DataFrame, ref: pd.DataFrame, dt_days: int, rad_km: float) -> pd.Series:
    """Paired difference (target - reference), one value per target overpass day."""
    units = (tgt.assign(cy=np.floor(tgt["lat"] / CELL_DEG), cx=np.floor(tgt["lon"] / CELL_DEG))
             .groupby(["day", "cy", "cx"])
             .agg(lat=("lat", "mean"), lon=("lon", "mean"), value=("value", "mean"))
             .reset_index())
    ref_by_day = {d: g[["lat", "lon", "value"]].to_numpy("float64") for d, g in ref.groupby("day")}
    window = pd.to_timedelta(np.arange(-dt_days, dt_days + 1), unit="D")
    out = []
    for u in units.itertuples(index=False):
        parts = [ref_by_day[d] for d in u.day + window if d in ref_by_day]
        if not parts:
            continue
        r = np.vstack(parts)
        near = haversine_km(u.lat, u.lon, r[:, 0], r[:, 1]) <= rad_km
        if near.any():
            out.append((u.day, u.value - r[near, 2].mean()))
    if not out:
        return pd.Series(dtype="float64")
    return pd.DataFrame(out, columns=["day", "diff"]).groupby("day")["diff"].mean()


def summarize_pairs(d: pd.Series, seed: int = 0) -> dict:
    """Mean paired difference and drift, with day-level bootstrap CIs."""
    rng = np.random.default_rng(seed)
    v = d.to_numpy()
    t = frac_year(d.index) - 2022.0
    idx = rng.integers(0, len(v), size=(N_BOOT, len(v)))
    boot_mean = v[idx].mean(1)
    slopes = np.array([np.polyfit(t[i], v[i], 1)[0] for i in idx if np.ptp(t[i]) > 0])
    return dict(n_days=len(v), mean=v.mean(), ci_lo=np.percentile(boot_mean, 2.5),
                ci_hi=np.percentile(boot_mean, 97.5), sd=v.std(ddof=1),
                drift=np.polyfit(t, v, 1)[0], drift_lo=np.percentile(slopes, 2.5),
                drift_hi=np.percentile(slopes, 97.5))


def growth_rate(df: pd.DataFrame, seed: int = 0) -> dict:
    """Linear trend + annual/semi-annual harmonics fitted to daily means; the
    harmonics stop an uneven dry/wet-season sampling mix aliasing into slope."""
    daily = df.groupby("day")["value"].mean()
    t = frac_year(daily.index) - 2022.0
    X = np.column_stack([np.ones_like(t), t,
                         np.sin(2 * np.pi * t), np.cos(2 * np.pi * t),
                         np.sin(4 * np.pi * t), np.cos(4 * np.pi * t)])
    y = daily.to_numpy()
    beta = np.linalg.lstsq(X, y, rcond=None)[0]
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(y), size=(N_BOOT, len(y)))
    boot = np.array([np.linalg.lstsq(X[i], y[i], rcond=None)[0][1] for i in idx])
    resid_sd = np.std(y - X @ beta, ddof=X.shape[1])
    return dict(growth=beta[1], growth_lo=np.percentile(boot, 2.5),
                growth_hi=np.percentile(boot, 97.5), resid_sd=resid_sd)


def dlm_growth(df: pd.DataFrame) -> dict:
    """Dynamic linear model (local linear trend + 12-month harmonic seasonal, 2
    harmonics) fitted by maximum likelihood to monthly means of the daily means.
    Growth = time-averaged smoothed slope; SE = time-averaged pointwise smoothed
    slope SE (1 SE; 95% CI = +/-1.96 SE). This is the estimator whose interval is
    reported as DLM +/- 2.3 ppb/yr for TROPOMI in Section 3.3. Missing months are
    handled by the Kalman filter."""
    import statsmodels.api as sm
    import warnings
    mon = df.groupby(df["time"].dt.to_period("M"))["value"].mean()
    mon = mon.reindex(pd.period_range(mon.index.min(), mon.index.max(), freq="M"))
    m = sm.tsa.UnobservedComponents(mon.to_numpy("float64"), level="local linear trend",
                                    freq_seasonal=[{"period": 12, "harmonics": 2}])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = m.fit(disp=False, maxiter=500)
    slope = r.smoothed_state[1] * 12.0  # per month -> per year
    with np.errstate(invalid="ignore"):  # tiny negative variance when the fit is degenerate -> NaN
        se = np.sqrt(r.smoothed_state_cov[1, 1]) * 12.0
    g, s = float(np.mean(slope)), float(np.mean(se))
    return dict(dlm_growth=g, dlm_se=s, dlm_lo=g - 1.96 * s, dlm_hi=g + 1.96 * s)


def run_gas(gas: str, regions):
    data = {p: load_passed(p, gas) for p in PRODUCTS[gas]}
    ref = REFERENCE[gas]
    metrics, pair_rows, sens_rows, paired = [], [], [], {}

    for p, df in data.items():
        m = dict(gas=gas, product=p, **sampling_metrics(df, regions), **growth_rate(df),
                 **dlm_growth(df))
        if p != ref:
            d = collocate(df, data[ref], *COLOC[gas])
            paired[p] = d
            s = summarize_pairs(d)
            m.update({f"vs_ref_{k}": v for k, v in s.items()})
        metrics.append(m)
        print(f"  {gas} {p}: {m['days']} days, growth {m['growth']:.2f} "
              f"[{m['growth_lo']:.2f}, {m['growth_hi']:.2f}] {UNIT[gas]}/yr"
              + (f", vs {ref} {m['vs_ref_mean']:+.2f} [{m['vs_ref_ci_lo']:+.2f}, "
                 f"{m['vs_ref_ci_hi']:+.2f}] (n={m['vs_ref_n_days']} d)" if p != ref else ""))

    # Every pair, the sparser instrument (fewer days) as target so each of its
    # overpasses searches the denser one; sign reported as row - column.
    prods = PRODUCTS[gas]
    for i, a in enumerate(prods):
        for b in prods[i + 1:]:
            tgt, other = (a, b) if data[a]["day"].nunique() <= data[b]["day"].nunique() else (b, a)
            d = collocate(data[tgt], data[other], *COLOC[gas])
            if len(d) < 3:
                continue
            s = summarize_pairs(d)
            pair_rows.append(dict(gas=gas, target=tgt, other=other, **s))

    for p in prods:
        if p == ref:
            continue
        for dt, rad in SENS_WINDOWS[gas]:
            d = collocate(data[p], data[ref], dt, rad)
            if len(d) >= 3:
                s = summarize_pairs(d)
                sens_rows.append(dict(gas=gas, product=p, reference=ref, dt_days=dt, radius_km=rad,
                                      n_days=s["n_days"], mean=s["mean"], ci_lo=s["ci_lo"],
                                      ci_hi=s["ci_hi"], sd=s["sd"]))
    return data, pd.DataFrame(metrics), pd.DataFrame(pair_rows), pd.DataFrame(sens_rows), paired


# ---------------------------------------------------------------- plotting

def signed(v: float, fmt: str = ".1f") -> str:
    """Signed number with a true minus sign, matching matplotlib's tick labels."""
    return f"{v:+{fmt}}".replace("-", "−")


def set_style():
    apply_style(font_size=8)
    plt.rcParams.update({"xtick.major.size": 3, "ytick.major.size": 3})


def tidy(ax, tag, grid_axis="y"):
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    ax.grid(axis=grid_axis, color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    ax.text(0.0, 1.03, f"({tag})", transform=ax.transAxes, fontsize=9, fontweight="bold",
            ha="left", va="bottom")


def save(fig, name):
    save_figure(fig, os.path.splitext(name)[0])


def plot_gas(gas, data, metrics, pairs, paired, out_name):
    unit, ref = UNIT[gas], REFERENCE[gas]
    prods = PRODUCTS[gas]
    others = [p for p in prods if p != ref]
    met = metrics.set_index("product")

    fig = plt.figure(figsize=(7.4, 8.4))
    gs = fig.add_gridspec(3, 2, height_ratios=[1.05, 1, 1], hspace=0.5, wspace=0.32)

    # (a) monthly mean of daily means; gaps break the line
    ax = fig.add_subplot(gs[0, :])
    idx = pd.period_range("2019-01", "2026-09", freq="M")
    for p in prods:
        col, mk = STYLE[p]
        daily = data[p].groupby("day")["value"].mean()
        monthly = daily.groupby(daily.index.to_period("M")).mean().reindex(idx)
        x = idx.to_timestamp() + pd.Timedelta(days=14)
        ax.plot(x, monthly.values, color=col, lw=1.0, marker=mk, ms=3.2, mec="white", mew=0.4,
                label=f"{p} ({met.loc[p, 'days']:,} days)", zorder=3 if p == ref else 4)
    ax.set_ylabel(f"Monthly mean X{GAS_TEX[gas]} ({unit})")
    ax.xaxis.set_major_locator(mdates.YearLocator())
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%Y"))
    tidy(ax, "a")
    ax_a = ax

    # (b) paired differences vs reference: per-day dots + mean with 95% CI
    ax = fig.add_subplot(gs[1, 0])
    rng = np.random.default_rng(1)
    for i, p in enumerate(others):
        col, mk = STYLE[p]
        d = paired[p]
        y = -i + rng.uniform(-0.18, 0.18, len(d))
        ax.scatter(d.values, y, s=9, color=col, marker=mk, alpha=0.45, lw=0, zorder=2)
        m = met.loc[p]
        ax.errorbar(m["vs_ref_mean"], -i - 0.34,
                    xerr=[[m["vs_ref_mean"] - m["vs_ref_ci_lo"]], [m["vs_ref_ci_hi"] - m["vs_ref_mean"]]],
                    fmt=mk, color=INK, mfc=col, mec=INK, ms=6, mew=0.7, elinewidth=1.1, capsize=0, zorder=4)
        ax.annotate(f"{signed(m['vs_ref_mean'])} {unit}", (m["vs_ref_ci_hi"], -i - 0.34),
                    xytext=(9, 0), textcoords="offset points", va="center", fontsize=7, color=INK)
    zero_line(ax, axis="x")
    ax.set_yticks([-i for i in range(len(others))])
    ax.set_yticklabels([f"{p}\n{int(met.loc[p, 'vs_ref_n_days'])} days" for p in others], fontsize=7.5)
    ax.set_ylim(-len(others) + 0.4, 0.45)
    dt, rad = COLOC[gas]
    ax.set_xlabel(f"Target − {ref} ({unit}), per overpass day\n"
                  f"(collocated ±{dt} d, ≤{rad} km; bar = mean, 95% CI)")
    tidy(ax, "b", grid_axis="x")

    # (c) the same differences through time, with a linear drift fit
    ax = fig.add_subplot(gs[1, 1])
    for p in others:
        col, mk = STYLE[p]
        d = paired[p]
        ax.scatter(d.index, d.values, s=9, color=col, marker=mk, alpha=0.55, lw=0, label=p)
        t = frac_year(d.index)
        b1, b0 = np.polyfit(t, d.values, 1)
        tt = np.linspace(t.min(), t.max(), 20)
        xx = pd.to_datetime([f"{int(v)}-01-01" for v in tt]) + pd.to_timedelta((tt % 1) * 365.25, unit="D")
        ax.plot(xx, b0 + b1 * tt, color=col, lw=1.6, zorder=3)
    zero_line(ax)
    ax.xaxis.set_major_locator(mdates.YearLocator(2))
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%Y"))
    ax.set_ylabel(f"Target − {ref} ({unit})")
    tidy(ax, "c")
    ax_c = ax

    # (d) every instrument pair: mean difference row - column
    ax = fig.add_subplot(gs[2, 0])
    n = len(prods)
    mat = np.full((n, n), np.nan)
    ndays = np.zeros((n, n), dtype=int)
    for r in pairs.itertuples():
        i, j = prods.index(r.target), prods.index(r.other)
        mat[i, j], mat[j, i] = r.mean, -r.mean
        ndays[i, j] = ndays[j, i] = r.n_days
    lim = np.nanmax(np.abs(mat)) if np.isfinite(mat).any() else 1.0
    # aspect="auto": fill the grid cell so (d)'s left edge and letter line up with (b) above
    ax.imshow(np.ma.masked_invalid(mat), cmap=DIVERGING, norm=TwoSlopeNorm(0, -lim, lim), aspect="auto")
    for i in range(n):
        for j in range(n):
            if i == j:
                ax.text(j, i, "—", ha="center", va="center", color=MUTED, fontsize=8)
            elif np.isfinite(mat[i, j]):
                ink = "white" if abs(mat[i, j]) > 0.6 * lim else INK  # keep contrast on dark cells
                ax.text(j, i, f"{signed(mat[i, j])}\n{ndays[i, j]} d", ha="center", va="center",
                        color=ink, fontsize=7, linespacing=1.1)
            else:
                ax.text(j, i, "n/a", ha="center", va="center", color=MUTED, fontsize=7)
    ax.set_xticks(range(n))
    ax.set_xticklabels(prods, fontsize=7.5)
    ax.set_yticks(range(n))
    ax.set_yticklabels(prods, fontsize=7.5)
    ax.tick_params(length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.set_xlabel(f"Row − column, mean paired difference ({unit})")
    ax.text(0.0, 1.03, "(d)", transform=ax.transAxes, fontsize=9, fontweight="bold", ha="left", va="bottom")

    # (e) growth rate vs NOAA global
    ax = fig.add_subplot(gs[2, 1])
    noaa = NOAA_GROWTH[gas]
    ax.axvspan(noaa["lo"], noaa["hi"], color=GRID, zorder=0, lw=0)
    ax.axvline(noaa["mean"], color=MUTED, lw=1.0, ls="--", zorder=1)
    for i, p in enumerate(prods):
        col, mk = STYLE[p]
        m = met.loc[p]
        k = "dlm_" if TREND_ESTIMATOR[gas] == "dlm" else ""
        g, lo, hi = (m["dlm_growth"], m["dlm_lo"], m["dlm_hi"]) if k else (m["growth"], m["growth_lo"], m["growth_hi"])
        ax.errorbar(g, -i, xerr=[[g - lo], [hi - g]],
                    fmt=mk, color=col, mec=INK, mew=0.6, ms=6, elinewidth=1.3, capsize=0, zorder=3)
    ax.set_yticks([-i for i in range(len(prods))])
    ax.set_yticklabels(prods, fontsize=7.5)
    ax.set_ylim(-len(prods) + 0.4, 1.05)
    est = ("DLM trend, 95% CI (±1.96 SE)" if TREND_ESTIMATOR[gas] == "dlm"
           else "harmonic-regression trend, 95% CI")
    ax.set_xlabel(f"Growth rate ({unit} yr$^{{-1}}$)\n{est}")
    ax.text(noaa["mean"], 1.0, " NOAA global 2019–25:\n dashed = mean, shaded = annual range",
            fontsize=6.5, color=MUTED, va="top", ha="left")
    tidy(ax, "e", grid_axis="x")

    place_legend(ax_a, fontsize=7, ncol=2)
    place_legend(ax_c, fontsize=7, markerscale=1.4)
    save(fig, out_name)


def plot_scorecard(metrics: pd.DataFrame):
    """Small multiples: one row per gas, one column per metric, products as rows."""
    cols = [("days", "Overpass days\nwith data (log)", None, "higher"),
            ("median_gap", "Median revisit\ngap (days)", None, "lower"),
            ("wet_day_pct", "Wet-season share\nof days (%)", 58.3, "closer to 58%"),
            ("regions_reached", f"Regions with ≥{MIN_REGION_DAYS}\noverpass days (of 16)", 16, "higher"),
            ("median_uncertainty", "Median reported\n1σ uncertainty", None, "lower"),
            ("abs_bias", "|Bias| vs densest\ninstrument, 95% CI", 0, "lower")]
    fig, axes = plt.subplots(2, len(cols), figsize=(10.4, 3.9),
                             gridspec_kw=dict(height_ratios=[4, 3], hspace=0.75, wspace=0.55))
    for r, gas in enumerate(("CO2", "CH4")):
        sub = metrics[metrics["gas"] == gas].set_index("product").loc[PRODUCTS[gas]]
        ys = -np.arange(len(sub))
        for c, (key, label, refline, better) in enumerate(cols):
            ax = axes[r, c]
            for y, (p, m) in zip(ys, sub.iterrows()):
                col, mk = STYLE[p]
                if key == "abs_bias":
                    if p == REFERENCE[gas]:
                        ax.text(0, y, "  reference", va="center", fontsize=6.8, color=MUTED)
                        continue
                    sgn = np.sign(m["vs_ref_mean"])
                    v, lo, hi = abs(m["vs_ref_mean"]), sgn * m["vs_ref_ci_lo"], sgn * m["vs_ref_ci_hi"]
                    lo, hi = min(lo, hi), max(lo, hi)
                    ax.errorbar(v, y, xerr=[[v - lo], [hi - v]], fmt=mk, color=col, mec=INK, mew=0.5,
                                ms=5.5, elinewidth=1.2, capsize=0, zorder=3)
                    ax.annotate(signed(m["vs_ref_mean"]), (hi, y), xytext=(3, 0),
                                textcoords="offset points", va="center", fontsize=6.8, color=INK)
                    continue
                v = m[key]
                ax.hlines(y, 0 if key != "days" else 10, v, color=GRID, lw=2.2, zorder=1)
                ax.plot(v, y, marker=mk, color=col, mec=INK, mew=0.5, ms=5.5, ls="none", zorder=3)
                txt = f"{v:,.0f}" if key in ("days", "median_gap", "wet_day_pct", "regions_reached") else f"{v:.2f}"
                ax.annotate(txt, (v, y), xytext=(4, 0), textcoords="offset points",
                            va="center", fontsize=6.8, color=INK)
            if refline is not None:
                ax.axvline(refline, color=MUTED, lw=0.8, ls="--", zorder=0)
            if key == "days":
                ax.set_xscale("log")
                ax.set_xlim(10, 6000)
                ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:,.0f}"))
            elif key == "regions_reached":
                ax.set_xlim(0, 17.5)
                ax.set_xticks([0, 4, 8, 12, 16])
            elif key == "wet_day_pct":
                ax.set_xlim(0, 75)
            else:
                ax.set_xlim(left=0)
                ax.set_xlim(right=ax.get_xlim()[1] * 1.3)
            ax.set_ylim(ys.min() - 0.6, 0.6)
            ax.set_yticks(ys)
            ax.set_yticklabels(sub.index if c == 0 else [], fontsize=7.5)
            if c == 0:
                ax.set_ylabel(f"X{GAS_TEX[gas]}", fontsize=9, fontweight="bold")
            ax.tick_params(axis="y", length=0)
            ax.tick_params(axis="x", labelsize=7)
            for sp in ("top", "right", "left"):
                ax.spines[sp].set_visible(False)
            ax.grid(axis="x", color=GRID, lw=0.5)
            ax.set_axisbelow(True)
            unit_note = f" ({UNIT[gas]})" if key in ("median_uncertainty", "abs_bias") else ""
            ax.set_title(label + unit_note, fontsize=7.8, color=INK, pad=13)
            ax.text(0.5, 1.03, f"better: {better}", transform=ax.transAxes, fontsize=6.5,
                    color=MUTED, ha="center", va="bottom")
    save(fig, "fig16_instrument_scorecard.png")


# ---------------------------------------------------------------- main

if __name__ == "__main__":
    set_style()
    os.makedirs(COV_DIR, exist_ok=True)
    regions = load_ghana_regions()

    all_m, all_p, all_s = [], [], []
    for gas, fig_name in (("CO2", "fig14_cross_instrument_co2.png"),
                          ("CH4", "fig15_cross_instrument_ch4.png")):
        print(f"\n=== {gas} ===")
        data, m, p, s, paired = run_gas(gas, regions)
        plot_gas(gas, data, m, p, paired, fig_name)
        all_m.append(m); all_p.append(p); all_s.append(s)

    metrics = pd.concat(all_m, ignore_index=True)
    pairs = pd.concat(all_p, ignore_index=True)
    sens = pd.concat(all_s, ignore_index=True)
    plot_scorecard(metrics)

    metrics.to_csv(os.path.join(COV_DIR, "cross_instrument_metrics.csv"), index=False)
    pairs.to_csv(os.path.join(COV_DIR, "cross_instrument_pairs.csv"), index=False)
    sens.to_csv(os.path.join(COV_DIR, "cross_instrument_sensitivity.csv"), index=False)

    pd.set_option("display.width", 250)
    pd.set_option("display.max_columns", 40)
    print("\n--- Metrics ---")
    print(metrics.round(3).to_string(index=False))
    print("\n--- All pairs (target - other) ---")
    print(pairs.round(3).to_string(index=False))
    print("\n--- Collocation-window sensitivity (vs reference) ---")
    print(sens.round(3).to_string(index=False))
