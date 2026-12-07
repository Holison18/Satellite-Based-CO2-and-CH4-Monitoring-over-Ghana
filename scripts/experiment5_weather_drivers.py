"""
experiment5_weather_drivers.py

Experiment 5: how do cloud cover and near-surface wind (ERA5 monthly means,
see process_era5.py) relate to (A) how many of each product's soundings
survive QC, and (B) the concentrations the surviving soundings report?

Unit of analysis: region x year x month cells, as in Experiment 4, so the
thousands of soundings from one overpass are not treated as independent.
Standard errors are cluster-robust by year-month (~90 clusters): every
region in the same month shares the same overpasses and the same synoptic
weather, so they are not independent of each other either.

Seasonal vs anomaly decomposition. Cloud and wind in Ghana are dominated by
the Harmattan/monsoon cycle, and almost everything else (dust, sun angle,
surface moisture, fire, transport pathway) follows that same cycle, so a
plain "retention ~ cloud" slope cannot tell cloud apart from anything else
seasonal. Each weather variable is therefore split into
  *_clim : that region's long-run mean for that calendar month (2019-2026)
  *_anom : this month's departure from it ("cloudier than a usual July")
and both enter the same model (a within-between / Mundlak decomposition):

  (A) retention:  logit(p_pass) ~ tcc_clim + tcc_anom + ws_clim + ws_anom
                                   + C(region) + C(year)
      binomial GLM on cell pass counts (var_weights = soundings per cell)
  (B) value:      cell mean ~ same right-hand side, OLS

The *_anom coefficient is the cleaner causal handle: within the same region
and calendar month, does a cloudier/windier than usual month change
retention or values? If it agrees with *_clim, the seasonal pattern is
plausibly cloud/wind-driven; if *_clim is large but *_anom is ~0, the
seasonal pattern is being driven by something else that is merely
correlated with cloud/wind across the year.

Units: cloud per +10 percentage points of total cloud cover; wind per
+1 m/s of the monthly resultant 10 m wind (see process_era5.py for why that
is not the same as mean wind speed).

Products: TROPOMI CH4, OCO-2 CO2, OCO-3 CO2 (cells as above). GOSAT-2 is too
sparse for cells, so (A) only is fitted per sounding (logit, clustered by
overpass day); its CH4 and CO2 QC flags coincide in this archive (Exp. 1),
so it is one model, not two. GOSAT passes 100% of soundings (no retention
signal) and has only 2-4 wet-season soundings, so it is not modelled.

Outputs:
  - Printed coefficient tables
  - data/processed/covariates/sounding_cells_region_month.parquet (cell
    table reused by experiment6)
  - figures/fig6_retention_vs_cloud.png + .svg
  - figures/fig7_weather_effects.png + .svg
"""

import os
import sys
import warnings
import numpy as np
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker  # noqa: F401  (used via matplotlib.ticker in plot_fig7)

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.dirname(HERE)
DATA_DIR = os.path.join(ROOT_DIR, "data", "processed")
COV_DIR = os.path.join(DATA_DIR, "covariates")
CELLS_PATH = os.path.join(COV_DIR, "sounding_cells_region_month.parquet")

sys.path.insert(0, ROOT_DIR)
sys.path.insert(0, HERE)
from figstyle import apply_style, save_figure, zero_line, place_legend  # noqa: E402
from experiment3_regional_variation import load_ghana_regions, assign_region  # noqa: E402

CELL_PRODUCTS = [("TROPOMI", "CH4", "ppb"), ("OCO-2", "CO2", "ppm"), ("OCO-3", "CO2", "ppm")]
MIN_TOTAL_FOR_RETENTION = 10   # retrieved soundings per cell
MIN_PASS_FOR_VALUE = 5         # QC-passed soundings per cell (same threshold as Exp. 4)

# Validated colorblind-safe across all pairs incl. GOSAT's #884A07 (dataviz
# validate_palette.js --pairs all: CVD dE 8.0, normal-vision dE 16.3). MODIS
# sits below 3:1 contrast, so it is always shown with a legend + own marker.
COLORS = {"TROPOMI": "#388A12", "OCO-2": "#1268CE", "OCO-3": "#D5595F",
          "GOSAT-2": "#A681CB", "MODIS": "#AE9B1F"}
MARKERS = {"TROPOMI": "o", "OCO-2": "s", "OCO-3": "^", "GOSAT-2": "D", "MODIS": "P"}

TERMS = [("tcc_clim", "Cloud, seasonal"), ("tcc_anom", "Cloud, anomaly"),
         ("ws_clim", "Wind, seasonal"), ("ws_anom", "Wind, anomaly")]
RHS = "tcc_clim + tcc_anom + ws_clim + ws_anom + C(region) + C(year)"


# ---------------------------------------------------------------- data prep

def load_era5_regional():
    """Region-month ERA5 with seasonal (clim) / anomaly split, in model units."""
    e = pd.read_parquet(os.path.join(COV_DIR, "era5_monthly_ghana.parquet"))
    e = e[e["level"] == "region"].copy()
    e["tcc10"] = e["tcc_frac"] * 10.0          # 1 unit = 10 percentage points
    e["ws"] = e["wind_speed_of_mean_ms"]
    for v, short in (("tcc10", "tcc"), ("ws", "ws")):
        clim = e.groupby(["region", "month"])[v].transform("mean")
        e[f"{short}_clim"] = clim
        e[f"{short}_anom"] = e[v] - clim
    return e[["region", "year", "month", "tcc_frac", "tcc10", "ws", "u10_ms", "v10_ms",
              "tcc_clim", "tcc_anom", "ws_clim", "ws_anom"]]


def build_sounding_cells(regions):
    """Per product-gas x region x year x month: retrieved, passed, passed-mean."""
    rows = []
    for product, gas in [("TROPOMI", "CH4"), ("OCO-2", "CO2"), ("OCO-3", "CO2"),
                         ("GOSAT-2", "CO2"), ("GOSAT-2", "CH4"), ("GOSAT", "CO2"), ("GOSAT", "CH4")]:
        df = pd.read_parquet(os.path.join(DATA_DIR, f"{product}_{gas}_ghana.parquet"),
                             columns=["lat", "lon", "time", "value", "quality_pass"])
        print(f"  assigning regions: {product} {gas} ({len(df):,} soundings)")
        df = assign_region(df, regions).dropna(subset=["region"])
        t = pd.to_datetime(df["time"])
        df["year"], df["month"] = t.dt.year, t.dt.month
        df["value_pass"] = df["value"].where(df["quality_pass"])
        g = df.groupby(["region", "year", "month"]).agg(
            n_total=("quality_pass", "size"), n_pass=("quality_pass", "sum"),
            value_mean=("value_pass", "mean")).reset_index()
        g["product"], g["gas"] = product, gas
        rows.append(g)
    cells = pd.concat(rows, ignore_index=True)
    cells["n_pass"] = cells["n_pass"].astype("int64")
    return cells


def load_or_build_cells():
    if os.path.isfile(CELLS_PATH):
        return pd.read_parquet(CELLS_PATH)
    print("Building region-month sounding cells (cached afterwards)...")
    cells = build_sounding_cells(load_ghana_regions())
    os.makedirs(COV_DIR, exist_ok=True)
    cells.to_parquet(CELLS_PATH, index=False)
    print(f"  cached: {CELLS_PATH}")
    return cells


# ---------------------------------------------------------------- models

def cluster_groups(df):
    return (df["year"] * 100 + df["month"]).to_numpy()


def fit_retention(df, rhs=RHS):
    d = df.copy()
    d["rate"] = d["n_pass"] / d["n_total"]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return smf.glm(f"rate ~ {rhs}", data=d, family=sm.families.Binomial(),
                       var_weights=d["n_total"]).fit(
            cov_type="cluster", cov_kwds={"groups": cluster_groups(d)})


def fit_value(df, rhs=RHS):
    return smf.ols(f"value_mean ~ {rhs}", data=df).fit(
        cov_type="cluster", cov_kwds={"groups": cluster_groups(df)})


def coef_table(fit, terms=TERMS, transform=None):
    ci = fit.conf_int()
    out = []
    for term, label in terms:
        b, lo, hi, p = fit.params[term], ci.loc[term, 0], ci.loc[term, 1], fit.pvalues[term]
        if transform:
            b, lo, hi = transform(b), transform(lo), transform(hi)
        out.append({"term": term, "label": label, "est": b, "lo": lo, "hi": hi, "p": p})
    return pd.DataFrame(out)


def print_table(tab, unit):
    for r in tab.itertuples():
        star = "*" if r.p < 0.05 else " "
        print(f"    {r.label:17s} {r.est:9.3f} [{r.lo:8.3f}, {r.hi:8.3f}] {unit:14s} p={r.p:.3g} {star}")


def predicted_retention_by_cloud(fit, df, grid):
    """Retention vs cloud (seasonal component varied, everything else at the
    sample's typical values) -- the curve drawn in fig6."""
    base = df.iloc[[0]].copy()
    base["tcc_anom"], base["ws_anom"] = 0.0, 0.0
    base["ws_clim"] = df["ws_clim"].mean()
    base["region"] = df["region"].mode()[0]
    base["year"] = df["year"].mode()[0]
    new = pd.concat([base] * len(grid), ignore_index=True)
    new["tcc_clim"] = grid * 10.0
    # Average over regions and years so the curve is not tied to one reference level.
    preds = []
    for reg in df["region"].unique():
        for yr in df["year"].unique():
            new["region"], new["year"] = reg, yr
            preds.append(fit.predict(new).to_numpy())
    return np.mean(preds, axis=0)


# ---------------------------------------------------------------- GOSAT-2

def gosat2_retention(era5, regions):
    df = pd.read_parquet(os.path.join(DATA_DIR, "GOSAT-2_CO2_ghana.parquet"),
                         columns=["lat", "lon", "time", "quality_pass"])
    df = assign_region(df, regions).dropna(subset=["region"])
    t = pd.to_datetime(df["time"])
    df["year"], df["month"], df["day"] = t.dt.year, t.dt.month, t.dt.normalize()
    df = df.merge(era5, on=["region", "year", "month"], how="inner")
    df["passed"] = df["quality_pass"].astype(int)
    # Region/year fixed effects would swallow most of 699 sparse soundings, so
    # GOSAT-2 gets the weather terms only; clustering by overpass day.
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        fit = smf.glm("passed ~ tcc_clim + tcc_anom + ws_clim + ws_anom", data=df,
                      family=sm.families.Binomial()).fit(
            cov_type="cluster", cov_kwds={"groups": pd.factorize(df["day"])[0]})
    return fit, df


# ---------------------------------------------------------------- figures

def style():
    """Shared project style (figstyle / CLAUDE.md); kept as a name because
    experiments 6-8 import it from here."""
    apply_style()


def tidy(ax):
    ax.grid(True)


def plot_fig6(ret_cells, ret_fits, g2_df, g2_fit, name):
    fig, axes = plt.subplots(1, 4, figsize=(17, 4.4), dpi=300, sharey=True)
    grid = np.linspace(0.15, 0.95, 60)
    for ax, (product, _, _) in zip(axes, CELL_PRODUCTS):
        d = ret_cells[product]
        rate = d["n_pass"] / d["n_total"]
        size = 6 + 40 * np.sqrt(d["n_total"] / d["n_total"].max())
        ax.scatter(d["tcc_frac"], rate, s=size, color=COLORS[product], alpha=0.35,
                   marker=MARKERS[product], linewidths=0, zorder=3)
        ax.plot(grid, predicted_retention_by_cloud(ret_fits[product], d, grid),
                color="#1C2833", lw=2, zorder=4)
        ax.set_title(f"{product} (cells={len(d)})", loc="left", fontsize=10.5, fontweight="bold")
        tidy(ax)

    ax = axes[3]
    bins = pd.qcut(g2_df["tcc_frac"], 6, duplicates="drop")
    b = g2_df.groupby(bins, observed=True).agg(x=("tcc_frac", "mean"), y=("passed", "mean"),
                                               n=("passed", "size"))
    ax.scatter(b["x"], b["y"], s=30 + b["n"] / 2, color=COLORS["GOSAT-2"],
               marker=MARKERS["GOSAT-2"], alpha=0.8, zorder=3)
    X = pd.DataFrame({"tcc_clim": grid * 10, "tcc_anom": 0.0,
                      "ws_clim": g2_df["ws_clim"].mean(), "ws_anom": 0.0})
    ax.plot(grid, g2_fit.predict(X), color="#1C2833", lw=2, zorder=4)
    ax.set_title(f"GOSAT-2 (soundings={len(g2_df)}, sextile bins)", loc="left",
                 fontsize=10.5, fontweight="bold")
    tidy(ax)

    for ax in axes:
        ax.set_xlabel("ERA5 monthly total cloud cover (fraction)", fontsize=9.5)
        ax.set_xlim(0.1, 1.0)
    axes[0].set_ylabel("QC retention (share of soundings passing)", fontsize=9.5)
    axes[0].set_ylim(-0.02, 1.02)
    fig.tight_layout()
    save_figure(fig, name)


def forest(ax, tabs, unit, ref):
    """tabs: list of (product, table). One row per term, products offset."""
    n_terms = len(TERMS)
    offs = np.linspace(-0.27, 0.27, len(tabs)) if len(tabs) > 1 else [0.0]
    for (product, tab), off in zip(tabs, offs):
        y = np.arange(n_terms)[::-1] + off
        ax.errorbar(tab["est"], y, xerr=[tab["est"] - tab["lo"], tab["hi"] - tab["est"]],
                    fmt=MARKERS[product], color=COLORS[product], ms=6, capsize=2.5, lw=1.2,
                    label=product, zorder=3)
    zero_line(ax, ref, axis="x")
    ax.set_yticks(np.arange(n_terms)[::-1])
    ax.set_yticklabels([lab for _, lab in TERMS], fontsize=9)
    ax.set_xlabel(unit, fontsize=9.5)
    tidy(ax)


def plot_fig7(ret_tabs, val_tabs, name):
    fig, axes = plt.subplots(1, 4, figsize=(18, 4.6), dpi=300,
                             gridspec_kw={"width_ratios": [1.3, 1, 1, 1]})
    forest(axes[0], ret_tabs, "Odds ratio of passing QC (per +10 pp cloud / +1 m/s wind)", 1.0)
    axes[0].set_xscale("log")
    ticks = [0.2, 0.3, 0.5, 0.7, 1.0, 1.5, 2.0]
    axes[0].set_xticks(ticks)
    axes[0].set_xticklabels([f"{t:g}" for t in ticks])
    axes[0].xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    axes[0].set_title("(a) QC retention, all products", loc="left", fontsize=10.5, fontweight="bold")
    for ax, (product, gas, unit), letter in zip(axes[1:], CELL_PRODUCTS, "bcd"):
        tab = dict(val_tabs)[product]
        forest(ax, [(product, tab)], f"Change in cell-mean {gas} ({unit}) per +10 pp / +1 m/s", 0.0)
        ax.set_title(f"({letter}) {product} {gas} value", loc="left", fontsize=10.5, fontweight="bold")
        ax.set_yticklabels([])
    fig.tight_layout()
    place_legend(axes[0], fontsize=8)
    save_figure(fig, name)


# ---------------------------------------------------------------- main

if __name__ == "__main__":
    style()
    era5 = load_era5_regional()
    cells = load_or_build_cells()
    regions = load_ghana_regions()

    print("\nERA5 predictor correlations across region-months:")
    print(f"  cloud vs wind, seasonal: r={era5['tcc_clim'].corr(era5['ws_clim']):.2f}; "
          f"anomaly: r={era5['tcc_anom'].corr(era5['ws_anom']):.2f}")
    print(f"  SD cloud anomaly = {era5['tcc_anom'].std() * 10:.1f} pp; "
          f"SD wind anomaly = {era5['ws_anom'].std():.2f} m/s "
          f"(seasonal SDs: {era5['tcc_clim'].std() * 10:.1f} pp, {era5['ws_clim'].std():.2f} m/s)")

    ret_fits, ret_cells, ret_tabs, val_tabs = {}, {}, [], []
    for product, gas, unit in CELL_PRODUCTS:
        c = cells[(cells["product"] == product) & (cells["gas"] == gas)]
        c = c.merge(era5, on=["region", "year", "month"], how="inner")

        print(f"\n=== {product} {gas} ===")
        r = c[c["n_total"] >= MIN_TOTAL_FOR_RETENTION].reset_index(drop=True)
        rf = fit_retention(r)
        ret_fits[product], ret_cells[product] = rf, r
        tab = coef_table(rf, transform=np.exp)
        ret_tabs.append((product, tab))
        print(f"  (A) QC retention: {len(r)} cells (n_total>={MIN_TOTAL_FOR_RETENTION}), "
              f"{r['n_total'].sum():,} soundings, {r['year'].mul(100).add(r['month']).nunique()} clusters")
        print_table(tab, "odds ratio")
        grid = np.array([0.30, 0.80])
        lo_hi = predicted_retention_by_cloud(rf, r, grid)
        print(f"    model retention at 30% vs 80% seasonal cloud: {lo_hi[0]:.1%} -> {lo_hi[1]:.1%}")

        v = c[c["n_pass"] >= MIN_PASS_FOR_VALUE].reset_index(drop=True)
        vf = fit_value(v)
        tab = coef_table(vf)
        val_tabs.append((product, tab))
        print(f"  (B) value: {len(v)} cells (n_pass>={MIN_PASS_FOR_VALUE}), R^2={vf.rsquared:.3f}")
        print_table(tab, f"{unit}/unit")

    print("\n=== GOSAT-2 (CO2 and CH4 share one QC outcome) ===")
    g2_fit, g2_df = gosat2_retention(era5, regions)
    tab = coef_table(g2_fit, transform=np.exp)
    ret_tabs.append(("GOSAT-2", tab))
    print(f"  (A) QC retention: {len(g2_df)} soundings on {g2_df['day'].nunique()} overpass days "
          f"(weather terms only, no region/year FE)")
    print_table(tab, "odds ratio")

    plot_fig6(ret_cells, ret_fits, g2_df, g2_fit, "fig6_retention_vs_cloud")
    plot_fig7(ret_tabs, val_tabs, "fig7_weather_effects")
