"""
experiment6_zonal_modis.py

Experiment 6: repeats Experiment 5's weather analysis separately for
southern, middle and northern Ghana, and brings in MODIS (MOD13A2) to ask
whether the same relationships show up in an independent optical sensor
and in vegetation state itself.

Zones (GADM level-1 regions grouped by climate/vegetation belt):
  South  : Western, Western North, Central, Greater Accra, Eastern, Volta,
           Ashanti, Ahafo -- forest + coastal savanna, bimodal rains
  Middle : Bono, Bono East, Oti -- forest-savanna transition
  North  : Northern, Savannah, North East, Upper East, Upper West --
           Guinea/Sudan savanna, single rainy season, strongest Harmattan

Everything is aggregated to zone x year x month cells: soundings by summing
retrieved/passed counts (and pass-weighted means), ERA5 by region area
(MODIS pixel count, equal-area), NDVI by valid-pixel count.

Parts:
  6A  QC retention vs cloud/wind, per zone. One pooled model per product
      with zone-specific cloud slopes:
          logit(p) ~ C(zone) * (tcc_clim + tcc_anom) + ws_clim + ws_anom + C(year)
      and a Wald test of "the cloud slope is the same in all three zones".
      MODIS clear-sky share (clear_frac) is fitted the same way as a fourth
      "product" (fractional logit, one observation per cell) -- the same
      question asked of a sensor that composites 16 days to beat clouds.
  6B  MODIS against weather, per zone: (i) whether MODIS's good-quality
      share (frac_good) drops in the Harmattan even though skies are clear
      -- i.e. whether haze/aerosol, not cloud, limits optical retrievals
      in the dry season;
      (ii) how NDVI tracks cloud cover -- lag of the seasonal cycle, and
      whether a cloudier-than-usual month is followed by a greener one.
  6C  NDVI vs retrieved concentrations, per zone:
          value ~ ndvi_clim + ndvi_anom + C(year)
      (TROPOMI CH4, OCO-2 CO2, OCO-3 CO2; zone cells with >=5 QC-passed
      soundings).

All standard errors are cluster-robust by year-month (6A, 6C) or
Newey-West HAC with 3 lags (6B single time series per zone).

Outputs:
  - Printed tables
  - figures/fig8_zonal_availability_vs_cloud.png + .svg
  - figures/fig9_zonal_seasonal_cycles.png + .svg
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

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.dirname(HERE)
COV_DIR = os.path.join(ROOT_DIR, "data", "processed", "covariates")

sys.path.insert(0, ROOT_DIR)
sys.path.insert(0, HERE)
from figstyle import save_figure, place_legend, zero_line  # noqa: E402
from experiment5_weather_drivers import (  # noqa: E402
    load_or_build_cells, cluster_groups, style, tidy, COLORS, MARKERS,
    MIN_TOTAL_FOR_RETENTION, MIN_PASS_FOR_VALUE)

ZONES = {
    "South": ["Western", "Western North", "Central", "Greater Accra", "Eastern", "Volta",
              "Ashanti", "Ahafo"],
    "Middle": ["Bono", "Bono East", "Oti"],
    "North": ["Northern", "Savannah", "North East", "Upper East", "Upper West"],
}
ZONE_ORDER = ["South", "Middle", "North"]
REGION_TO_ZONE = {r: z for z, rs in ZONES.items() for r in rs}
GHG = [("TROPOMI", "CH4", "ppb"), ("OCO-2", "CO2", "ppm"), ("OCO-3", "CO2", "ppm")]
LINESTYLES = {"TROPOMI": "-", "OCO-2": "--", "OCO-3": "-.", "MODIS": ":"}


# ---------------------------------------------------------------- zone tables

def split_clim_anom(df, var, short):
    clim = df.groupby(["zone", "month"])[var].transform("mean")
    df[f"{short}_clim"] = clim
    df[f"{short}_anom"] = df[var] - clim


def zone_covariates():
    ndvi = pd.read_parquet(os.path.join(COV_DIR, "ndvi_monthly_ghana.parquet"))
    ndvi = ndvi[ndvi["level"] == "region"].copy()
    area = ndvi.groupby("region")["region_pixels"].first()

    era5 = pd.read_parquet(os.path.join(COV_DIR, "era5_monthly_ghana.parquet"))
    era5 = era5[era5["level"] == "region"].copy()
    era5["w"] = era5["region"].map(area)
    era5["zone"] = era5["region"].map(REGION_TO_ZONE)
    wcols = ["tcc_frac", "wind_speed_of_mean_ms", "u10_ms", "v10_ms", "tcwv_kgm2"]
    for c in wcols:
        era5[c] = era5[c] * era5["w"]
    ez = era5.groupby(["zone", "year", "month"], as_index=False)[wcols + ["w"]].sum()
    for c in wcols:
        ez[c] = ez[c] / ez["w"]
    ez["tcc10"] = ez["tcc_frac"] * 10
    ez["ws"] = ez["wind_speed_of_mean_ms"]
    split_clim_anom(ez, "tcc10", "tcc")
    split_clim_anom(ez, "ws", "ws")

    ndvi["zone"] = ndvi["region"].map(REGION_TO_ZONE)
    ndvi["ndvi_x"] = ndvi["ndvi_mean"] * ndvi["n_pixels"]
    ndvi["good_x"] = ndvi["frac_good"] * ndvi["n_pixels"]
    ndvi["clear_x"] = ndvi["clear_frac"] * ndvi["region_pixels"]
    nz = ndvi.groupby(["zone", "year", "month"], as_index=False).agg(
        ndvi_x=("ndvi_x", "sum"), good_x=("good_x", "sum"), clear_x=("clear_x", "sum"),
        n_pixels=("n_pixels", "sum"), region_pixels=("region_pixels", "sum"),
        complete=("complete", "all"))
    nz["ndvi"] = nz["ndvi_x"] / nz["n_pixels"]
    nz["frac_good"] = nz["good_x"] / nz["n_pixels"]
    nz["clear_frac"] = nz["clear_x"] / nz["region_pixels"]
    nz = nz[nz["complete"]].drop(columns=["ndvi_x", "good_x", "clear_x", "complete"])
    split_clim_anom(nz, "ndvi", "ndvi")

    return ez.drop(columns="w").merge(nz, on=["zone", "year", "month"], how="left")


def zone_sounding_cells(cov):
    cells = load_or_build_cells()
    cells = cells.copy()
    cells["zone"] = cells["region"].map(REGION_TO_ZONE)
    cells["value_x"] = cells["value_mean"].fillna(0) * cells["n_pass"]
    z = cells.groupby(["product", "gas", "zone", "year", "month"], as_index=False)[
        ["n_total", "n_pass", "value_x"]].sum()
    z["value_mean"] = np.where(z["n_pass"] > 0, z["value_x"] / z["n_pass"].where(z["n_pass"] > 0), np.nan)
    return z.drop(columns="value_x").merge(cov, on=["zone", "year", "month"], how="inner")


# ---------------------------------------------------------------- 6A

ZONE_RHS = "C(zone, Treatment('South')) * (tcc_clim + tcc_anom) + ws_clim + ws_anom + C(year)"


def fit_zone_retention(df, weights):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        kw = {"var_weights": weights} if weights is not None else {}
        return smf.glm(f"rate ~ {ZONE_RHS}", data=df, family=sm.families.Binomial(), **kw).fit(
            cov_type="cluster", cov_kwds={"groups": cluster_groups(df)})


def zone_slopes(fit, term):
    """Per-zone odds ratio (per +10 pp cloud) for tcc_clim or tcc_anom, with 95% CI."""
    names = fit.params.index
    cov = fit.cov_params()
    out = {}
    for z in ZONE_ORDER:
        vec = pd.Series(0.0, index=names)
        vec[term] = 1.0
        if z != "South":
            inter = f"C(zone, Treatment('South'))[T.{z}]:{term}"
            vec[inter] = 1.0
        b = float(vec @ fit.params)
        se = float(np.sqrt(vec @ cov @ vec))
        out[z] = (np.exp(b), np.exp(b - 1.96 * se), np.exp(b + 1.96 * se))
    return out


def equal_slope_test(fit, term):
    names = [n for n in fit.params.index if n.endswith(f":{term}")]
    R = np.zeros((len(names), len(fit.params)))
    for i, n in enumerate(names):
        R[i, list(fit.params.index).index(n)] = 1.0
    w = fit.wald_test(R, scalar=True)
    return float(w.statistic), float(w.pvalue)


def predicted_by_cloud(fit, df, zone, grid):
    new = pd.DataFrame({"zone": zone, "tcc_clim": grid * 10, "tcc_anom": 0.0,
                        "ws_clim": df.loc[df["zone"] == zone, "ws_clim"].mean(), "ws_anom": 0.0})
    preds = [fit.predict(new.assign(year=y)).to_numpy() for y in sorted(df["year"].unique())]
    return np.mean(preds, axis=0)


# ---------------------------------------------------------------- figures

def plot_fig8(fits, data, name):
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.8), dpi=300, sharey=True)
    for ax, zone in zip(axes, ZONE_ORDER):
        for product, (fit, df) in fits.items():
            dz = df[df["zone"] == zone]
            lo, hi = dz["tcc_frac"].quantile([0.02, 0.98])
            grid = np.linspace(lo, hi, 40)
            y = predicted_by_cloud(fit, df, zone, grid)
            label = "MODIS clear-sky share" if product == "MODIS" else f"{product} QC retention"
            ax.plot(grid, y, color=COLORS[product], lw=2, linestyle=LINESTYLES[product], label=label,
                    marker=MARKERS[product], markevery=8, ms=7,
                    markeredgecolor="white", markeredgewidth=1.0)
            ax.scatter(dz["tcc_frac"], dz["rate"], s=8, color=COLORS[product], alpha=0.18,
                       marker=MARKERS[product], linewidths=0)
        ax.set_title(f"{zone} Ghana", loc="left", fontsize=11, fontweight="bold")
        ax.set_xlabel("ERA5 monthly total cloud cover (fraction)", fontsize=9.5)
        ax.set_xlim(0.1, 1.0)
        tidy(ax)
    axes[0].set_ylabel("Share of observations usable", fontsize=9.5)
    axes[0].set_ylim(-0.02, 1.02)
    fig.tight_layout()
    place_legend(axes, fontsize=9)  # whichever panel corner is clear of the curves
    save_figure(fig, name)


def plot_fig9(cov, cells, name):
    """One quantity per row so no panel needs more than two series colours
    (TROPOMI green vs MODIS gold is a validated pair); single-series rows use
    neutral ink or the sensor's own colour."""
    months = np.arange(1, 13)
    fig, axes = plt.subplots(5, 3, figsize=(15.5, 14), dpi=300, sharex=True,
                             gridspec_kw={"height_ratios": [1, 1, 1.2, 1, 1.2]})
    trop = cells[(cells["product"] == "TROPOMI") & (cells["n_total"] >= MIN_TOTAL_FOR_RETENTION)].copy()
    trop["rate"] = trop["n_pass"] / trop["n_total"]
    clim = lambda z, col: cov[cov.zone == z].groupby("month")[col].mean().reindex(months)
    rows = [
        ("ERA5 total cloud\ncover (fraction)", (0, 1.02),
         [(None, "#34495E", "-", "o", lambda z: clim(z, "tcc_frac"))]),
        ("MODIS NDVI", (0.2, 0.8),
         [(None, COLORS["MODIS"], "-", MARKERS["MODIS"], lambda z: clim(z, "ndvi"))]),
        ("Usable-data share", (0, 1.02),
         [("TROPOMI QC retention", COLORS["TROPOMI"], "-", MARKERS["TROPOMI"],
           lambda z: trop[trop.zone == z].groupby("month")["rate"].mean().reindex(months)),
          ("MODIS clear-sky share", COLORS["MODIS"], "--", MARKERS["MODIS"],
           lambda z: clim(z, "clear_frac"))]),
        ("MODIS good-quality\nshare (reliability 0)", (0, 1.02),
         [(None, COLORS["MODIS"], "-.", "v", lambda z: clim(z, "frac_good"))]),
    ]
    for r, (ylabel, ylim, series) in enumerate(rows):
        for ax, zone in zip(axes[r], ZONE_ORDER):
            for label, color, ls, mk, fn in series:
                vals = fn(zone).values
                ax.plot(months, vals, color=color, lw=2, linestyle=ls, marker=mk, ms=6,
                        markeredgecolor="white", markeredgewidth=0.8)
            ax.axvspan(0.5, 3.5, color="#F5CBA7", alpha=0.25, lw=0, zorder=0)
            ax.axvspan(10.5, 12.5, color="#F5CBA7", alpha=0.25, lw=0, zorder=0)
            ax.set_ylim(*ylim)
            tidy(ax)
        axes[r][0].set_ylabel(ylabel, fontsize=9.5)
    for ax, zone in zip(axes[0], ZONE_ORDER):
        ax.set_title(f"{zone} Ghana", loc="left", fontsize=11, fontweight="bold")
    axes[0][0].text(1.0, 0.04, "Harmattan", fontsize=8, color="#935116")

    tv = cells[(cells["product"] == "TROPOMI") & (cells["n_pass"] >= MIN_PASS_FOR_VALUE)].copy()
    for ax, zone in zip(axes[4], ZONE_ORDER):
        d = tv[tv["zone"] == zone].copy()
        d["dev"] = d["value_mean"] - d.groupby("year")["value_mean"].transform("mean")
        g = d.groupby("month")["dev"].agg(["mean", "count"]).reindex(months)
        ax.bar(months, g["mean"], color=COLORS["TROPOMI"], width=0.7)
        for m, (v, n) in g.iterrows():
            if pd.notna(v):
                ax.text(m, v + (1.5 if v >= 0 else -1.5), f"{int(n)}", ha="center",
                        va="bottom" if v >= 0 else "top", fontsize=7.5, color="#444444")
        zero_line(ax)
        ax.axvspan(0.5, 3.5, color="#F5CBA7", alpha=0.25, lw=0, zorder=0)
        ax.axvspan(10.5, 12.5, color="#F5CBA7", alpha=0.25, lw=0, zorder=0)
        ax.set_xticks(months)
        ax.set_xticklabels(list("JFMAMJJASOND"))
        ax.set_xlabel("Month", fontsize=9.5)
        tidy(ax)
    axes[4][0].set_ylabel("TROPOMI XCH4 minus\nsame-year mean (ppb)\n(label = zone-months)", fontsize=9)
    fig.tight_layout()
    # Framed legend in the figure's top-right corner, above the right-hand column,
    # so it cannot cover any curve.
    top_right = axes[0][-1].get_position()
    sources = [("ERA5 (cloud cover)", "#34495E", "o"),
               ("MODIS (NDVI, clear-sky, good-quality share)", COLORS["MODIS"], MARKERS["MODIS"]),
               ("TROPOMI (QC retention, XCH₄)", COLORS["TROPOMI"], MARKERS["TROPOMI"])]
    handles = [plt.Line2D([], [], color=c, lw=2, marker=m, ms=6, markeredgecolor="white",
                          markeredgewidth=0.8) for _, c, m in sources]
    leg = fig.legend(handles, [s[0] for s in sources],
                     loc="lower right", bbox_to_anchor=(top_right.x1, top_right.y1 + 0.004),
                     fontsize=8.5, frameon=True, facecolor="white", edgecolor="#CCCCCC",
                     framealpha=1.0, borderaxespad=0)
    leg.get_frame().set_linewidth(0.6)
    save_figure(fig, name)


# ---------------------------------------------------------------- main

if __name__ == "__main__":
    style()
    cov = zone_covariates()
    cells = zone_sounding_cells(cov)

    print("Zone climatology (mean over years):")
    clim = cov.groupby(["zone", "month"])[["tcc_frac", "ws", "ndvi", "clear_frac", "frac_good"]].mean()
    for z in ZONE_ORDER:
        c = clim.loc[z]
        print(f"  {z:6s} cloud {c['tcc_frac'].min():.2f}-{c['tcc_frac'].max():.2f} "
              f"(max in {c['tcc_frac'].idxmax()}), NDVI {c['ndvi'].min():.2f}-{c['ndvi'].max():.2f} "
              f"(min in {c['ndvi'].idxmin()}, max in {c['ndvi'].idxmax()}), "
              f"MODIS clear {c['clear_frac'].min():.2f}-{c['clear_frac'].max():.2f}, "
              f"good-quality min {c['frac_good'].min():.2f} in {c['frac_good'].idxmin()}")

    # ---- 6A
    print("\n=== 6A: usable-data share vs cloud, by zone (odds ratio per +10 pp cloud) ===")
    fits = {}
    for product, gas, _ in GHG:
        d = cells[(cells["product"] == product) & (cells["gas"] == gas)
                  & (cells["n_total"] >= MIN_TOTAL_FOR_RETENTION)].reset_index(drop=True)
        d["rate"] = d["n_pass"] / d["n_total"]
        fits[product] = (fit_zone_retention(d, d["n_total"]), d)
    m = cov.dropna(subset=["clear_frac"]).reset_index(drop=True)
    m["rate"] = m["clear_frac"]
    fits["MODIS"] = (fit_zone_retention(m, None), m)

    for product, (fit, d) in fits.items():
        n_by_zone = d.groupby("zone").size().reindex(ZONE_ORDER).fillna(0).astype(int).to_dict()
        print(f"\n  {product}  (cells per zone: {n_by_zone})")
        for term, label in (("tcc_clim", "seasonal"), ("tcc_anom", "anomaly ")):
            sl = zone_slopes(fit, term)
            chi2, p = equal_slope_test(fit, term)
            txt = "  ".join(f"{z}: {sl[z][0]:.2f} [{sl[z][1]:.2f},{sl[z][2]:.2f}]" for z in ZONE_ORDER)
            print(f"    cloud {label}  {txt}   | equal-slope Wald chi2={chi2:.2f}, p={p:.3g}")
        grid = np.array([0.3, 0.8])
        preds = {z: predicted_by_cloud(fit, d, z, grid) for z in ZONE_ORDER}
        print("    usable share at 30% -> 80% cloud: " +
              "  ".join(f"{z}: {preds[z][0]:.0%}->{preds[z][1]:.0%}" for z in ZONE_ORDER))

    # ---- 6B
    print("\n=== 6B: MODIS vs weather, by zone ===")
    for z in ZONE_ORDER:
        c = clim.loc[z]
        lag_r = {k: np.corrcoef(c["tcc_frac"].to_numpy(), np.roll(c["ndvi"].to_numpy(), -k))[0, 1]
                 for k in range(0, 4)}
        best = max(lag_r, key=lag_r.get)
        d = cov[cov["zone"] == z].sort_values(["year", "month"]).dropna(subset=["ndvi"]).copy()
        d["tcc_anom_lag1"] = d["tcc_anom"].shift(1)
        d = d.dropna(subset=["tcc_anom_lag1"])
        f = smf.ols("ndvi_anom ~ tcc_anom + tcc_anom_lag1 + ws_anom", data=d).fit(
            cov_type="HAC", cov_kwds={"maxlags": 3})
        print(f"  {z:6s} seasonal cycle: corr(cloud_t, NDVI_t+k) = "
              + ", ".join(f"k={k}: {r:+.2f}" for k, r in lag_r.items()) + f"  -> NDVI lags cloud by ~{best} mo")
        print(f"         anomalies ({len(d)} months, NDVI per +10 pp cloud / +1 m/s): "
              f"same month {f.params['tcc_anom']:+.4f} (p={f.pvalues['tcc_anom']:.3g}), "
              f"previous month {f.params['tcc_anom_lag1']:+.4f} (p={f.pvalues['tcc_anom_lag1']:.3g}), "
              f"wind {f.params['ws_anom']:+.4f} (p={f.pvalues['ws_anom']:.3g})")
        harm = c.loc[[11, 12, 1, 2, 3]]
        wet = c.loc[[4, 5, 6, 7, 8, 9, 10]]
        print(f"         MODIS good-quality share: Harmattan {harm['frac_good'].mean():.2f} vs wet "
              f"{wet['frac_good'].mean():.2f}; clear-sky share: Harmattan {harm['clear_frac'].mean():.2f} "
              f"vs wet {wet['clear_frac'].mean():.2f}")

    # ---- 6C
    print("\n=== 6C: retrieved concentration vs NDVI, by zone (per +0.1 NDVI) ===")
    for product, gas, unit in GHG:
        print(f"  {product} {gas}")
        for z in ZONE_ORDER:
            d = cells[(cells["product"] == product) & (cells["gas"] == gas) & (cells["zone"] == z)
                      & (cells["n_pass"] >= MIN_PASS_FOR_VALUE)].dropna(subset=["ndvi"]).reset_index(drop=True)
            if len(d) < 15 or d["year"].nunique() < 3:
                print(f"    {z:6s} n={len(d)} zone-months -- too few to fit")
                continue
            d["ndvi_clim10"], d["ndvi_anom10"] = d["ndvi_clim"] * 10, d["ndvi_anom"] * 10
            f = smf.ols("value_mean ~ ndvi_clim10 + ndvi_anom10 + C(year)", data=d).fit(
                cov_type="cluster", cov_kwds={"groups": cluster_groups(d)})
            ci = f.conf_int()
            print(f"    {z:6s} n={len(d):3d}  seasonal {f.params['ndvi_clim10']:+7.2f} "
                  f"[{ci.loc['ndvi_clim10', 0]:+7.2f},{ci.loc['ndvi_clim10', 1]:+7.2f}] p={f.pvalues['ndvi_clim10']:.3g}"
                  f"   anomaly {f.params['ndvi_anom10']:+7.2f} "
                  f"[{ci.loc['ndvi_anom10', 0]:+7.2f},{ci.loc['ndvi_anom10', 1]:+7.2f}] p={f.pvalues['ndvi_anom10']:.3g}"
                  f"  ({unit})")

    plot_fig8(fits, None, "fig8_zonal_availability_vs_cloud")
    plot_fig9(cov, cells, "fig9_zonal_seasonal_cycles")
