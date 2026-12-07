"""
experiment4_mixed_effects.py

Experiment 4: replaces Experiment 3's sounding-level Kruskal-Wallis test,
which was pseudoreplicated -- it treated each of up to 863,385 individual
soundings as an independent sample, when in reality thousands of soundings
from the same overpass/day/region share calibration, meteorology, and
spatial autocorrelation. That inflated H to the point of an uninterpretable
p-value (~0) regardless of the true regional effect size.

Two fixes, run in parallel, for each well-powered product-gas combination
(TROPOMI CH4, OCO-2 CO2, OCO-3 CO2):

  1. Aggregate QC-passed soundings to region x month x year cells (mean
     value per cell, cells with <5 soundings dropped as unreliable) and
     re-run Kruskal-Wallis + Levene's test across regions on these cell
     means. This shrinks n from raw-pixel-count to cell-count, which is
     much closer to the number of independent observations.
  2. Fit a linear mixed-effects model on the same cell means:

         value ~ Region + Season + (1|Year) + (1|Month)

     Region and Season as fixed effects (what we want to interpret), Year
     and Month as *crossed* random intercepts (absorbing year-to-year and
     month-to-month variation not attributable to Region/Season). Fit with
     statsmodels.MixedLM using its variance-components mechanism, since
     statsmodels' primary `groups` argument only supports one grouping
     factor natively -- crossed random effects need `vc_formula` with
     `groups` collapsed to a dummy constant (the documented statsmodels
     pattern for crossed effects; no R/lme4 dependency required).

     Variance components + fixed-effect coefficients are reported from a
     REML fit (correct for variance estimation); significance of the
     Region and Season fixed effects is assessed via likelihood-ratio
     tests between ML (not REML) fits with and without each term, since
     REML likelihoods aren't comparable across differing fixed-effects
     specifications.

GOSAT and GOSAT-2 are not attempted here: aggregating their already-sparse
regional samples (Experiment 3) to region x month x year cells leaves
almost nothing above the n>=5 threshold.

Outputs:
  - Printed re-run test results and mixed-model summaries per product-gas
  - figures/fig5_regional_variation_aggregated.png + .svg
"""

import os
import sys
import warnings
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.formula.api as smf
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.dirname(HERE)
DATA_DIR = os.path.join(ROOT_DIR, "data", "processed")

sys.path.insert(0, ROOT_DIR)
from figstyle import apply_style, save_figure, zero_line, INK, MUTED  # noqa: E402
from experiment2_seasonal_retention import season_of  # noqa: E402
from experiment3_regional_variation import load_ghana_regions, assign_region  # noqa: E402

MIN_SOUNDINGS_PER_CELL = 5
COMBOS = [("TROPOMI", "CH4", "ppb"), ("OCO-2", "CO2", "ppm"), ("OCO-3", "CO2", "ppm")]


def build_aggregates(product, gas, regions):
    fpath = os.path.join(DATA_DIR, f"{product}_{gas}_ghana.parquet")
    df = pd.read_parquet(fpath)
    df_pass = df[df["quality_pass"]].copy()
    df_pass = assign_region(df_pass, regions).dropna(subset=["region"])
    dt = pd.to_datetime(df_pass["time"])
    df_pass["year"] = dt.dt.year
    df_pass["month"] = dt.dt.month
    df_pass["season"] = df_pass["month"].map(season_of)

    cell = (
        df_pass.groupby(["region", "year", "month", "season"], observed=True)["value"]
        .agg(n="count", mean_value="mean")
        .reset_index()
    )
    n_before = len(cell)
    cell = cell[cell["n"] >= MIN_SOUNDINGS_PER_CELL].reset_index(drop=True)
    print(f"  {n_before} region-month-year cells -> {len(cell)} with n>={MIN_SOUNDINGS_PER_CELL} soundings "
          f"({cell['region'].nunique()}/{len(regions)} regions represented)")
    return cell


def rerun_regional_test(cell: pd.DataFrame):
    groups = {r: g["mean_value"].to_numpy() for r, g in cell.groupby("region", observed=True)}
    usable = {r: v for r, v in groups.items() if len(v) >= 2}  # KW needs >=2 obs/group to be meaningful
    dropped = sorted(set(groups) - set(usable))
    if dropped:
        print(f"  Regions with <2 aggregated cells, excluded from re-run test: {dropped}")
    if len(usable) < 2:
        print("  Not enough regions with sufficient aggregated cells to test.")
        return
    names = sorted(usable)
    arrays = [usable[n] for n in names]
    h_stat, p_kw = stats.kruskal(*arrays)
    k = len(arrays)
    n_total = sum(len(a) for a in arrays)
    epsilon_sq = (h_stat - k + 1) / (n_total - k) if n_total > k else np.nan
    lev_stat, p_lev = stats.levene(*arrays, center="median")
    print(f"  Re-run Kruskal-Wallis on {k} regions, n={n_total} region-month-year cells "
          f"(vs. raw sounding counts in the hundreds of thousands in Experiment 3): "
          f"H={h_stat:.2f}, p={p_kw:.4g}, epsilon^2={epsilon_sq:.4f}")
    print(f"  Levene's test on cell means: W={lev_stat:.2f}, p={p_lev:.4g}")


def fit_mixed_model(cell: pd.DataFrame):
    agg = cell.copy()
    agg["region"] = agg["region"].astype(str)
    agg["season"] = agg["season"].astype(str)
    agg["year"] = agg["year"].astype(str)
    agg["month"] = agg["month"].astype(str)
    dummy_group = np.ones(len(agg))
    vc = {"year": "0 + C(year)", "month": "0 + C(month)"}

    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")

        reml_fit = smf.mixedlm("mean_value ~ C(region) + C(season)", groups=dummy_group,
                                vc_formula=vc, re_formula="0", data=agg).fit(reml=True)
        ml_full = smf.mixedlm("mean_value ~ C(region) + C(season)", groups=dummy_group,
                               vc_formula=vc, re_formula="0", data=agg).fit(reml=False)
        ml_no_region = smf.mixedlm("mean_value ~ C(season)", groups=dummy_group,
                                    vc_formula=vc, re_formula="0", data=agg).fit(reml=False)
        ml_no_season = smf.mixedlm("mean_value ~ C(region)", groups=dummy_group,
                                    vc_formula=vc, re_formula="0", data=agg).fit(reml=False)

        conv_msgs = [str(w.message) for w in caught if "onverg" in str(w.message)]

    df_region = ml_full.model.k_fe - ml_no_region.model.k_fe
    lrt_region = 2 * (ml_full.llf - ml_no_region.llf)
    p_region = stats.chi2.sf(lrt_region, df_region)

    df_season = ml_full.model.k_fe - ml_no_season.model.k_fe
    lrt_season = 2 * (ml_full.llf - ml_no_season.llf)
    p_season = stats.chi2.sf(lrt_season, df_season)

    print(f"  Mixed model fit on {len(agg)} region-month-year cells "
          f"({'no convergence warnings' if not conv_msgs else 'CONVERGENCE WARNING: ' + conv_msgs[0]})")
    print(f"  LRT for Region (df={df_region}): chi2={lrt_region:.2f}, p={p_region:.4g}")
    print(f"  LRT for Season (df={df_season}): chi2={lrt_season:.2f}, p={p_season:.4g}")

    vc_names = reml_fit.model.exog_vc.names
    print(f"  REML variance components: {dict(zip(vc_names, reml_fit.vcomp))}, "
          f"residual={reml_fit.scale:.4f}")

    print("  REML fixed-effect coefficients (region contrasts vs. reference region, + season):")
    coefs = reml_fit.params
    ses = reml_fit.bse
    pvals = reml_fit.pvalues
    for name in coefs.index:
        if name.startswith("C(region)") or name.startswith("C(season)") or name == "Intercept":
            print(f"    {name:35s} coef={coefs[name]:9.3f}  se={ses[name]:7.3f}  p={pvals[name]:.4g}")

    return {
        "reml_fit": reml_fit, "p_region": p_region, "p_season": p_season,
        "lrt_region": lrt_region, "lrt_season": lrt_season,
        "df_region": df_region, "df_season": df_season,
        "converged": not conv_msgs,
    }


def region_deviations(fit: dict, cell: pd.DataFrame) -> pd.DataFrame:
    """Each region's REML fixed effect expressed as a deviation from the
    unweighted mean of all regions (season held at its average), with a 95%
    Wald CI from the fixed-effect covariance. Unlike raw contrasts against the
    alphabetical reference (Ahafo), this does not depend on which region
    happens to be the reference."""
    reml = fit["reml_fit"]
    levels = sorted(cell["region"].astype(str).unique())
    names = [f"C(region)[T.{r}]" for r in levels]  # first level is the reference -> not in params
    fe = [n for n in reml.params.index if n.startswith("C(region)")]
    V = reml.cov_params().loc[fe, fe].to_numpy()
    b = reml.params[fe].to_numpy()
    k = len(levels)
    rows = []
    for r, name in zip(levels, names):
        L = np.full(len(fe), -1.0 / k)
        if name in fe:
            L[fe.index(name)] += 1.0
        est = float(L @ b)
        se = float(np.sqrt(L @ V @ L))
        rows.append({"region": r, "est": est, "lo": est - 1.96 * se, "hi": est + 1.96 * se,
                     "cells": int((cell["region"].astype(str) == r).sum())})
    return pd.DataFrame(rows)


ZONES = {  # Experiment 6 belts
    "North": ["Northern", "Savannah", "North East", "Upper East", "Upper West"],
    "Middle": ["Bono", "Bono East", "Oti"],
    "South": ["Western", "Western North", "Central", "Greater Accra", "Eastern", "Volta",
              "Ashanti", "Ahafo"],
}
PANEL_COLORS = {"TROPOMI": "#388A12", "OCO-2": "#1268CE", "OCO-3": "#D5595F"}  # sensor palette (fig 1, 6-9)
PANEL_MARKERS = {"TROPOMI": "o", "OCO-2": "s", "OCO-3": "^"}


def plot_forest(results: dict, regions, name: str):
    """Forest plot: region effect (deviation from the all-region mean) with 95%
    CI per product. Rows ordered north->south by region centroid latitude and
    grouped into the Experiment 6 zones. Regions whose CI excludes 0 are drawn
    in the sensor colour; the rest are grey and hollow. Colour is only used in panels whose overall Region LRT
    is significant, so unadjusted single-region CIs are not over-read."""
    apply_style(font_size=8)
    plt.rcParams.update({"xtick.major.size": 3, "ytick.major.size": 0})
    lat = {name: geom.centroid.y for name, geom in regions}
    order, ypos, y, zone_span = [], {}, 0.0, {}
    for zone in ("North", "Middle", "South"):
        members = sorted(ZONES[zone], key=lambda r: -lat[r])
        start = y
        for r in members:
            ypos[r] = -y
            order.append(r)
            y += 1.0
        zone_span[zone] = (-start, -(y - 1.0))
        y += 0.6

    fig, axes = plt.subplots(1, 3, figsize=(7.2, 4.4), sharey=True,
                             gridspec_kw=dict(wspace=0.22))
    for ax, (product, gas, unit), tag in zip(axes, COMBOS, "abc"):
        res = results[(product, gas)]
        dev = res["dev"].set_index("region")
        col, mk = PANEL_COLORS[product], PANEL_MARKERS[product]
        well = dev[dev["cells"] >= 3]  # 1-2 cell regions have unbounded CIs; clip those instead
        span = float(np.abs(np.r_[well["lo"], well["hi"]]).max()) * 1.08
        region_sig = res["p_region"] < 0.05
        for r in order:
            if r not in dev.index:
                continue
            d = dev.loc[r]
            sig = region_sig and (d["lo"] > 0 or d["hi"] < 0)
            lo, hi = max(d["lo"], -span), min(d["hi"], span)
            ax.plot([lo, hi], [ypos[r]] * 2, color=col if sig else "#9CA3AF", lw=1.0, zorder=2,
                    solid_capstyle="butt")
            for edge, clipped in ((-span, d["lo"] < -span), (span, d["hi"] > span)):
                if clipped:
                    ax.plot(edge, ypos[r], marker="<" if edge < 0 else ">", ms=3.5,
                            color="#9CA3AF", zorder=2)
            ax.plot(d["est"], ypos[r], marker=mk, ms=4.8, zorder=3,
                    mfc=col if sig else "white", mec=col if sig else "#6B7280", mew=0.9)
            ax.text(1.04, ypos[r], f"{int(d['cells'])}", transform=ax.get_yaxis_transform(),
                    ha="left", va="center", fontsize=6.5, color=MUTED)
        zero_line(ax, axis="x")
        ax.set_xlim(-span, span)
        ax.grid(axis="x")
        ax.spines["left"].set_visible(False)
        gas_tex = gas.replace("CH4", "CH$_4$").replace("CO2", "CO$_2$")
        ax.set_xlabel(f"Region effect ({unit})")
        p = res["p_region"]
        if p >= 0.01:
            ptxt = f"{p:.2f}"
        else:
            m, e = f"{p:.1e}".split("e")
            ptxt = f"{m}×10$^{{{int(e)}}}$"
        ax.set_title(f"({tag}) {product} {gas_tex}", loc="left", fontsize=9, fontweight="bold", pad=14)
        ax.text(0.0, 1.015, f"LRT: region p = {ptxt}, season p = {res['p_season']:.2g}",
                transform=ax.transAxes, fontsize=6.5, color=MUTED, ha="left", va="bottom")
        ax.text(1.04, 0.42, "cells", transform=ax.get_yaxis_transform(), fontsize=6.5, color=MUTED,
                ha="left", va="bottom")  # just above the first row, clear of the LRT line

    axes[0].set_yticks([ypos[r] for r in order])
    axes[0].set_yticklabels(order, fontsize=7.5)
    axes[0].set_ylim(-(y - 0.6) + 0.4, 0.6)
    for zone, (top, bottom) in zone_span.items():
        axes[0].annotate("", xy=(-0.47, top + 0.3), xytext=(-0.47, bottom - 0.3),
                         xycoords=("axes fraction", "data"),
                         arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.8))
        axes[0].text(-0.5, (top + bottom) / 2, zone, transform=axes[0].get_yaxis_transform(),
                     rotation=90, ha="right", va="center", fontsize=7.5, color=MUTED)

    save_figure(fig, name)


if __name__ == "__main__":
    regions = load_ghana_regions()
    results = {}

    for product, gas, unit in COMBOS:
        print(f"\n=== {product} {gas} ===")
        cell = build_aggregates(product, gas, regions)

        print("\n  -- Re-run regional test on aggregated cells --")
        rerun_regional_test(cell)

        print("\n  -- Mixed-effects model --")
        fit = fit_mixed_model(cell)
        fit["dev"] = region_deviations(fit, cell)
        results[(product, gas)] = fit
        print("  Region deviations from all-region mean (95% CI):")
        for r in fit["dev"].itertuples():
            print(f"    {r.region:15s} {r.est:+7.2f} [{r.lo:+7.2f}, {r.hi:+7.2f}]  cells={r.cells}")

    plot_forest(results, regions, "fig5_regional_variation_aggregated")
