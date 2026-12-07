"""WP6: robustness of the regional TROPOMI XCH4 differences (Equation 1 = scripts/experiment4_mixed_effects.py). Read-only on data/.

Equation 1 as coded: cell mean ~ C(region) + C(season) + (1|year) + (1|month) on region x year x month cells (>= 5 QC-passed soundings),
statsmodels MixedLM (crossed variance components, REML). Regional effects reported as deviations from the unweighted mean of all regions
(experiment4.region_deviations; Greater Accra +8.2 ppb [5.6, 10.9] in the manuscript).
 (a) as published: experiment4's own build_aggregates / fit_mixed_model / region_deviations, unchanged.
 (b) (a) + variance component for year-month.
 (c) (b) on soundings after excluding (i) soundings within 0.1 deg of water (MODIS NDVI<0 mask from tropomi_ch4_oversampled.npz, >0.5, dilated by 5 cells of 0.02 deg,
     exactly the 'near water' rule of experiment7) and (ii) soundings with |dALB| > 0.01 or |dAOT| > 0.01 (per-pixel anomalies from tropomi_ch4_anomalies.parquet).
 (c2) as (c) but cells with no MODIS land value (open sea) also count as water.
"""
import os, sys, warnings
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import statsmodels.formula.api as smf
from scipy import ndimage, stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
RES = os.path.join(ROOT, "revision", "results")
sys.path.insert(0, ROOT); sys.path.insert(0, os.path.join(ROOT, "scripts"))
warnings.filterwarnings("ignore")
import experiment4_mixed_effects as e4  # noqa: E402
from experiment2_seasonal_retention import season_of  # noqa: E402
from experiment3_regional_variation import assign_region, load_ghana_regions  # noqa: E402
from figstyle import apply_style, save_figure, place_legend, zero_line, INK, MUTED  # noqa: E402

log = []
def p(s=""):
    print(s, flush=True); log.append(str(s))

regions = load_ghana_regions()
PQ = os.path.join(ROOT, "data", "processed", "TROPOMI_CH4_ghana.parquet")
pf = pq.ParquetFile(PQ)
p(f"INPUT {os.path.relpath(PQ, ROOT)} rows={pf.metadata.num_rows:,}: " + ", ".join(f"{f.name}:{f.type}" for f in pf.schema_arrow))
AN = os.path.join(ROOT, "data", "processed", "covariates", "tropomi_ch4_anomalies.parquet")
pf2 = pq.ParquetFile(AN)
p(f"INPUT {os.path.relpath(AN, ROOT)} rows={pf2.metadata.num_rows:,}: " + ", ".join(f"{f.name}:{f.type}" for f in pf2.schema_arrow))
z = np.load(os.path.join(ROOT, "data", "processed", "covariates", "tropomi_ch4_oversampled.npz"))
p(f"INPUT data/processed/covariates/tropomi_ch4_oversampled.npz: water {z['water'].shape} {z['water'].dtype}, lon0={float(z['lon0'])}, lat0={float(z['lat0'])}, res={float(z['res'])}")
p(f"INPUT data/gadm41_GHA_shp/gadm41_GHA_1.shp: {len(regions)} regions")

# ------------------------------------------------------------------ (a) exactly as published
p("\n=== (a) as published (experiment4 functions, unchanged) ===")
cell_a = e4.build_aggregates("TROPOMI", "CH4", regions)
fit_a = e4.fit_mixed_model(cell_a)
dev_a = e4.region_deviations(fit_a, cell_a)

# ------------------------------------------------------------------ shared machinery for (b), (c)
def fit_ym(cell):
    agg = cell.copy()
    agg["region"] = agg["region"].astype(str); agg["season"] = agg["season"].astype(str)
    agg["year_month"] = agg["year"].astype(str) + "-" + agg["month"].astype(str).str.zfill(2)
    agg["year"] = agg["year"].astype(str); agg["month"] = agg["month"].astype(str)
    vc = {"year": "0 + C(year)", "month": "0 + C(month)", "year_month": "0 + C(year_month)"}
    m = smf.mixedlm("mean_value ~ C(region) + C(season)", groups=np.ones(len(agg)), vc_formula=vc, re_formula="0", data=agg).fit(reml=True)
    return {"reml_fit": m}, dict(zip(m.model.exog_vc.names, m.vcomp)), m.scale

cell_b = cell_a
fit_b, vc_b, sc_b = fit_ym(cell_b)
dev_b = e4.region_deviations(fit_b, cell_b)
p(f"\n(b) cells={len(cell_b)}; variance components {{{', '.join(f'{k}: {v:.1f}' for k, v in vc_b.items())}}}, residual {sc_b:.1f}")

# soundings with exclusions
d = pd.read_parquet(PQ, columns=["lat", "lon", "time", "value", "quality_pass"])
d = d[d["quality_pass"]].copy()
d["time"] = pd.to_datetime(d["time"])
an = pd.read_parquet(AN, columns=["time", "lat", "lon", "dalb", "daot"]).drop_duplicates(["time", "lat", "lon"])
n0 = len(d)
d = d.merge(an, on=["time", "lat", "lon"], how="left")
assert len(d) == n0
has_an = d["dalb"].notna() & d["daot"].notna()
p(f"\nQC-passed soundings {n0:,}; matched to a per-pixel albedo/aerosol anomaly: {int(has_an.sum()):,} ({100 * has_an.mean():.1f}%); unmatched {int((~has_an).sum()):,} are kept (anomaly unknown)")
exceed = (d["dalb"].abs() > 0.01) | (d["daot"].abs() > 0.01)
p(f"  |dALB|>0.01: {int((d['dalb'].abs() > 0.01).sum()):,}; |dAOT|>0.01: {int((d['daot'].abs() > 0.01).sum()):,}; either: {int(exceed.sum()):,}")
RES_G, LON0, LAT0 = float(z["res"]), float(z["lon0"]), float(z["lat0"])
W = z["water"]
def near_water_mask(include_sea):
    base = (np.nan_to_num(W) > 0.5) | (np.isnan(W) if include_sea else False)
    return ndimage.binary_dilation(base, iterations=int(round(0.1 / RES_G)))
ii = np.floor((d["lon"].to_numpy("float64") - LON0) / RES_G).astype(int)
jj = np.floor((d["lat"].to_numpy("float64") - LAT0) / RES_G).astype(int)
inb = (ii >= 0) & (ii < W.shape[1]) & (jj >= 0) & (jj < W.shape[0])
p(f"  soundings outside the water-mask grid: {int((~inb).sum())}")

def build_cell(dd):
    dd = assign_region(dd, regions).dropna(subset=["region"])
    dt = dd["time"]
    dd["year"], dd["month"] = dt.dt.year, dt.dt.month
    dd["season"] = dd["month"].map(season_of)
    c = dd.groupby(["region", "year", "month", "season"], observed=True)["value"].agg(n="count", mean_value="mean").reset_index()
    return c[c["n"] >= e4.MIN_SOUNDINGS_PER_CELL].reset_index(drop=True)

out = {}
for tag, sea in (("c", False), ("c2", True)):
    nw = near_water_mask(sea)
    near = np.zeros(len(d), bool); near[inb] = nw[jj[inb], ii[inb]]
    keep = ~near & ~exceed.to_numpy()
    p(f"\n=== ({tag}) {'sea counted as water too' if sea else 'MODIS water mask, as hotspot analysis'} ===")
    p(f"  within 0.1 deg of water: {int(near.sum()):,}; excluded by water or anomaly: {int((~keep).sum()):,}; kept {int(keep.sum()):,} of {n0:,}")
    cell = build_cell(d[keep][["lat", "lon", "time", "value"]].copy())
    p(f"  cells with n>=5: {len(cell)}; regions represented: {cell['region'].nunique()}/16")
    f, vc, sc = fit_ym(cell)
    p(f"  variance components {{{', '.join(f'{k}: {v:.1f}' for k, v in vc.items())}}}, residual {sc:.1f}")
    out[tag] = (e4.region_deviations(f, cell), cell)

# ------------------------------------------------------------------ assemble
def long(dev, fit, cell):
    n_cells = cell.groupby("region").size()
    r = dev.copy()
    r["se"] = (r["hi"] - r["est"]) / 1.96
    return pd.DataFrame({"region": r["region"], "fit": fit, "estimate": r["est"], "se": r["se"], "lo95": r["lo"], "hi95": r["hi"],
                         "cells": r["region"].map(n_cells).fillna(0).astype(int)})
LABELS = {"a": "a_published", "b": "b_plus_year_month_RE", "c": "c_excl_water_albedo_aerosol", "c2": "c2_as_c_sea_also_water"}
allr = pd.concat([long(dev_a, LABELS["a"], cell_a), long(dev_b, LABELS["b"], cell_b),
                  long(out["c"][0], LABELS["c"], out["c"][1]), long(out["c2"][0], LABELS["c2"], out["c2"][1])], ignore_index=True)
allr.to_csv(os.path.join(RES, "WP6_regional_effects.csv"), index=False)
piv = allr.pivot(index="region", columns="fit", values="estimate")
lo = allr.pivot(index="region", columns="fit", values="lo95"); hi = allr.pivot(index="region", columns="fit", values="hi95")
cells_p = allr.pivot(index="region", columns="fit", values="cells")
cols = list(LABELS.values())
rk = piv[cols].rank(ascending=False, method="min")
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30)
tab = pd.concat({"est": piv[cols].round(2), "rank": rk.astype("Int64")}, axis=1).sort_values(("est", cols[0]), ascending=False)
p("\nRegional effects (deviation from all-region mean, ppb) and ranks (1 = highest):\n" + tab.to_string())
p("\nGreater Accra: " + "; ".join(f"{LABELS[k]} {piv.loc['Greater Accra', LABELS[k]]:+.2f} [{lo.loc['Greater Accra', LABELS[k]]:+.2f}, {hi.loc['Greater Accra', LABELS[k]]:+.2f}] "
      f"(cells {int(cells_p.loc['Greater Accra', LABELS[k]])})" for k in LABELS))
p("\nRank agreement with (a): " + "; ".join(
    f"{LABELS[k]}: Spearman {stats.spearmanr(piv[cols[0]], piv[LABELS[k]]).statistic:.2f}, Kendall {stats.kendalltau(piv[cols[0]], piv[LABELS[k]]).statistic:.2f}, "
    f"regions changing rank {int((rk[cols[0]] != rk[LABELS[k]]).sum())}, max |rank change| {int((rk[cols[0]] - rk[LABELS[k]]).abs().max())}" for k in ("b", "c", "c2")))
for k in ("a", "b", "c", "c2"):
    sig = piv.index[(lo[LABELS[k]] > 0) | (hi[LABELS[k]] < 0)]
    p(f"  CI excludes 0 in {LABELS[k]}: {', '.join(f'{r} ({piv.loc[r, LABELS[k]]:+.1f})' for r in sig)}")

# ------------------------------------------------------------------ figure (three fits)
apply_style(font_size=8)
order = list(piv[cols[0]].sort_values().index)          # lowest at bottom, highest at top, by fit (a)
STY = [("a", "(a) as published", "#2166AC", "o"), ("b", "(b) + year-month random intercept", "#D6761C", "s"),
       ("c", "(c) (b) excl. near water and albedo/aerosol anomalies", "#4D4D4D", "^")]
fig, ax = plt.subplots(figsize=(7.2, 6.4))
off = {"a": 0.22, "b": 0.0, "c": -0.22}
for yi, r in enumerate(order):
    for k, lab, col, mk in STY:
        f = LABELS[k]
        e, l, h = piv.loc[r, f], lo.loc[r, f], hi.loc[r, f]
        ax.plot([l, h], [yi + off[k]] * 2, color=col, lw=1.0, alpha=0.9, solid_capstyle="butt", zorder=2)
        ax.plot(e, yi + off[k], marker=mk, ms=4.2, color=col, mec="white", mew=0.5, zorder=3, ls="none", label=lab if yi == 0 else None)
zero_line(ax, axis="x")
ax.set_yticks(range(len(order)))
ax.set_yticklabels(order, fontsize=8)
ax.set_xlabel("Region effect on TROPOMI XCH$_4$ (ppb, deviation from the all-region mean; 95% CI)")
ax.grid(axis="x"); ax.tick_params(axis="y", length=0)
ga = order.index("Greater Accra")
ax.annotate(f"Greater Accra: {piv.loc['Greater Accra', cols[0]]:+.1f}, {piv.loc['Greater Accra', cols[1]]:+.1f}, {piv.loc['Greater Accra', cols[2]]:+.1f} ppb",
            (hi.loc["Greater Accra", cols[0]], ga + 0.22), xytext=(-8, -16), textcoords="offset points", ha="right", va="top", fontsize=7, color=MUTED)
fig.tight_layout()
place_legend([ax], locs=("lower right", "upper left", "lower left"), fontsize=7)
save_figure(fig, "WP6_regional_effects", out_dir=RES)
with open(os.path.join(RES, "WP6_printout.txt"), "w", encoding="utf-8") as fh:
    fh.write("\n".join(log) + "\n")
