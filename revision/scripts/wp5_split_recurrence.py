"""WP5: split-period recurrence of the TROPOMI XCH4 hotspot clusters.

Wraps scripts/experiment7_ch4_hotspots.py WITHOUT modifying it: its functions (pass1_anomalies, artefact_regression, oversample, cell_stats,
bh_qvalues, ghana_mask, find_clusters) and constants (QA_MIN, thresholds MIN_SCENES=30, MIN_ENH=5, FDR_Q=0.01, MIN_CELLS=25, ...) are used as they are.
Only e7.load_scenes is replaced in memory by a date-filtered wrapper of the original generator. Nothing is written to data/.
The MODIS water mask is read from the saved full-record npz (modis_water_mask() is deterministic and does not depend on the scenes).
Full-record cluster cells: find_clusters() re-run on the saved full-record grids (reproduces tropomi_ch4_hotspots.csv; checked below).
"""
import os, sys, warnings
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from scipy import ndimage

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
RES = os.path.join(ROOT, "revision", "results")
sys.path.insert(0, ROOT); sys.path.insert(0, os.path.join(ROOT, "scripts"))
warnings.filterwarnings("ignore", category=RuntimeWarning)
import experiment7_ch4_hotspots as e7  # noqa: E402

log = []
def p(s=""):
    print(s, flush=True); log.append(str(s))

COV = os.path.join(ROOT, "data", "processed", "covariates")
SCN = os.path.join(ROOT, "data", "processed", "tropomi_scenes")
z = np.load(os.path.join(COV, "tropomi_ch4_oversampled.npz"))
saved = pd.read_csv(os.path.join(COV, "tropomi_ch4_hotspots.csv"))
p("INPUT data/processed/covariates/tropomi_ch4_oversampled.npz arrays: " + ", ".join(f"{k}{z[k].shape}" for k in z.files))
p(f"INPUT data/processed/covariates/tropomi_ch4_hotspots.csv rows={len(saved)} columns={list(saved.columns)}")
first = next(f for f in sorted(os.listdir(SCN)) if pq.ParquetFile(os.path.join(SCN, f)).metadata.num_rows)
pf = pq.ParquetFile(os.path.join(SCN, first))
p(f"INPUT data/processed/tropomi_scenes/orbit_*.parquet ({len(os.listdir(SCN))} files; first non-empty {first}, rows={pf.metadata.num_rows}) columns: "
  + ", ".join(f"{f.name}:{f.type}" for f in pf.schema_arrow))

# ---------------------------------------------------------------- full-record clusters (same cells as Table 3)
shp = (e7.NY, e7.NX)
inside, water = z["inside"], z["water"]
lab_full, tab_full = e7.find_clusters(z["mean_c"], z["mean_raw"], z["t"], z["q"], z["N"], water, z["dalb"], z["daot"], inside)
tab_full = tab_full.reset_index(drop=True)
ok = (len(tab_full) == len(saved)) and np.allclose(tab_full["mean_enh_corr_ppb"], saved["mean_enh_corr_ppb"]) and (tab_full["cluster"].to_numpy() == saved["cluster"].to_numpy()).all()
p(f"\nFull-record clusters recomputed from saved grids: {len(tab_full)}; identical to saved hotspots.csv: {ok}")
tab_full["rank"] = np.arange(1, len(tab_full) + 1)   # Table 3 / figure numbering = rank by mean corrected enhancement (map labels use Index+1)
cells_full = {int(r.cluster): (lab_full == int(r.cluster)) for r in tab_full.itertuples()}

# ---------------------------------------------------------------- subset wrapper
_orig_load = e7.load_scenes
def run_period(start, end, name):
    s, e = pd.Timestamp(start), pd.Timestamp(end)
    def subset():
        for df in _orig_load():
            d0 = df["time"].min().normalize()
            if s <= d0 <= e:
                yield df
    e7.load_scenes = subset
    try:
        p(f"\n=== {name}: scenes dated {start} to {end} ===")
        px = e7.pass1_anomalies()
        n_sc = px["orbit"].nunique()
        p(f"  {len(px):,} QA>0.5 pixels in {n_sc} scenes")
        beta, r2, px["dx_c"] = e7.artefact_regression(px)
        p(f"  artefact regression: b_alb={beta[1]:.1f}, b_aot={beta[2]:.1f}, b_alt={beta[3]:.2f}, R2={r2:.3f}")
        acc, N = e7.oversample(px, ["dx", "dx_c", "dalb", "daot"])
        mean_raw, _, _ = e7.cell_stats(*acc["dx"], N)
        mean_c, t, pv = e7.cell_stats(*acc["dx_c"], N)
        dalb, _, _ = e7.cell_stats(*acc["dalb"], N)
        daot, _, _ = e7.cell_stats(*acc["daot"], N)
        sh = (e7.NY, e7.NX)
        g = {k: v.reshape(sh) for k, v in dict(mean_raw=mean_raw, mean_c=mean_c, t=t, N=N, dalb=dalb, daot=daot).items()}
        q = e7.bh_qvalues(np.where(inside.ravel(), pv, np.nan)).reshape(sh)
        lab, table = e7.find_clusters(g["mean_c"], g["mean_raw"], g["t"], q, g["N"], water, g["dalb"], g["daot"], inside)
        p(f"  clusters found with the full-record thresholds: {len(table)}")
        if len(table):
            pd.set_option("display.width", 250)
            p(table[["cluster", "lat", "lon", "cells", "area_km2", "mean_enh_corr_ppb", "mean_enh_raw_ppb", "median_scenes", "nearest_place", "artefact_flag"]].to_string(index=False))
        return dict(g=g, q=q, lab=lab, table=table.reset_index(drop=True), n_scenes=n_sc, regression=(beta, r2))
    finally:
        e7.load_scenes = _orig_load

early = run_period("2019-01-01", "2022-12-31", "EARLY")
late = run_period("2023-01-01", "2026-08-31", "LATE")
for res, nm in ((early, "early"), (late, "late")):
    t = res["table"].copy()
    t.insert(0, "period", nm)
    t.to_csv(os.path.join(RES, f"WP5_clusters_{nm}.csv"), index=False)

# ---------------------------------------------------------------- per-cluster metrics on the full-record cells
def metrics(res, m):
    g = res["g"]
    return (float(np.nanmean(g["mean_c"][m])), float(np.nanmean(g["mean_raw"][m])), float(np.median(g["N"][m])),
            float(np.nanmedian(g["N"][m])))

def recovered(res, m):
    lab = res["lab"]
    ids = lab[m]; ids = ids[ids > 0]
    if ids.size == 0 or len(res["table"]) == 0:
        return False, 0.0, None
    keep = set(res["table"]["cluster"])   # labels that passed MIN_CELLS
    best, bl = 0, None
    for k in np.unique(ids):
        if k in keep:
            ov = int(((lab == k) & m).sum())
            if ov > best: best, bl = ov, int(k)
    frac = best / int(m.sum())
    return frac >= 0.5, frac, bl

rows = []
for r in tab_full.itertuples():
    m = cells_full[int(r.cluster)]
    em, er, es, _ = metrics(early, m)
    lm, lr, ls, _ = metrics(late, m)
    rec_e, fe, le = recovered(early, m)
    rec_l, fl, ll = recovered(late, m)
    rows.append(dict(cluster=r.rank, area_km2=r.area_km2, full_mean=r.mean_enh_corr_ppb, early_mean=em, late_mean=lm,
                     early_scenes=es, late_scenes=ls, recovered_early=rec_e, recovered_late=rec_l,
                     recurs_both=bool(em >= e7.MIN_ENH and lm >= e7.MIN_ENH),
                     label_id=int(r.cluster), nearest_place=r.nearest_place, n_cells=int(r.cells), full_scenes_median=r.median_scenes,
                     full_raw_mean=r.mean_enh_raw_ppb, early_raw_mean=er, late_raw_mean=lr,
                     early_overlap_frac=fe, late_overlap_frac=fl, early_matching_label=le, late_matching_label=ll,
                     artefact_flag=r.artefact_flag))
T = pd.DataFrame(rows)
T.to_csv(os.path.join(RES, "WP5_table3_recurrence.csv"), index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30)
p("\n" + T[["cluster", "label_id", "nearest_place", "area_km2", "full_mean", "early_mean", "late_mean", "early_scenes", "late_scenes",
            "recovered_early", "recovered_late", "recurs_both"]].round(2).to_string(index=False))
p(f"\nrecurs_both (>= {e7.MIN_ENH} ppb in both halves): {int(T['recurs_both'].sum())} of {len(T)}; recovered by the early search: {int(T['recovered_early'].sum())}; late: {int(T['recovered_late'].sum())}")

# cluster 11: mean before/after artefact regression
p("\nCluster 11 before/after artefact regression (mean over the full-record cells; raw -> corrected, ppb)")
for lbl, sel in (("Table 3 rank 11", T[T["cluster"] == 11]), ("saved cluster id 11", T[T["label_id"] == 11])):
    for r in sel.itertuples():
        p(f"  {lbl} (id {r.label_id}, {r.nearest_place}, {r.n_cells} cells): full {r.full_raw_mean:.2f} -> {r.full_mean:.2f}; "
          f"early {r.early_raw_mean:.2f} -> {r.early_mean:.2f}; late {r.late_raw_mean:.2f} -> {r.late_mean:.2f}")
p(f"Regression coefficients - early: b_alb={early['regression'][0][1]:.1f}, b_aot={early['regression'][0][2]:.1f}, b_alt={early['regression'][0][3]:.2f}, R2={early['regression'][1]:.3f}; "
  f"late: b_alb={late['regression'][0][1]:.1f}, b_aot={late['regression'][0][2]:.1f}, b_alt={late['regression'][0][3]:.2f}, R2={late['regression'][1]:.3f}")
p(f"scenes used: early {early['n_scenes']}, late {late['n_scenes']}")
with open(os.path.join(RES, "WP5_printout.txt"), "w", encoding="utf-8") as fh:
    fh.write("\n".join(log) + "\n")
