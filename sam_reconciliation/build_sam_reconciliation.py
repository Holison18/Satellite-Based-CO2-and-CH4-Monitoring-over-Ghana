"""Build the SAM scene reconciliation CSVs. Reads project data; writes only to sam_reconciliation/."""
import os, sys
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE) if os.path.basename(HERE) == "sam_reconciliation" else os.getcwd()
OUT = os.path.join(ROOT, "sam_reconciliation")
sys.path[:0] = [ROOT, os.path.join(ROOT, "scripts")]
import warnings; warnings.filterwarnings("ignore")
import numpy as np, pandas as pd
from scipy import stats
import experiment8_co2_hotspots as e8     # the analysis code, imported unmodified
import plume_tools as pt
from era5_winds import Winds, ensemble

A = e8.ACCRA
GAP = pd.Timedelta(minutes=2)
winds = Winds()
raw = pd.read_parquet(os.path.join(e8.DATA_DIR, "OCO-3_CO2_ghana.parquet"))
sam = raw[raw.operation_mode == 4].sort_values("time").copy()
sam["near"] = np.hypot(sam.lat - A[0], sam.lon - A[1]) <= 0.3     # as experiment8b within()
sam["date"] = sam.time.dt.strftime("%Y-%m-%d")
sam["seq"] = sam.time.diff().gt(GAP).cumsum()                     # gaps on ATTEMPTED soundings

# The code filters to quality_pass BEFORE splitting. Check both splits hold the same retained soundings.
ret = sam[sam.quality_pass].copy()
ret["cseq"] = ret.time.diff().gt(GAP).cumsum()
assert (ret.groupby("cseq").seq.nunique() == 1).all() and (ret.groupby("seq").cseq.nunique() == 1).all()

code, _ = e8.sam_scenes(winds)                                    # the six scenes the code selects
saved = pd.read_csv(os.path.join(e8.COV_DIR, "oco3_sam_accra.csv"))
for c in saved.columns[2:]:
    assert np.allclose(saved[c], code[c], equal_nan=True), c
code["date"] = code.time.dt.strftime("%Y-%m-%d")
code = code.set_index("date")
assert code.index.is_unique


def evaluate(g):
    """Replicates experiment8_co2_hotspots.py lines 122-148 for any retained sequence (no filters)."""
    t = g.time.iloc[len(g) // 2]
    w = winds.at(t, *A)
    u, v = float(w["u10"][0]), float(w["v10"][0])
    out = {"wind_time": t, "ERA5_wind_dir_10m": (np.degrees(np.arctan2(-u, -v)) + 360) % 360,
           "ERA5_wind_speed_10m": np.hypot(u, v)}
    if not np.isfinite(u):
        return out
    lat, lon, X = g.lat.to_numpy(), g.lon.to_numpy(), g.value.to_numpy()
    x, y = pt.to_wind_frame(lat, lon, *A, u, v)
    up = x < -5000
    bg = np.median(X[up]) if up.sum() >= e8.UP_MIN else np.percentile(X, 25)
    dX = X - bg
    down = (x > 5000) & (x < 40000) & (np.abs(y) < e8.HALF_W)
    box = (x < -5000) & (x > -40000) & (np.abs(y) < e8.HALF_W)
    out.update(n_down=int(down.sum()), n_upbox=int(box.sum()), n_bg_upwind=int(up.sum()))
    ok = down.sum() >= 5 and box.sum() >= 5
    out["contrast"] = dX[down].mean() - dX[box].mean() if ok else np.nan
    out["p"] = stats.ttest_ind(dX[down], dX[box], equal_var=False, alternative="greater").pvalue if ok else np.nan
    dc = pt.column_kg_m2(dX, "CO2")
    for name, (uu, vv) in zip(["10m", "100m", "layer"], ensemble(w)):
        uu, vv = float(uu[0]), float(vv[0])
        xw, yw = pt.to_wind_frame(lat, lon, *A, uu, vv)
        n, f = [], []
        for a0 in np.arange(5000.0, 40000.0, e8.BIN_M):
            m = (xw >= a0) & (xw < a0 + e8.BIN_M) & (np.abs(yw) < e8.HALF_W)
            n.append(int(m.sum()))
            if m.sum() >= 5:
                f.append(np.hypot(uu, vv) * dc[m].mean() * 2 * e8.HALF_W)
        out[f"bins_{name}"] = "/".join(map(str, n))
        out[f"flux_{name}"] = np.mean(f) * pt.KG_S_TO_MT_YR if len(f) >= 2 else np.nan
    q = np.array([out[f"flux_{k}"] for k in ("10m", "100m", "layer")])
    out["flux_mean"], out["flux_sd"] = np.nanmean(q), np.nanstd(q)
    return out


rows, diag = [], []
for k, (seq, g) in enumerate(sam.groupby("seq"), 1):
    r = g[g.quality_pass]
    date = g.date.iloc[0]
    assert g.date.nunique() == 1 and g.source_file.nunique() == 1
    e = evaluate(r) if len(r) else {}
    n = len(r)
    dist = np.hypot(r.lat.mean() - A[0], r.lon.mean() - A[1]) if n else np.nan
    selected = date in code.index
    c = code.loc[date] if selected else None
    assert selected == bool(n >= 50 and dist <= 0.55 and np.isfinite(e.get("ERA5_wind_speed_10m", np.nan)))
    in_con = bool(selected and np.isfinite(c.contrast_ppm))
    in_flux = bool(selected and np.isfinite(c.Q_Mt_yr))
    why = []
    if n < 50:
        why.append(f"not a flux scene: {n} retained in sequence (<50)")
    elif not selected:
        why.append(f"not a flux scene: retained-sounding centroid {dist:.3f} deg from Accra-Tema (>0.55)")
    else:
        if not in_con:
            short = [f"{lab} box {m} (<5)" for lab, m in (("downwind", e["n_down"]), ("upwind", e["n_upbox"])) if m < 5]
            why.append("no contrast: " + ", ".join(short))
        if not in_flux:
            why.append("no flux: fewer than 2 downwind bins with >=5 soundings under every wind")
    row = {
        "date": date, "sequence_id": f"S{k:02d}",
        "start_time_utc": g.time.min().strftime("%Y-%m-%d %H:%M:%S.%f")[:-3],
        "end_time_utc": g.time.max().strftime("%Y-%m-%d %H:%M:%S.%f")[:-3],
        "n_attempted": len(g), "n_retained": n,
        "n_attempted_within_0.3deg": int(g.near.sum()), "n_retained_within_0.3deg": int(r.near.sum()),
        "n_retained_downwind_box": e.get("n_down", 0 if n == 0 else np.nan),
        "n_retained_upwind_box": e.get("n_upbox", 0 if n == 0 else np.nan),
        "passes_50_threshold": f"{'Y' if n >= 50 else 'N'} (retained in whole sequence = {n})",
        "used_in_contrast": "Y" if in_con else "N", "used_in_flux": "Y" if in_flux else "N",
        "reason_if_excluded": "; ".join(why),
        "flux_10m": c.Q_u10 if selected else np.nan, "flux_100m": c.Q_u100 if selected else np.nan,
        "flux_layer_mean": c.Q_upl if selected else np.nan,
        "ERA5_wind_dir_10m": e.get("ERA5_wind_dir_10m", np.nan),
        "ERA5_wind_speed_10m": e.get("ERA5_wind_speed_10m", np.nan),
        # extra columns
        "selected_flux_scene": "Y" if selected else "N",
        "retained_centroid_dist_deg": dist,
        "first_retained_utc": r.time.min().strftime("%H:%M:%S.%f")[:-3] if n else "",
        "last_retained_utc": r.time.max().strftime("%H:%M:%S.%f")[:-3] if n else "",
        "flux_mean_across_winds": c.Q_Mt_yr if selected else np.nan,
        "flux_sd_across_winds": c.Q_sd_Mt_yr if selected else np.nan,
        "contrast_ppm": c.contrast_ppm if selected else np.nan,
        "p_contrast_one_sided": c.p_contrast if selected else np.nan,
    }
    rows.append(row)
    if n >= 50:
        diag.append({"date": date, "dist": dist, "selected": selected, **e})

seq = pd.DataFrame(rows)
for col in ("n_retained_downwind_box", "n_retained_upwind_box"):
    seq[col] = seq[col].astype("Int64")
os.makedirs(OUT, exist_ok=True)
seq.to_csv(os.path.join(OUT, "sam_scene_reconciliation.csv"), index=False, float_format="%.4f")

# Date level: sum counts; sequence-level values carry over only because every date has one sequence.
assert seq.date.is_unique
date = seq.assign(n_sequences=1)
date.to_csv(os.path.join(OUT, "sam_scene_reconciliation_by_date.csv"), index=False, float_format="%.4f")

pd.set_option("display.width", 250)
print(pd.DataFrame(diag).T.to_string())
tot = lambda s: tuple(int(s[c].sum()) for c in ["n_attempted", "n_retained", "n_attempted_within_0.3deg", "n_retained_within_0.3deg"])
u = seq["n_attempted_within_0.3deg"] > 0
print("sequences", len(seq), "dates", seq.date.nunique(), "retained seqs", ret.cseq.nunique())
print("all", tot(seq)); print("urban", u.sum(), tot(seq[u])); print("other", (~u).sum(), tot(seq[~u]))
print("urban retained dates", (seq["n_retained_within_0.3deg"] > 0).sum())
print(seq[(~u) & (seq.n_retained > 0)][["date", "n_retained"]])
print(seq[seq.n_retained >= 20].iloc[:, :10].to_string())
for s in (1, 2, 5, 10, 15, 20, 30, 45, 60):
    for lab, d in (("att", sam), ("ret", ret)):
        g = d.time.diff().gt(pd.Timedelta(seconds=s)).cumsum()
        near = d.date.isin(sam[sam.near].date)
        print(f"gap {s}s {lab}: {g.nunique()} seqs; urban-date {g[near].nunique()} other {g[~near].nunique()}")
print("max gap within a date (s): att", sam.groupby("date").time.apply(lambda t: t.diff().max()).max(),
      "ret", ret.groupby("date").time.apply(lambda t: t.diff().max()).max())
