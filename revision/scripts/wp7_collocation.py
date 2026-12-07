"""WP7 step 3: separation distance and time difference for every product pair of the Section 3.2 collocation (experiment9_cross_instrument.py).
Read-only on data/. Uses experiment9's own load_passed / COLOC / PRODUCTS / CELL_DEG / haversine_km; reproduces collocate() but keeps the matched reference soundings.
Target unit = (day, 0.25 deg cell) of target soundings (mean lat/lon, as in collocate()); matched references = reference soundings within +/- dt days and <= radius km of the unit centroid.
Unit time = mean time of the unit's target soundings. Separation = haversine km unit centroid -> reference sounding; time difference = |reference time - unit mean time| in hours.
The sparser instrument (fewer distinct days) is the target, as in experiment9.run_gas.
"""
import os, sys
import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
RES = os.path.join(ROOT, "revision", "results")
sys.path.insert(0, ROOT); sys.path.insert(0, os.path.join(ROOT, "scripts"))
import experiment9_cross_instrument as e9  # noqa: E402

log = []
def p(s=""):
    print(s, flush=True); log.append(str(s))

cache = {}
def get(prod, gas):
    if (prod, gas) not in cache:
        d = e9.load_passed(prod, gas)
        p(f"INPUT {prod}_{gas}_ghana.parquet via experiment9.load_passed: {len(d):,} QC-passed soundings; columns {list(d.columns)}; days {d['day'].nunique()}")
        d["tsec"] = (d["time"] - pd.Timestamp("1970-01-01")).dt.total_seconds()   # unit-safe (parquets mix ns and us timestamps)
        cache[(prod, gas)] = d
    return cache[(prod, gas)]

def collocate_pairs(tgt, ref, dt_days, rad_km):
    units = (tgt.assign(cy=np.floor(tgt["lat"] / e9.CELL_DEG), cx=np.floor(tgt["lon"] / e9.CELL_DEG))
             .groupby(["day", "cy", "cx"]).agg(lat=("lat", "mean"), lon=("lon", "mean"), tsec=("tsec", "mean"), n=("lat", "size")).reset_index())
    ref_by_day = {d: g[["lat", "lon", "tsec"]].to_numpy("float64") for d, g in ref.groupby("day")}
    window = pd.to_timedelta(np.arange(-dt_days, dt_days + 1), unit="D")
    all_d, all_t, near_d, near_t, matched_days, n_units = [], [], [], [], set(), 0
    for u in units.itertuples(index=False):
        parts = [ref_by_day[d] for d in u.day + window if d in ref_by_day]
        if not parts:
            continue
        r = np.vstack(parts)
        dist = e9.haversine_km(u.lat, u.lon, r[:, 0], r[:, 1])
        near = dist <= rad_km
        if near.any():
            n_units += 1
            matched_days.add(u.day)
            dd = dist[near]; tt = np.abs(r[near, 2] - u.tsec) / 3600.0
            all_d.append(dd); all_t.append(tt)
            k = np.argmin(dd); near_d.append(dd[k]); near_t.append(tt[k])
    return (np.concatenate(all_d) if all_d else np.array([]), np.concatenate(all_t) if all_t else np.array([]),
            np.array(near_d), np.array(near_t), n_units, len(matched_days), len(units))

rows = []
for gas in ("CO2", "CH4"):
    prods = e9.PRODUCTS[gas]
    dt_days, rad = e9.COLOC[gas]
    p(f"\n{gas}: collocation window +/- {dt_days} day(s), {rad} km (experiment9.COLOC)")
    for i, a in enumerate(prods):
        for b in prods[i + 1:]:
            da, db = get(a, gas), get(b, gas)
            tgt, oth = (a, b) if da["day"].nunique() <= db["day"].nunique() else (b, a)
            dd, tt, nd, nt, n_units, n_days, n_all_units = collocate_pairs(get(tgt, gas), get(oth, gas), dt_days, rad)
            if n_days < 3:
                p(f"  {tgt} vs {oth}: only {n_days} collocated days, skipped by experiment9 (<3)"); continue
            for basis, d_, t_ in (("all matched target-unit/reference-sounding pairs", dd, tt), ("nearest reference sounding per target unit", nd, nt)):
                rows.append(dict(gas=gas, target=tgt, reference=oth, window_days=dt_days, window_km=rad, basis=basis,
                                 n_pairs=len(d_), n_target_units_matched=n_units, n_target_units=n_all_units, n_collocated_days=n_days,
                                 dist_km_median=np.median(d_), dist_km_p95=np.percentile(d_, 95),
                                 dt_hours_median=np.median(t_), dt_hours_p95=np.percentile(t_, 95)))
            p(f"  {tgt} vs {oth}: {n_units}/{n_all_units} units matched, {n_days} days, {len(dd):,} pairs; "
              f"distance median {np.median(dd):.1f} / p95 {np.percentile(dd, 95):.1f} km; |dt| median {np.median(tt):.2f} / p95 {np.percentile(tt, 95):.2f} h")
out = pd.DataFrame(rows)
out.to_csv(os.path.join(RES, "WP7_collocation_distances.csv"), index=False)
ref = pd.read_csv(os.path.join(ROOT, "data", "processed", "covariates", "cross_instrument_pairs.csv"))
p(f"\nINPUT data/processed/covariates/cross_instrument_pairs.csv rows={len(ref)} columns={list(ref.columns)} (cross-check of collocated days)")
chk = out[out["basis"].str.startswith("nearest")][["gas", "target", "reference", "n_collocated_days"]].merge(
    ref[["gas", "target", "other", "n_days"]], left_on=["gas", "target", "reference"], right_on=["gas", "target", "other"], how="left")
chk["match"] = chk["n_collocated_days"] == chk["n_days"]
p(chk.to_string(index=False))
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30)
p("\n" + out.round(2).to_string(index=False))
with open(os.path.join(RES, "WP7_printout.txt"), "w", encoding="utf-8") as fh:
    fh.write("\n".join(log) + "\n")
