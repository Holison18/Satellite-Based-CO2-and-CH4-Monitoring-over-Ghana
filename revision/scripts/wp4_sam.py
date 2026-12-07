"""WP4: scene-level urban test, Accra-Tema OCO-3 SAM. Read-only on data/. Quality filters unchanged (quality_pass).
Centre ACCRA = (5.63 N, 0.10 W), radius 0.3 deg (planar degrees), as scripts/experiment8_co2_hotspots.py and experiment8b_sam_urban.py.
Main background = month-matched, as in experiment8b: QC-passed OCO-3 nadir+glint (operation_mode 0,1) over Ghana in the same year-month.
Wind-rotated scenes reproduce experiment8.sam_scenes() (>=50 retained, centroid <= 0.55 deg, ERA5 10 m wind, boxes 5-40 km, |y|<25 km, >=5 per box).
"""
import os, sys
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from scipy import stats

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
RES = os.path.join(ROOT, "revision", "results")
sys.path.insert(0, os.path.join(ROOT, "scripts"))
log = []
def p(s=""):
    print(s); log.append(str(s))

ACCRA, RADIUS = (5.63, -0.10), 0.3
PQ = os.path.join(ROOT, "data", "processed", "OCO-3_CO2_ghana.parquet")
pf = pq.ParquetFile(PQ)
p(f"INPUT {os.path.relpath(PQ, ROOT)} rows={pf.metadata.num_rows:,}")
for f in pf.schema_arrow: p(f"    {f.name:<16}{f.type}")
d = pd.read_parquet(PQ)
d["time"] = pd.to_datetime(d["time"])
d["ym"] = d["time"].dt.to_period("M")
d["date"] = d["time"].dt.normalize()
d["r"] = np.hypot(d["lat"] - ACCRA[0], d["lon"] - ACCRA[1])
sam_q = d[(d["operation_mode"] == 4) & d["quality_pass"]]
urban = sam_q[sam_q["r"] <= RADIUS]
p(f"SAM retained: {len(sam_q):,}; within {RADIUS} deg of centre: {len(urban)} on {urban['date'].nunique()} dates (manuscript: 538 / 12)")
nadir_glint = d[d["quality_pass"] & d["operation_mode"].isin([0, 1])]

def per_date(bg_mean_fn, label):
    rows = []
    for dt, g in urban.groupby("date"):
        bgv = bg_mean_fn(dt, g)
        rows.append(dict(date=dt.date(), urban_mean=g["value"].mean(), urban_n=len(g), urban_sd=g["value"].std(ddof=1),
                         **{f"bg_mean_{label}": bgv[0], f"bg_n_{label}": bgv[1], f"diff_{label}": (g["value"].mean() - bgv[0]) if bgv[1] else np.nan}))
    return pd.DataFrame(rows)

# ---- A: main (month-matched, Ghana-wide nadir+glint)
def bg_main(dt, g):
    b = nadir_glint[nadir_glint["ym"] == dt.to_period("M")]["value"]
    return (b.mean(), len(b)) if len(b) else (np.nan, 0)
main = per_date(bg_main, "main")
# ---- B: same-day SAM soundings 0.3-1.0 deg from centre
ann = sam_q[(sam_q["r"] > RADIUS) & (sam_q["r"] <= 1.0)]
def bg_sameday(dt, g):
    b = ann[ann["date"] == dt]["value"]
    return (b.mean(), len(b)) if len(b) else (np.nan, 0)
sd = per_date(bg_sameday, "sameday_ring")[["date", "bg_mean_sameday_ring", "bg_n_sameday_ring", "diff_sameday_ring"]]
# ---- C: nadir/glint south of 7 N, same year-month
ngs = nadir_glint[nadir_glint["lat"] < 7.0]
def bg_south(dt, g):
    b = ngs[ngs["ym"] == dt.to_period("M")]["value"]
    return (b.mean(), len(b)) if len(b) else (np.nan, 0)
so = per_date(bg_south, "south7N")[["date", "bg_mean_south7N", "bg_n_south7N", "diff_south7N"]]
V = main.merge(sd, on="date").merge(so, on="date")
V.insert(1, "year_month", [str(pd.Timestamp(x).to_period("M")) for x in V["date"]])
V.to_csv(os.path.join(RES, "WP4_scene_values.csv"), index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30)
p("\n" + V.round(2).to_string(index=False))

def summarise(diff, name):
    x = pd.Series(diff).dropna().to_numpy()
    n = len(x); m = x.mean(); s = x.std(ddof=1); se = s / np.sqrt(n)
    tc = stats.t.ppf(0.975, n - 1)
    t, pt_ = stats.ttest_1samp(x, 0)
    try: pw = stats.wilcoxon(x).pvalue
    except ValueError: pw = np.nan
    return dict(analysis=name, n_dates=n, mean_diff_ppm=m, sd=s, se=se, ci95_lo=m - tc * se, ci95_hi=m + tc * se,
                t=t, df=n - 1, p_t_two_sided=pt_, p_wilcoxon_two_sided=pw, n_positive=int((x > 0).sum()))
summ = [summarise(V["diff_main"], "per-date: month-matched Ghana nadir+glint background (12 dates with urban soundings; dates lacking a background dropped)"),
        summarise(V["diff_sameday_ring"], "background = same-day SAM soundings 0.3-1.0 deg from centre"),
        summarise(V["diff_south7N"], "background = nadir/glint south of 7N, same year-month")]
summ[1]["note"] = f"{int(V['diff_sameday_ring'].notna().sum())} of 12 dates have same-day ring soundings; min ring n = {int(V.loc[V['bg_n_sameday_ring']>0,'bg_n_sameday_ring'].min())}"
summ[0]["note"] = (f"{int(V['diff_main'].notna().sum())} of 12 dates have a background (2026-05 has no nadir/glint soundings); "
                   f"background n per month ranges {int(V.loc[V['bg_n_main']>0,'bg_n_main'].min())}-{int(V['bg_n_main'].max())}")
summ[2]["note"] = f"months without background excluded: {int(V['diff_south7N'].isna().sum())}; min bg n = {int(V['bg_n_south7N'].min())}"

# reproduction of the reported pooled number
months = urban["ym"].unique()
bgp = nadir_glint[nadir_glint["ym"].isin(months)]
tw, pw_ = stats.ttest_ind(urban["value"], bgp["value"], equal_var=False)
p(f"\nPooled check (experiment8b): urban n={len(urban)} mean {urban['value'].mean():.2f}; background n={len(bgp)} mean {bgp['value'].mean():.2f} "
  f"({len(months)} year-months); diff {urban['value'].mean() - bgp['value'].mean():+.3f} ppm, Welch p={pw_:.3f}")
summ.append(dict(analysis="reference: pooled sounding-level Welch (reported -0.28 ppm)", n_dates=urban["date"].nunique(),
                 mean_diff_ppm=urban["value"].mean() - bgp["value"].mean(), p_t_two_sided=pw_,
                 note=f"urban n={len(urban)}, background n={len(bgp)} in {len(months)} year-months; soundings as units, not dates"))

# month-stratified version of the pooled comparison: each month's urban soundings vs that month's own background mean,
# weighted by the number of urban soundings (removes the mismatch between urban and background month composition)
bym = []
for ym, g in urban.groupby("ym"):
    b = nadir_glint[nadir_glint["ym"] == ym]["value"]
    if len(b): bym.append((len(g), g["value"].mean() - b.mean(), len(b)))
wts = np.array([a for a, _, _ in bym], float); dif_m = np.array([b for _, b, _ in bym])
strat = float((wts * dif_m).sum() / wts.sum())
comp = urban.groupby("ym").size().rename("urban_n").to_frame().join(
    nadir_glint[nadir_glint["ym"].isin(months)].groupby("ym").size().rename("bg_n")).fillna(0)
p("\nMonth composition (urban soundings vs background soundings per year-month):\n" + comp.astype(int).to_string())
p(f"Month-stratified difference (urban-count-weighted, months with a background): {strat:+.3f} ppm over {int(wts.sum())} urban soundings")
summ.append(dict(analysis="reference: month-stratified pooled difference (weights = urban soundings per month)", n_dates=len(bym),
                 mean_diff_ppm=strat, note=f"{int(wts.sum())} urban soundings in {len(bym)} months with a background; no test (months, not independent units)"))

# ---------------------------------------------------------------- wind-rotated scenes
import plume_tools as pt
from era5_winds import Winds
p("\nLoading ERA5 hourly winds (read-only)...")
winds = Winds()
s = sam_q.sort_values("time").copy()
start = s["time"].diff().gt(pd.Timedelta(minutes=2)).cumsum()
s["scene"] = s["source_file"] + "_" + s.groupby(start)["time"].transform("min").dt.strftime("%Y%m%d%H%M")
sc_rows = []
for scene, g in s.groupby("scene"):
    if len(g) < 50 or np.hypot(g["lat"].mean() - ACCRA[0], g["lon"].mean() - ACCRA[1]) > 0.55:
        continue
    t = g["time"].iloc[len(g) // 2]
    w = winds.at(t, *ACCRA)
    u10, v10 = float(w["u10"][0]), float(w["v10"][0])
    if not np.isfinite(u10):
        continue
    x, y = pt.to_wind_frame(g["lat"].to_numpy(), g["lon"].to_numpy(), *ACCRA, u10, v10)
    X = g["value"].to_numpy()
    down = (x > 5000) & (x < 40000) & (np.abs(y) < 25000)
    upbox = (x < -5000) & (x > -40000) & (np.abs(y) < 25000)
    row = dict(scene=scene, time=t, n_retained_scene=len(g), wind10m_ms=np.hypot(u10, v10),
               wind_from_deg=(np.degrees(np.arctan2(-u10, -v10)) + 360) % 360, n_down=int(down.sum()), n_up=int(upbox.sum()))
    if down.sum() >= 5 and upbox.sum() >= 5:
        dm, um = X[down].mean(), X[upbox].mean()
        se = np.sqrt(X[down].var(ddof=1) / down.sum() + X[upbox].var(ddof=1) / upbox.sum())
        wt = stats.ttest_ind(X[down], X[upbox], equal_var=False)
        row.update(downwind_mean=dm, upwind_mean=um, difference_ppm=dm - um, se_ppm=se, usable=True,
                   sd_down=X[down].std(ddof=1), sd_up=X[upbox].std(ddof=1), welch_t=wt.statistic,
                   p_two_sided=wt.pvalue, p_one_sided_downwind_higher=stats.ttest_ind(X[down], X[upbox], equal_var=False, alternative="greater").pvalue)
    else:
        row.update(downwind_mean=np.nan, upwind_mean=np.nan, difference_ppm=np.nan, se_ppm=np.nan, usable=False)
    sc_rows.append(row)
SC = pd.DataFrame(sc_rows)
ref = pd.read_csv(os.path.join(ROOT, "data", "processed", "covariates", "oco3_sam_accra.csv"))
p(f"INPUT data/processed/covariates/oco3_sam_accra.csv rows={len(ref)} (comparison only: contrast_ppm)")
p("\nWind-rotated scenes (6 selected; usable = >=5 soundings in both boxes):\n" + SC.round(3).to_string(index=False))
p("saved contrast_ppm for comparison: " + ", ".join(f"{v:.3f}" for v in ref["contrast_ppm"]))
SC.to_csv(os.path.join(RES, "WP4_wind_scenes.csv"), index=False)
# Extended Table S2: the six selected scenes with box statistics (this script) next to the saved flux/contrast columns
ext = SC.merge(ref.rename(columns={"time": "time_saved", "n_pass": "n_pass_saved", "n_upwind": "n_background_set_x_lt_-5km_saved",
                                   "n_downwind": "n_downwind_saved", "u10_ms": "u10_ms_saved", "wind_from_deg": "wind_from_deg_saved",
                                   "contrast_ppm": "contrast_ppm_saved", "p_contrast": "p_contrast_one_sided_saved"}), on="scene", how="left")
ext.insert(1, "date", pd.to_datetime(ext["time"]).dt.date)
ext = ext.rename(columns={"n_down": "n_downwind_box", "n_up": "n_upwind_box", "downwind_mean": "downwind_box_mean_ppm",
                          "upwind_mean": "upwind_box_mean_ppm", "difference_ppm": "downwind_minus_upwind_ppm", "se_ppm": "se_from_sounding_scatter_ppm"})
ext.to_csv(os.path.join(RES, "WP4_TableS2_extended.csv"), index=False)
U = SC[SC["usable"]]
dif = U["difference_ppm"].to_numpy(); n = len(dif)
if n >= 2:
    m, sdv = dif.mean(), dif.std(ddof=1); se = sdv / np.sqrt(n); tc = stats.t.ppf(0.975, n - 1)
    t1, p1 = stats.ttest_1samp(dif, 0)
    summ.append(dict(analysis="mean of usable wind-rotated scene differences (downwind - upwind box)", n_dates=n, mean_diff_ppm=m, sd=sdv, se=se,
                     ci95_lo=m - tc * se, ci95_hi=m + tc * se, t=t1, df=n - 1, p_t_two_sided=p1,
                     note="scene-level SEs in WP4_wind_scenes.csv; saved Table S2 used a one-sided test (p=0.20)"))
S = pd.DataFrame(summ)
S.to_csv(os.path.join(RES, "WP4_summary.csv"), index=False)
p("\n" + S.round(3).to_string(index=False))
with open(os.path.join(RES, "WP4_printout.txt"), "w", encoding="utf-8") as fh:
    fh.write("\n".join(log) + "\n")
