"""WP0-B/C/D: read-only checks. Writes to revision/results/ only.
B: Figure-3-script (seasonal retention) counts vs Table-1-style counts.
C: TROPOMI hotspot domain and pixel counts.
D: GOSAT-2 unique-sounding check.
"""
import os, glob, io, contextlib
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import shapefile
import shapely
from shapely.geometry import shape

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
PROC = os.path.join(ROOT, "data", "processed")
COV = os.path.join(PROC, "covariates")
RES = os.path.join(ROOT, "revision", "results")
os.makedirs(RES, exist_ok=True)

log = []
def p(s=""):
    print(s); log.append(str(s))

def show_input(path, cols=None):
    """Rule 3: print columns, dtypes and row count of every input used."""
    pf = pq.ParquetFile(path)
    n = pf.metadata.num_rows
    p(f"INPUT {os.path.relpath(path, ROOT)}  rows={n:,}")
    for f in pf.schema_arrow:
        use = "" if cols is None or f.name in cols else "   (not used)"
        p(f"    {f.name:<18}{str(f.type):<18}{use}")

WINDOW_END = pd.Timestamp("2026-09-01")  # exclusive: manuscript window ends Aug 2026
WINDOW_START = pd.Timestamp("2019-01-01")
HARM = {11, 12, 1, 2, 3}

PRODUCTS = [("TROPOMI", "CH4"), ("OCO-2", "CO2"), ("OCO-3", "CO2"),
            ("GOSAT-2", "CO2"), ("GOSAT-2", "CH4"), ("GOSAT", "CO2"), ("GOSAT", "CH4")]
def fpath(prod, gas): return os.path.join(PROC, f"{prod}_{gas}_ghana.parquet")

def kfmt(n):  # same as _k() in experiment2_seasonal_retention.py
    return f"{n / 1000:.0f}k" if n >= 10_000 else f"{n / 1000:.1f}k" if n >= 1_000 else f"{n}"

# ============================================================== B
p("=" * 100); p("INPUTS FOR B and D"); p("=" * 100)
frames = {}
for prod, gas in PRODUCTS:
    f = fpath(prod, gas)
    show_input(f, cols={"product", "gas", "time", "quality_pass", "quality_raw", "lat", "lon", "source_file"})
    frames[(prod, gas)] = pd.read_parquet(f, columns=["product", "gas", "time", "quality_pass", "quality_raw", "lat", "lon", "source_file"])

p("\n" + "=" * 100); p("B. Counts per product-gas"); p("=" * 100)
rows = []
for (prod, gas), df in frames.items():
    t = pd.to_datetime(df["time"])
    inwin = (t >= WINDOW_START) & (t < WINDOW_END)
    season = np.where(t.dt.month.isin(HARM), "Harmattan", "Wet")
    r = dict(product=prod, gas=gas,
             retrieved_all=len(df), retained_all=int(df["quality_pass"].sum()),
             retrieved_window=int(inwin.sum()), retained_window=int((inwin & df["quality_pass"]).sum()),
             rows_after_Aug2026=int((t >= WINDOW_END).sum()),
             retained_after_Aug2026=int(((t >= WINDOW_END) & df["quality_pass"]).sum()),
             first_time=str(t.min()), last_time=str(t.max()))
    for s in ("Harmattan", "Wet"):
        m = season == s
        r[f"retrieved_{s}"] = int(m.sum())
        r[f"retained_{s}"] = int((m & df["quality_pass"].to_numpy()).sum())
    r["fig_label_retained_H_to_W"] = f"{kfmt(r['retained_Harmattan'])} -> {kfmt(r['retained_Wet'])}"
    r["fig_label_retrieved_H_to_W"] = f"{kfmt(r['retrieved_Harmattan'])} -> {kfmt(r['retrieved_Wet'])}"
    rows.append(r)
B = pd.DataFrame(rows)
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 50)
p(B[["product", "gas", "retrieved_all", "retained_all", "retrieved_window", "retained_window",
     "rows_after_Aug2026", "retained_after_Aug2026"]].to_string(index=False))
p("\nSeasonal split (months Nov-Mar = Harmattan, Apr-Oct = Wet; all years pooled; Fig script's season_of):")
p(B[["product", "gas", "retrieved_Harmattan", "retrieved_Wet", "retained_Harmattan", "retained_Wet",
     "fig_label_retained_H_to_W", "fig_label_retrieved_H_to_W"]].to_string(index=False))
chk = B[(B["product"] == "TROPOMI")].iloc[0]
p(f"\nCheck: TROPOMI retained Harmattan + Wet = {chk['retained_Harmattan'] + chk['retained_Wet']:,} (Table 1 retained: {chk['retained_all']:,})")
B.to_csv(os.path.join(RES, "WP0_B_counts.csv"), index=False)

# ============================================================== D
p("\n" + "=" * 100); p("D. GOSAT-2 unique soundings"); p("=" * 100)
a, b = frames[("GOSAT-2", "CO2")].copy(), frames[("GOSAT-2", "CH4")].copy()
KEY = ["source_file", "time", "lat", "lon"]
for d in (a, b):
    d["_k"] = list(zip(d["source_file"], d["time"].astype("int64"), d["lat"].round(6), d["lon"].round(6)))
ka, kb = set(a["_k"]), set(b["_k"])
D = {
    "rows_CO2": len(a), "rows_CH4": len(b),
    "unique_keys_CO2": len(ka), "unique_keys_CH4": len(kb),
    "duplicate_keys_CO2": len(a) - len(ka), "duplicate_keys_CH4": len(b) - len(kb),
    "soundings_in_both_gases": len(ka & kb), "only_CO2": len(ka - kb), "only_CH4": len(kb - ka),
    "unique_soundings_counted_once": len(ka | kb),
}
pa = a.drop_duplicates("_k").set_index("_k"); pb = b.drop_duplicates("_k").set_index("_k")
common = sorted(ka & kb)
qa_, qb_ = pa.loc[common, "quality_pass"], pb.loc[common, "quality_pass"]
D.update({
    "retained_CO2": int(a["quality_pass"].sum()), "retained_CH4": int(b["quality_pass"].sum()),
    "retained_both_gases_pass": int((qa_ & qb_).sum()),
    "retained_either_gas_pass": int((qa_ | qb_).sum()),
    "pass_sets_identical": bool((qa_ == qb_).all()),
    "n_CO2_pass_CH4_fail": int((qa_ & ~qb_).sum()), "n_CH4_pass_CO2_fail": int((~qa_ & qb_).sum()),
    "unique_soundings_retained_counted_once(=either)": int((qa_ | qb_).sum()),
})
for k, v in D.items(): p(f"  {k:<52} {v}")
p("\n  quality_raw cross-tab (CO2 rows = CO2 flag, columns = CH4 flag) on the common soundings:")
p(pd.crosstab(pa.loc[common, "quality_raw"].rename("CO2_flag"), pb.loc[common, "quality_raw"].rename("CH4_flag")).to_string())
p(f"\n  GOSAT-2 time range: {a['time'].min()} .. {a['time'].max()}  (inside Jan 2019-Aug 2026 window: "
  f"{bool((a['time'] >= WINDOW_START).all() and (a['time'] < WINDOW_END).all())})")
pd.DataFrame([D]).T.reset_index().rename(columns={"index": "metric", 0: "value"}).to_csv(
    os.path.join(RES, "WP0_D_gosat2.csv"), index=False)

# ============================================================== C
p("\n" + "=" * 100); p("C. TROPOMI hotspot domain"); p("=" * 100)
# constants copied from scripts/experiment7_ch4_hotspots.py and extract_tropomi_scenes.py
LON0, LON1, LAT0, LAT1 = -3.4, 1.4, 4.6, 11.3
SCENE_BOX = dict(lat_min=3.5, lat_max=12.5, lon_min=-4.5, lon_max=2.5)
sf = shapefile.Reader(os.path.join(ROOT, "data", "gadm41_GHA_shp", "gadm41_GHA_0.shp"))
gh = shape(sf.shape(0).__geo_interface__)
gminx, gminy, gmaxx, gmaxy = gh.bounds
p(f"Oversampling box (experiment7 LON0,LON1,LAT0,LAT1): lon {LON0}..{LON1}, lat {LAT0}..{LAT1}  (0.02 deg grid, 240 x 335 cells)")
p(f"Scene extraction box (extract_tropomi_scenes BOX): lat {SCENE_BOX['lat_min']}..{SCENE_BOX['lat_max']}, lon {SCENE_BOX['lon_min']}..{SCENE_BOX['lon_max']}")
p(f"Ghana GADM-0 bounding box: lon {gminx:.3f}..{gmaxx:.3f}, lat {gminy:.3f}..{gmaxy:.3f}")
p(f"Box extends beyond Ghana bbox by: W {gminx-LON0:.2f}, E {LON1-gmaxx:.2f}, S {gminy-LAT0:.2f}, N {LAT1-gmaxy:.2f} deg")

apath = os.path.join(COV, "tropomi_ch4_anomalies.parquet")
show_input(apath)
px = pd.read_parquet(apath)
npz = np.load(os.path.join(COV, "tropomi_ch4_oversampled.npz"))
p(f"INPUT {os.path.relpath(os.path.join(COV,'tropomi_ch4_oversampled.npz'), ROOT)}: water {npz['water'].shape} {npz['water'].dtype}, inside {npz['inside'].shape} {npz['inside'].dtype}")

N = len(px)
inpoly = shapely.contains_xy(gh, px["lon"].to_numpy().astype("float64"), px["lat"].to_numpy().astype("float64"))
inbox = ((px["lon"] >= LON0) & (px["lon"] < LON1) & (px["lat"] >= LAT0) & (px["lat"] < LAT1)).to_numpy()
ii = np.floor((px["lon"].to_numpy() - LON0) / 0.02).astype(int); jj = np.floor((px["lat"].to_numpy() - LAT0) / 0.02).astype(int)
ok = inbox & (ii >= 0) & (ii < 240) & (jj >= 0) & (jj < 335)
w = np.full(N, np.nan); w[ok] = npz["water"][jj[ok], ii[ok]]
water = w > 0.5
per = px.groupby("orbit").size()
pt = pd.to_datetime(px["time"])
C = {
    "pixels_total_entering_oversampling": N,
    "scenes_(orbits)": int(px["orbit"].nunique()),
    "pixels_per_scene_min": int(per.min()), "pixels_per_scene_p25": float(per.quantile(.25)),
    "pixels_per_scene_median": float(per.median()), "pixels_per_scene_mean": float(per.mean()),
    "pixels_per_scene_p75": float(per.quantile(.75)), "pixels_per_scene_max": int(per.max()),
    "pixel_lat_min": float(px["lat"].min()), "pixel_lat_max": float(px["lat"].max()),
    "pixel_lon_min": float(px["lon"].min()), "pixel_lon_max": float(px["lon"].max()),
    "pixels_centre_in_oversampling_box": int(inbox.sum()),
    "pixels_centre_outside_oversampling_box": int((~inbox).sum()),
    "pixels_centre_inside_Ghana_polygon": int(inpoly.sum()),
    "pixels_centre_outside_Ghana_polygon": int((~inpoly).sum()),
    "pixels_in_box_flagged_water_(MODIS_NDVI<0:sea_or_lake)": int(water.sum()),
    "pixels_in_box_outside_Ghana_and_water_(sea_proxy)": int((water & ~inpoly).sum()),
    "pixels_inside_Ghana_polygon_but_water_(Lake_Volta_etc)": int((water & inpoly).sum()),
    # In experiment7's modis_water_mask(), cells with no valid MODIS land NDVI (open sea) are NaN, not >0.5,
    # so open-sea pixels in the box show up as NaN water values, not as water>0.5.
    "pixels_in_box_water_mask_NaN_(open_sea_or_no_MODIS_land)": int((ok & np.isnan(w)).sum()),
    "pixels_in_box_water_NaN_and_outside_Ghana": int((ok & np.isnan(w) & ~inpoly).sum()),
    "pixels_in_box_outside_Ghana_land_(neighbouring_countries)": int((ok & ~inpoly & (w <= 0.5)).sum()),
    "pixels_south_of_box_lat<4.6_(open_sea)": int((px["lat"] < LAT0).sum()),
    "pixels_west_of_box_lon<-3.4": int((px["lon"] < LON0).sum()),
    "pixels_east_of_box_lon>=1.4": int((px["lon"] >= LON1).sum()),
    "pixels_north_of_box_lat>=11.3": int((px["lat"] >= LAT1).sum()),
    "pixels_after_Aug2026": int((pt >= WINDOW_END).sum()),
    "pixels_inside_Ghana_polygon_and_in_window": int((inpoly & (pt < WINDOW_END).to_numpy()).sum()),
    "duplicate_pixel_rows_(orbit,time,lat,lon)": int(px.duplicated(["orbit", "time", "lat", "lon"]).sum()),
}
p("")
for k, v in C.items(): p(f"  {k:<58} {v:,.2f}" if isinstance(v, float) else f"  {k:<58} {v:,}")

# reconcile with Table 1: scenes parquet (dedup streams) vs Ghana-clipped parquet
p("\nReconciliation inputs: per-orbit scene files (columns used: lat, lon, xch4, qa, time, orbit)")
sfiles = sorted(glob.glob(os.path.join(PROC, "tropomi_scenes", "orbit_*.parquet")))
first = next(f for f in sfiles if pq.ParquetFile(f).metadata.num_rows > 0)
show_input(first, cols={"lat", "lon", "xch4", "qa", "time", "orbit"})
parts = []
for f in sfiles:
    if pq.ParquetFile(f).metadata.num_rows:
        parts.append(pd.read_parquet(f, columns=["lat", "lon", "xch4", "qa", "time", "orbit"]))
sc = pd.concat(parts, ignore_index=True)
p(f"  scene files: {len(sfiles)}, rows total {len(sc):,} (padded box, ocean + neighbouring countries included)")
sin = shapely.contains_xy(gh, sc["lon"].to_numpy().astype("float64"), sc["lat"].to_numpy().astype("float64"))
sq = (sc["qa"] > 0.5).to_numpy()
st = pd.to_datetime(sc["time"])
R = {
    "scene_rows_all_padded_box": len(sc),
    "scene_rows_qa_gt_0.5_padded_box": int(sq.sum()),
    "scene_rows_inside_Ghana_polygon": int(sin.sum()),
    "scene_rows_inside_Ghana_and_qa_gt_0.5": int((sin & sq).sum()),
    "scene_rows_inside_Ghana_qa_gt_0.5_in_window": int((sin & sq & (st < WINDOW_END)).sum()),
    "Table1_TROPOMI_retrieved": int(B.loc[B['product'] == 'TROPOMI', 'retrieved_all'].iloc[0]),
    "Table1_TROPOMI_retained": int(B.loc[B['product'] == 'TROPOMI', 'retained_all'].iloc[0]),
    "hotspot_pixels_total": N,
    "hotspot_pixels_inside_Ghana_polygon": int(inpoly.sum()),
}
p("")
for k, v in R.items(): p(f"  {k:<58} {v:,}")
Cdf = pd.DataFrame(list({**C, **R}.items()), columns=["metric", "value"])
Cdf.to_csv(os.path.join(RES, "WP0_C_hotspot_domain.csv"), index=False)

with open(os.path.join(RES, "WP0_bcd_printout.txt"), "w", encoding="utf-8") as fh:
    fh.write("\n".join(log) + "\n")
