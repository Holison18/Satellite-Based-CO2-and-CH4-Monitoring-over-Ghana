"""WP3: local revisit gaps (0.25 deg cell x zone) and single-overpass-day region-months. Read-only on data/.

Soundings: quality_pass == True, Jan 2019-Aug 2026; TROPOMI after the WP1a duplicate rule.
Distinct dates = distinct UTC calendar dates. Cell = floor(lat/0.25), floor(lon/0.25) (same convention as experiment9).
Zones: South/Middle/North from admin-1 regions as in scripts/experiment6_zonal_modis.py (Text S1 is not in the repository).
Unit for gap statistics = (cell, zone): every sounding carries a cell and a zone, so a cell straddling two zones yields two units.
Monthly eligibility rule (Section 2.3.2 is not in the repository; rule taken from experiment4/5/6): a region x year x month cell is eligible
when it has >= 5 QC-passed soundings (MIN_SOUNDINGS_PER_CELL / MIN_PASS_FOR_VALUE).
Variant: additionally >= 10 distinct overpass days (TROPOMI) or >= 5 (OCO-2, OCO-3).
"""
import os
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import shapefile, shapely
from shapely.geometry import shape

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
PROC = os.path.join(ROOT, "data", "processed")
RES = os.path.join(ROOT, "revision", "results")
WIN_START, WIN_END = pd.Timestamp("2019-01-01"), pd.Timestamp("2026-09-01")
ZONES = {"South": ["Western", "Western North", "Central", "Greater Accra", "Eastern", "Volta", "Ashanti", "Ahafo"],
         "Middle": ["Bono", "Bono East", "Oti"],
         "North": ["Northern", "Savannah", "North East", "Upper East", "Upper West"]}
R2Z = {r: z for z, rs in ZONES.items() for r in rs}
PRODUCTS = [("TROPOMI", "CH4"), ("OCO-2", "CO2"), ("OCO-3", "CO2")]
MIN_PASS, MIN_DAYS = 5, {"TROPOMI": 10, "OCO-2": 5, "OCO-3": 5}
log = []
def p(s=""):
    print(s); log.append(str(s))

sf = shapefile.Reader(os.path.join(ROOT, "data", "gadm41_GHA_shp", "gadm41_GHA_1.shp"))
p(f"INPUT data/gadm41_GHA_shp/gadm41_GHA_1.shp records={len(sf)}; NAME_1 used for regions")
regions = [(sr.record.as_dict()["NAME_1"], shape(sr.shape.__geo_interface__)) for sr in sf.shapeRecords()]
man = pd.read_csv(os.path.join(RES, "WP1_manifest.csv"))
p(f"INPUT revision/results/WP1_manifest.csv rows={len(man):,} (used: file, location, kept_by_rule)")
kept = set(man.loc[(man["location"] == "S5P_CH4_HiR") & (man["kept_by_rule"].astype(str) == "True"), "file"])

def load(prod, gas):
    f = os.path.join(PROC, f"{prod}_{gas}_ghana.parquet")
    pf = pq.ParquetFile(f)
    use = ["lat", "lon", "time", "quality_pass"] + (["source_file"] if prod == "TROPOMI" else [])
    p(f"INPUT {os.path.relpath(f, ROOT)} rows={pf.metadata.num_rows:,}; columns " + ", ".join(f"{x.name}:{x.type}" + ("" if x.name in use else "(unused)") for x in pf.schema_arrow))
    d = pd.read_parquet(f, columns=use)
    d["time"] = pd.to_datetime(d["time"])
    d = d[d["quality_pass"] & (d["time"] >= WIN_START) & (d["time"] < WIN_END)].copy()
    if prod == "TROPOMI":
        d = d[d["source_file"].isin(kept)]
    lon, lat = d["lon"].to_numpy("float64"), d["lat"].to_numpy("float64")
    reg = np.full(len(d), None, dtype=object)
    for name, g in regions:
        m = shapely.contains_xy(g, lon, lat) & (reg == None)  # noqa: E711
        reg[m] = name
    d["region"] = reg
    d["zone"] = d["region"].map(R2Z)
    d["date"] = d["time"].dt.normalize()
    d["cy"], d["cx"] = np.floor(d["lat"] / 0.25).astype(int), np.floor(d["lon"] / 0.25).astype(int)
    p(f"  {prod}: {len(d):,} retained soundings in window; without region/zone (outside admin-1 polygons): {int(d['zone'].isna().sum())}")
    return d.dropna(subset=["zone"])

data = {k: load(*k) for k in PRODUCTS}

# ---------------------------------------------------------------- gaps
cell_rows = []
for (prod, gas), d in data.items():
    dd = d.drop_duplicates(["zone", "cy", "cx", "date"]).sort_values(["zone", "cy", "cx", "date"])
    for (z, cy, cx), g in dd.groupby(["zone", "cy", "cx"], sort=False):
        days = g["date"].to_numpy()
        gaps = np.diff(days).astype("timedelta64[D]").astype(int)
        cell_rows.append(dict(product=prod, zone=z, cell_lat=cy * 0.25, cell_lon=cx * 0.25, n_dates=len(days),
                              median_gap=np.median(gaps) if len(gaps) else np.nan,
                              p90_gap=np.percentile(gaps, 90) if len(gaps) else np.nan,
                              max_gap=gaps.max() if len(gaps) else np.nan))
C = pd.DataFrame(cell_rows)
C.to_csv(os.path.join(RES, "WP3_cell_gaps.csv"), index=False)
out = []
for prod, _ in PRODUCTS:
    for z in ("South", "Middle", "North", "All zones"):
        s = C[(C["product"] == prod) & ((C["zone"] == z) | (z == "All zones"))]
        g = s.dropna(subset=["median_gap"])
        out.append(dict(zone=z, product=prod, n_cells=len(s), n_cells_with_gap_stats=len(g),
                        median_of_median_gap=g["median_gap"].median(), median_of_p90_gap=g["p90_gap"].median(),
                        median_of_longest_gap=g["max_gap"].median(), median_n_dates=s["n_dates"].median(),
                        min_n_dates=s["n_dates"].min(), max_n_dates=s["n_dates"].max()))
G = pd.DataFrame(out)
G["zone"] = pd.Categorical(G["zone"], ["South", "Middle", "North", "All zones"])
G = G.sort_values(["zone", "product"]).reset_index(drop=True)
G.to_csv(os.path.join(RES, "WP3_local_gaps.csv"), index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30)
p("\nLocal gaps (cell x zone units; gap statistics need >= 2 dates):\n" + G.round(1).to_string(index=False))

# ---------------------------------------------------------------- single-day region-months
rows = []
cells_path = os.path.join(PROC, "covariates", "sounding_cells_region_month.parquet")
old = pd.read_parquet(cells_path)
p(f"INPUT {os.path.relpath(cells_path, ROOT)} rows={len(old):,} (only to cross-check eligible counts)")
for (prod, gas), d in data.items():
    g = (d.groupby(["region", d["time"].dt.year.rename("year"), d["time"].dt.month.rename("month")])
         .agg(n_pass=("date", "size"), n_days=("date", "nunique")).reset_index())
    el = g[g["n_pass"] >= MIN_PASS]
    chk = old[(old["product"] == prod) & (old["gas"] == gas) & (old["n_pass"] >= MIN_PASS)]
    md = MIN_DAYS[prod]
    rows.append(dict(product=prod, gas=gas, rule="n_pass>=5",
                     region_months_with_any_retained=len(g), eligible_region_months=len(el),
                     eligible_on_one_day=int((el["n_days"] == 1).sum()),
                     pct_eligible_on_one_day=100 * (el["n_days"] == 1).mean(),
                     eligible_on_2_days=int((el["n_days"] == 2).sum()), eligible_on_3_to_4_days=int(el["n_days"].between(3, 4).sum()),
                     median_days_per_eligible=float(el["n_days"].median()),
                     variant_min_days=md, variant_remaining=int((el["n_days"] >= md).sum()),
                     variant_removed=int((el["n_days"] < md).sum()),
                     pct_remaining=100 * (el["n_days"] >= md).mean(),
                     remaining_if_min_days_2=int((el["n_days"] >= 2).sum()), pct_remaining_if_min_days_2=100 * (el["n_days"] >= 2).mean(),
                     remaining_if_min_days_3=int((el["n_days"] >= 3).sum()), pct_remaining_if_min_days_3=100 * (el["n_days"] >= 3).mean(),
                     regions_remaining_if_min_days_3=int(el.loc[el["n_days"] >= 3, "region"].nunique()),
                     regions_remaining_if_min_days_2=int(el.loc[el["n_days"] >= 2, "region"].nunique()),
                     eligible_in_existing_cells_file_for_crosscheck=len(chk)))
S = pd.DataFrame(rows)
S.to_csv(os.path.join(RES, "WP3_single_day_months.csv"), index=False)
p("\nSingle-day region-months:\n" + S.round(1).T.to_string())
with open(os.path.join(RES, "WP3_printout.txt"), "w", encoding="utf-8") as fh:
    fh.write("\n".join(log) + "\n")
