"""WP2 steps 1-7: detrended seasonal climatology and amplitudes (read-only on data/). Step 8 (figure) is NOT done here.

Series: national for TROPOMI XCH4, OCO-2 XCO2, OCO-3 XCO2, pooled OCO XCO2, GOSAT XCO2/XCH4, GOSAT-2 XCO2/XCH4;
        TROPOMI XCH4 also for the South / Middle / North zones (zone definition from scripts/experiment6_zonal_modis.py).
Soundings: quality_pass == True, Jan 2019-Aug 2026; TROPOMI after the WP1a duplicate rule (54 NRTI files dropped).
Overpass-day mean = mean of the soundings of one UTC calendar day (within the zone for zones);
monthly value = mean of overpass-day means.
"""
import os, sys
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import shapefile, shapely
from shapely.geometry import shape

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
PROC = os.path.join(ROOT, "data", "processed")
RES = os.path.join(ROOT, "revision", "results")
log = []
def p(s=""):
    print(s); log.append(str(s))

WIN_START, WIN_END = pd.Timestamp("2019-01-01"), pd.Timestamp("2026-09-01")
N_BOOT = 2000
ZONES = {"South": ["Western", "Western North", "Central", "Greater Accra", "Eastern", "Volta", "Ashanti", "Ahafo"],
         "Middle": ["Bono", "Bono East", "Oti"],
         "North": ["Northern", "Savannah", "North East", "Upper East", "Upper West"]}
REGION_TO_ZONE = {r: z for z, rs in ZONES.items() for r in rs}

# ------------------------------------------------------------------ inputs (rule 3)
def show(path, use):
    pf = pq.ParquetFile(path)
    p(f"INPUT {os.path.relpath(path, ROOT)} rows={pf.metadata.num_rows:,}")
    p("    " + ", ".join(f"{f.name}:{f.type}" + ("" if f.name in use else "(unused)") for f in pf.schema_arrow))

FILES = {("TROPOMI", "CH4"): "TROPOMI_CH4", ("OCO-2", "CO2"): "OCO-2_CO2", ("OCO-3", "CO2"): "OCO-3_CO2",
         ("GOSAT", "CO2"): "GOSAT_CO2", ("GOSAT", "CH4"): "GOSAT_CH4", ("GOSAT-2", "CO2"): "GOSAT-2_CO2", ("GOSAT-2", "CH4"): "GOSAT-2_CH4"}
raw = {}
for key, stem in FILES.items():
    f = os.path.join(PROC, f"{stem}_ghana.parquet")
    use = {"time", "value", "quality_pass"} | ({"lat", "lon", "source_file"} if key[0] == "TROPOMI" else set())
    show(f, use)
    d = pd.read_parquet(f, columns=sorted(use))
    d["time"] = pd.to_datetime(d["time"])
    raw[key] = d
man = pd.read_csv(os.path.join(RES, "WP1_manifest.csv"))
p(f"INPUT revision/results/WP1_manifest.csv rows={len(man):,} cols={list(man.columns)} (used: file, location, kept_by_rule)")
SHP = os.path.join(ROOT, "data", "gadm41_GHA_shp", "gadm41_GHA_1.shp")
sf = shapefile.Reader(SHP)
p(f"INPUT data/gadm41_GHA_shp/gadm41_GHA_1.shp records={len(sf)} fields={[f[0] for f in sf.fields[1:]][:8]}...")
regions = [(sr.record.as_dict()["NAME_1"], shape(sr.shape.__geo_interface__)) for sr in sf.shapeRecords()]
unk = set(n for n, _ in regions) - set(REGION_TO_ZONE)
p(f"regions not mapped to a zone: {unk or 'none'}")

def passed(key):
    d = raw[key]
    d = d[d["quality_pass"] & (d["time"] >= WIN_START) & (d["time"] < WIN_END)].copy()
    if key[0] == "TROPOMI":
        kept = set(man.loc[(man["location"] == "S5P_CH4_HiR") & (man["kept_by_rule"].astype(str) == "True"), "file"])
        d = d[d["source_file"].isin(kept)].copy()
        lon, lat = d["lon"].to_numpy("float64"), d["lat"].to_numpy("float64")
        reg = np.full(len(d), None, dtype=object)
        for name, g in regions:
            m = shapely.contains_xy(g, lon, lat) & (reg == None)  # noqa: E711
            reg[m] = name
        d["zone"] = pd.Series(reg, index=d.index).map(REGION_TO_ZONE)
    d["day"] = d["time"].dt.normalize()
    return d

data = {k: passed(k) for k in FILES}
for k, d in data.items(): p(f"  {k[0]} {k[1]}: {len(d):,} QC-passed soundings in window")
p(f"  TROPOMI soundings without a zone (outside all admin-1 polygons): {int(data[('TROPOMI','CH4')]['zone'].isna().sum())}")

# series definitions: name -> (product, gas, zone, dataframe)
series = {}
series[("TROPOMI", "CH4", "National")] = data[("TROPOMI", "CH4")]
for z in ("South", "Middle", "North"):
    series[("TROPOMI", "CH4", z)] = data[("TROPOMI", "CH4")][data[("TROPOMI", "CH4")]["zone"] == z]
series[("OCO-2", "CO2", "National")] = data[("OCO-2", "CO2")]
series[("OCO-3", "CO2", "National")] = data[("OCO-3", "CO2")]
series[("OCO pooled", "CO2", "National")] = pd.concat([data[("OCO-2", "CO2")], data[("OCO-3", "CO2")]], ignore_index=True)
for k in (("GOSAT", "CO2"), ("GOSAT", "CH4"), ("GOSAT-2", "CO2"), ("GOSAT-2", "CH4")):
    series[(k[0], k[1], "National")] = data[k]

def monthly_table(d):
    day = d.groupby("day")["value"].agg(day_mean="mean", n=("size"))
    day = day.reset_index()
    day["year"], day["month"] = day["day"].dt.year, day["day"].dt.month
    m = day.groupby(["year", "month"]).agg(value=("day_mean", "mean"), n_overpass_days=("day", "size"), n_soundings=("n", "sum")).reset_index()
    m["t"] = m["year"] + (m["month"] - 0.5) / 12.0
    return m[["year", "month", "t", "value", "n_overpass_days", "n_soundings"]]

# ------------------------------------------------------------------ core maths
def design(t):
    w = 2 * np.pi * t
    return np.column_stack([np.ones_like(t), t - 2019.0, np.sin(w), np.cos(w), np.sin(2 * w), np.cos(2 * w)])

def clim_by_month(month, v):
    cnt = np.bincount(month, minlength=13)[1:]
    s = np.bincount(month, weights=v, minlength=13)[1:]
    out = np.full(12, np.nan)
    out[cnt > 0] = s[cnt > 0] / cnt[cnt > 0]
    return out

def analyse(t, month, gid, v, need_fit=True):
    """steps 2-4 (new) and the old same-year-deviation climatology. gid identifies (resampled) years."""
    res = {}
    X = design(t)
    beta = np.linalg.lstsq(X, v, rcond=None)[0]
    b = beta[1]
    res["b"] = b
    res["A2"] = 2 * np.sqrt(beta[2] ** 2 + beta[3] ** 2)
    cl_new = clim_by_month(month, v - b * (t - 2019.0))
    res["clim_new"] = cl_new
    ymean = pd.Series(v).groupby(gid).transform("mean").to_numpy()
    cl_old = clim_by_month(month, v - ymean)
    res["clim_old"] = cl_old
    for tag, cl in (("new", cl_new), ("old", cl_old)):
        if np.isnan(cl).any():
            res[f"A1_{tag}"], res[f"mmax_{tag}"], res[f"mmin_{tag}"] = np.nan, np.nan, np.nan
        else:
            res[f"A1_{tag}"] = cl.max() - cl.min()
            res[f"mmax_{tag}"], res[f"mmin_{tag}"] = int(np.argmax(cl) + 1), int(np.argmin(cl) + 1)
    return res

def bootstrap(M, seed=0):
    years = np.sort(M["year"].unique())
    by_year = {y: M[M["year"] == y] for y in years}
    rng = np.random.default_rng(seed)
    out = {k: [] for k in ("A1_new", "A2", "A1_old", "b")}
    nvalid = 0
    for _ in range(N_BOOT):
        draw = rng.choice(years, size=len(years), replace=True)
        parts = [by_year[y].assign(gid=i) for i, y in enumerate(draw)]
        B = pd.concat(parts)
        if B["month"].nunique() < 12:
            continue
        nvalid += 1
        r = analyse(B["t"].to_numpy(), B["month"].to_numpy(), B["gid"].to_numpy(), B["value"].to_numpy())
        for k in out: out[k].append(r[k])
    pc = {k: (np.percentile(v, [2.5, 50, 97.5]) if len(v) else np.full(3, np.nan)) for k, v in out.items()}
    return pc, nvalid

def run(M, label):
    M = M.sort_values(["year", "month"]).reset_index(drop=True)
    gid = M["year"].to_numpy()
    r = analyse(M["t"].to_numpy(), M["month"].to_numpy(), gid, M["value"].to_numpy())
    pc, nvalid = bootstrap(M)
    return r, pc, nvalid

# ------------------------------------------------------------------ main loop
rows, clim_rows, month_tables, ypm_rows = [], [], [], []
common_rows = []
for (prod, gas, zone), d in series.items():
    M = monthly_table(d)
    M.insert(0, "zone", zone); M.insert(0, "gas", gas); M.insert(0, "product", prod)
    month_tables.append(M)
    n_months = len(M)
    nmon_cal = M["month"].nunique()
    r, pc, nvalid = run(M, f"{prod} {gas} {zone}")
    row = dict(product=prod, gas=gas, zone=zone, n_months=n_months, n_years=M["year"].nunique(), calendar_months_present=nmon_cal,
               first_month=f"{M['year'].iloc[0]}-{M['month'].iloc[0]:02d}", last_month=f"{M['year'].iloc[-1]}-{M['month'].iloc[-1]:02d}",
               trend_b_per_yr=r["b"], trend_b_boot_lo=pc["b"][0], trend_b_boot_med=pc["b"][1], trend_b_boot_hi=pc["b"][2],
               A1_new=r["A1_new"], A1_new_boot_lo=pc["A1_new"][0], A1_new_boot_med=pc["A1_new"][1], A1_new_boot_hi=pc["A1_new"][2],
               A2_new=r["A2"], A2_boot_lo=pc["A2"][0], A2_boot_med=pc["A2"][1], A2_boot_hi=pc["A2"][2],
               month_max_new=r["mmax_new"], month_min_new=r["mmin_new"],
               A1_old=r["A1_old"], A1_old_boot_lo=pc["A1_old"][0], A1_old_boot_med=pc["A1_old"][1], A1_old_boot_hi=pc["A1_old"][2],
               month_max_old=r["mmax_old"], month_min_old=r["mmin_old"], n_boot_valid=nvalid, n_boot=N_BOOT)
    rows.append(row)
    for m_, cn, co in zip(range(1, 13), r["clim_new"], r["clim_old"]):
        clim_rows.append(dict(product=prod, gas=gas, zone=zone, month=m_, clim_detrended=cn, clim_old_same_year_dev=co))
    g = M.groupby("month").agg(n_years=("year", "nunique"), n_overpass_days=("n_overpass_days", "sum")).reindex(range(1, 13), fill_value=0)
    for m_, rr in g.iterrows():
        ypm_rows.append(dict(product=prod, gas=gas, zone=zone, month=m_, n_years=int(rr["n_years"]),
                             n_overpass_days=int(rr["n_overpass_days"]), single_year_only=bool(rr["n_years"] == 1),
                             no_year=bool(rr["n_years"] == 0)))
    p(f"{prod:10s} {gas} {zone:8s} months={n_months:3d} years={M['year'].nunique()} cal.months={nmon_cal:2d} b={r['b']:+.2f} "
      f"A1new={r['A1_new']:.2f} A2={r['A2']:.2f} A1old={r['A1_old']:.2f} boot-valid={nvalid}")
    # step 7: TROPOMI common (complete) years
    if prod == "TROPOMI":
        full = M.groupby("year")["month"].nunique()
        ok = full[full == 12].index.tolist()
        Mc = M[M["year"].isin(ok)]
        rc, pcc, nvc = run(Mc, "common")
        common_rows.append(dict(product=prod, gas=gas, zone=zone, years_used=" ".join(map(str, ok)), n_years=len(ok), n_months=len(Mc),
                                trend_b_per_yr=rc["b"], trend_b_boot_lo=pcc["b"][0], trend_b_boot_hi=pcc["b"][2],
                                A1_new=rc["A1_new"], A1_new_boot_lo=pcc["A1_new"][0], A1_new_boot_med=pcc["A1_new"][1], A1_new_boot_hi=pcc["A1_new"][2],
                                A2_new=rc["A2"], A2_boot_lo=pcc["A2"][0], A2_boot_med=pcc["A2"][1], A2_boot_hi=pcc["A2"][2],
                                month_max_new=rc["mmax_new"], month_min_new=rc["mmin_new"],
                                A1_old=rc["A1_old"], A1_old_boot_lo=pcc["A1_old"][0], A1_old_boot_med=pcc["A1_old"][1], A1_old_boot_hi=pcc["A1_old"][2],
                                n_boot_valid=nvc))
        p(f"    common years {ok}: b={rc['b']:+.2f} A1new={rc['A1_new']:.2f} [{pcc['A1_new'][0]:.2f},{pcc['A1_new'][2]:.2f}] A2={rc['A2']:.2f} A1old={rc['A1_old']:.2f}")

amp = pd.DataFrame(rows)

# exact replication of the existing Figure 9 bottom row (old method on region-month cells) for TROPOMI zones
cells_path = os.path.join(PROC, "covariates", "sounding_cells_region_month.parquet")
show(cells_path, {"region", "year", "month", "n_pass", "value_mean", "product", "gas"})
cells = pd.read_parquet(cells_path)
cells = cells[(cells["product"] == "TROPOMI")].copy()
cells["zone"] = cells["region"].map(REGION_TO_ZONE)
cells["vx"] = cells["value_mean"].fillna(0) * cells["n_pass"]
z = cells.groupby(["zone", "year", "month"], as_index=False)[["n_pass", "vx"]].sum()
z["value_mean"] = z["vx"] / z["n_pass"].where(z["n_pass"] > 0)
z = z[z["n_pass"] >= 5]
fig9 = {}
for zn, d in z.groupby("zone"):
    d = d.copy(); d["dev"] = d["value_mean"] - d.groupby("year")["value_mean"].transform("mean")
    c = d.groupby("month")["dev"].mean().reindex(range(1, 13))
    fig9[zn] = c.max() - c.min()
amp["A1_old_fig9_exact_replication"] = [fig9.get(zn) if prod == "TROPOMI" and zn != "National" else np.nan
                                        for prod, zn in zip(amp["product"], amp["zone"])]
p("Fig. 9 bottom-row amplitudes (max-min of bars, exact old data/method): " + ", ".join(f"{k} {v:.1f}" for k, v in fig9.items()))

pd.set_option("display.width", 250); pd.set_option("display.max_columns", 50)
amp.to_csv(os.path.join(RES, "WP2_amplitudes.csv"), index=False)
pd.DataFrame(ypm_rows).to_csv(os.path.join(RES, "WP2_years_per_month.csv"), index=False)
pd.DataFrame(common_rows).to_csv(os.path.join(RES, "WP2_TROPOMI_common_years.csv"), index=False)
pd.DataFrame(clim_rows).to_csv(os.path.join(RES, "WP2_climatologies.csv"), index=False)
pd.concat(month_tables).to_csv(os.path.join(RES, "WP2_monthly_tables.csv"), index=False)
p("\n" + amp[["product", "gas", "zone", "n_months", "trend_b_per_yr", "A1_new", "A1_new_boot_lo", "A1_new_boot_hi", "A2_new",
              "A2_boot_lo", "A2_boot_hi", "A1_old", "A1_old_boot_lo", "A1_old_boot_hi", "n_boot_valid"]].round(2).to_string(index=False))
with open(os.path.join(RES, "WP2_printout.txt"), "w", encoding="utf-8") as fh:
    fh.write("\n".join(log) + "\n")
