"""WP0-A: read-only inventory of processed tables under data/.
Writes revision/results/WP0_inventory.txt. Never writes inside data/."""
import os, glob, re
import numpy as np
import pandas as pd
import pyarrow.parquet as pq

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
DATA = os.path.join(ROOT, "data")
OUT = os.path.join(ROOT, "revision", "results", "WP0_inventory.txt")
os.makedirs(os.path.dirname(OUT), exist_ok=True)

lines = []
def p(s=""):
    print(s); lines.append(s)

DATE_RE = re.compile(r"time|date|month|year|day", re.I)

def date_cols(schema_names, dtypes):
    return [c for c in schema_names if DATE_RE.search(c) or "datetime" in str(dtypes[c])]

def describe_parquet(path):
    pf = pq.ParquetFile(path)
    names = pf.schema_arrow.names
    types = {n: str(pf.schema_arrow.field(n).type) for n in names}
    return pf.metadata.num_rows, names, types

def minmax(path, cols):
    out = {}
    if not cols: return out
    df = pd.read_parquet(path, columns=cols)
    for c in cols:
        s = df[c]
        out[c] = (s.min(), s.max(), int(s.isna().sum()))
    return out

rel = lambda f: os.path.relpath(f, ROOT)

p("WP0-A inventory of processed tables under data/ (read-only)")
p("Excluded as RAW inputs (not processed tables): data/S5P_CH4_HiR/*.nc (+_superseded), data/OCO2_CO2, OCO3_CO2 *.nc4, "
  "data/GOSAT_CH4, GOSAT_CO2 *.tar, data/GOSAT2_SWFP *.h5, data/MODIS_NDVI *.hdf, data/era5 *.grib, data/gadm41_GHA_shp")
p("=" * 100)

# 1. top-level processed parquet (soundings)
for f in sorted(glob.glob(os.path.join(DATA, "processed", "*.parquet"))):
    n, names, types = describe_parquet(f)
    p(f"\nFILE {rel(f)}\n  rows: {n:,}\n  columns/dtypes:")
    for c in names: p(f"    {c:<18} {types[c]}")
    for c, (a, b, nn) in minmax(f, date_cols(names, types)).items():
        p(f"  [date col] {c}: min={a}  max={b}  nulls={nn}")

# 2. covariates parquet + csv + npz
for f in sorted(glob.glob(os.path.join(DATA, "processed", "covariates", "*"))):
    if f.endswith(".parquet"):
        n, names, types = describe_parquet(f)
        p(f"\nFILE {rel(f)}\n  rows: {n:,}\n  columns/dtypes:")
        for c in names: p(f"    {c:<18} {types[c]}")
        for c, (a, b, nn) in minmax(f, date_cols(names, types)).items():
            p(f"  [date col] {c}: min={a}  max={b}  nulls={nn}")
    elif f.endswith(".csv"):
        df = pd.read_csv(f)
        p(f"\nFILE {rel(f)}\n  rows: {len(df):,}\n  columns/dtypes:")
        for c in df.columns: p(f"    {c:<28} {df[c].dtype}")
        dc = [c for c in df.columns if DATE_RE.search(c)]
        for c in dc:
            p(f"  [date-like col] {c}: min={df[c].min()}  max={df[c].max()}")
        if not dc: p("  (no date/time column)")
    elif f.endswith(".npz"):
        z = np.load(f)
        p(f"\nFILE {rel(f)}  (gridded arrays, not a table)")
        for k in z.files: p(f"    {k:<12} shape={z[k].shape} dtype={z[k].dtype}")

# 3. tropomi per-orbit scene parquet (3490 files): aggregate
files = sorted(glob.glob(os.path.join(DATA, "processed", "tropomi_scenes", "*.parquet")))
p(f"\nFILE GROUP data/processed/tropomi_scenes/orbit_*.parquet  ({len(files)} files, one per orbit)")
schemas, total, tmin, tmax, nonempty = {}, 0, None, None, 0
first = None
for f in files:
    n, names, types = describe_parquet(f)
    key = tuple((c, types[c]) for c in names)
    schemas[key] = schemas.get(key, 0) + 1
    if first is None and n > 0: first = (names, types)
    total += n
    if n:
        nonempty += 1
        t = pd.read_parquet(f, columns=["time"])["time"]
        a, b = t.min(), t.max()
        tmin = a if tmin is None or a < tmin else tmin
        tmax = b if tmax is None or b > tmax else tmax
p(f"  total rows: {total:,}   non-empty files: {nonempty}   distinct schemas: {len(schemas)}")
for key, cnt in schemas.items():
    p(f"  schema shared by {cnt} files:")
    for c, t in key: p(f"    {c:<18} {t}")
p(f"  [date col] time: min={tmin}  max={tmax}")
p(f"\nWrote {rel(OUT)}")
with open(OUT, "w", encoding="utf-8") as fh:
    fh.write("\n".join(lines) + "\n")
