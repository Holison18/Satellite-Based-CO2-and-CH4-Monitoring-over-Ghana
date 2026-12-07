"""WP5 diagnostic: why do the near-water clusters have 0-1 early-half scenes? Counts pixels per stage in two boxes, by half. Read-only."""
import os, glob
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
BOXES = {"cluster id 11 (Kpone, 5.80N 0.40E)": (5.6, 6.0, 0.25, 0.55), "cluster id 51 (Kpong, 6.70N -0.19E)": (6.55, 6.85, -0.35, -0.02),
         "Kumasi control (6.68N -1.64E)": (6.55, 6.80, -1.75, -1.5)}
rows = []
for f in sorted(glob.glob(os.path.join(ROOT, "data", "processed", "tropomi_scenes", "orbit_*.parquet"))):
    if "lat" not in pq.ParquetFile(f).schema_arrow.names:   # 593 empty orbit files carry only the orbit column
        continue
    df = pd.read_parquet(f, columns=["lat", "lon", "xch4", "qa", "albedo_swir", "aot_swir", "surface_altitude", "time"])
    if not len(df): continue
    half = "early" if df["time"].min().normalize() <= pd.Timestamp("2022-12-31") else "late"
    for name, (la0, la1, lo0, lo1) in BOXES.items():
        b = df[(df.lat >= la0) & (df.lat <= la1) & (df.lon >= lo0) & (df.lon <= lo1)]
        if not len(b): continue
        rows.append(dict(box=name, half=half, scenes_with_pixels=1, pixels=len(b), qa_gt_0_5=int((b.qa > 0.5).sum()),
                         qa_and_finite_xch4=int(((b.qa > 0.5) & np.isfinite(b.xch4)).sum()),
                         with_albedo=int(((b.qa > 0.5) & np.isfinite(b.albedo_swir)).sum()),
                         with_aot=int(((b.qa > 0.5) & np.isfinite(b.aot_swir)).sum()),
                         with_all_covariates=int(((b.qa > 0.5) & np.isfinite(b.albedo_swir) & np.isfinite(b.aot_swir) & np.isfinite(b.surface_altitude)).sum())))
R = pd.DataFrame(rows).groupby(["box", "half"]).sum()
pd.set_option("display.width", 220)
print(R.to_string())
R.to_csv(os.path.join(ROOT, "revision", "results", "WP5_diag_coverage.csv"))
