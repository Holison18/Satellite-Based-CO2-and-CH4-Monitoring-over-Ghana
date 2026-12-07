"""Task B: for the three boxes in WP5_diag_coverage.csv (Kumasi control, Kpone, Kpong),
count TROPOMI pixels with qa > 0.5 and pixels with any qa value, per calendar year
and per processor version (joining scene files' granule names to WP1_manifest.csv).
Read-only on data/. Saves revision/results/B_water_coverage_by_version.csv.
"""
import os
import glob
import pandas as pd
import pyarrow.parquet as pq

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
RES = os.path.join(ROOT, "revision", "results")

BOXES = {
    "Kumasi control (6.68N -1.64E)": (6.55, 6.80, -1.75, -1.50),
    "cluster id 11 (Kpone, 5.80N 0.40E)": (5.60, 6.00, 0.25, 0.55),
    "cluster id 51 (Kpong, 6.70N -0.19E)": (6.55, 6.85, -0.35, -0.02),
}

manifest = pd.read_csv(os.path.join(RES, "WP1_manifest.csv"))
print(f"INPUT WP1_manifest.csv: {len(manifest):,} rows; unique file names: {manifest['file'].nunique():,}")
# Prefer top-level S5P_CH4_HiR if any filename ever appeared in both locations
manifest_sorted = manifest.sort_values("location")
assert manifest["file"].nunique() == len(manifest), "Duplicate filenames in WP1_manifest.csv"
file_to_ver = manifest.set_index("file")["processor_version"].to_dict()
file_to_stream = manifest.set_index("file")["stream"].to_dict()
file_to_loc = manifest.set_index("file")["location"].to_dict()

scene_files = sorted(glob.glob(os.path.join(ROOT, "data", "processed", "tropomi_scenes", "orbit_*.parquet")))
print(f"Scanning {len(scene_files):,} orbit scene files...")

parts = []
sample_granules = []
unmatched_granules = set()
n_nonempty = 0

for f in scene_files:
    if "lat" not in pq.ParquetFile(f).schema_arrow.names:
        continue
    df = pd.read_parquet(f, columns=["lat", "lon", "qa", "time", "granule", "orbit"])
    if not len(df):
        continue
    n_nonempty += 1
    if len(sample_granules) < 3:
        sample_granules.append(str(df["granule"].iloc[0]))

    for box_name, (la0, la1, lo0, lo1) in BOXES.items():
        b = df[(df["lat"] >= la0) & (df["lat"] <= la1) & (df["lon"] >= lo0) & (df["lon"] <= lo1)]
        if not len(b):
            continue
        g = b["granule"].astype(str).map(os.path.basename)
        ver = g.map(file_to_ver)
        if ver.isna().any():
            unmatched_granules.update(g[ver.isna()].unique().tolist())
        sub = pd.DataFrame({
            "box": box_name,
            "year": pd.to_datetime(b["time"]).dt.year.to_numpy(),
            "processor_version": ver.fillna("UNMATCHED").to_numpy(),
            "stream": g.map(file_to_stream).fillna("UNMATCHED").to_numpy(),
            "location": g.map(file_to_loc).fillna("UNMATCHED").to_numpy(),
            "orbit": b["orbit"].to_numpy(),
            "qa_notna": b["qa"].notna().to_numpy(),
            "qa_gt_0_5": (b["qa"] > 0.5).to_numpy(),
        })
        parts.append(sub)

print(f"Non-empty orbit files scanned: {n_nonempty:,}")
print(f"Sample granule values: {sample_granules}")
print(f"Unmatched granules: {len(unmatched_granules)}")
if unmatched_granules:
    print("  Examples:", sorted(unmatched_granules)[:10])

all_pix = pd.concat(parts, ignore_index=True)
print(f"Total matched pixels across 3 boxes: {len(all_pix):,}; NaN qa count: {(~all_pix['qa_notna']).sum()}")
print("Manifest locations matched:", all_pix["location"].value_counts().to_dict())

out = (
    all_pix.groupby(["box", "year", "processor_version"], as_index=False)
    .agg(
        scenes_with_pixels=("orbit", "nunique"),
        pixels_any_qa=("qa_gt_0_5", "size"),
        pixels_qa_gt_0_5=("qa_gt_0_5", "sum"),
        streams=("stream", lambda s: ",".join(sorted(s.unique()))),
    )
)
out["pixels_qa_gt_0_5"] = out["pixels_qa_gt_0_5"].astype(int)
out["frac_qa_gt_0_5"] = (out["pixels_qa_gt_0_5"] / out["pixels_any_qa"]).round(4)

# Sort boxes in a clear consistent order, then year, processor_version
box_order = list(BOXES.keys())
out["_box_ord"] = out["box"].map({k: i for i, k in enumerate(box_order)})
out = out.sort_values(["_box_ord", "year", "processor_version"]).drop(columns="_box_ord").reset_index(drop=True)

# Cross-check totals against WP5_diag_coverage.csv
wp5 = pd.read_csv(os.path.join(RES, "WP5_diag_coverage.csv")).groupby("box")[["pixels", "qa_gt_0_5"]].sum()
chk = out.groupby("box")[["pixels_any_qa", "pixels_qa_gt_0_5"]].sum()
print("\nCross-check against WP5_diag_coverage.csv totals:")
for b in box_order:
    w_p, w_q = int(wp5.loc[b, "pixels"]), int(wp5.loc[b, "qa_gt_0_5"])
    c_p, c_q = int(chk.loc[b, "pixels_any_qa"]), int(chk.loc[b, "pixels_qa_gt_0_5"])
    print(f"  {b}: WP5=({w_p}, {w_q})  TaskB=({c_p}, {c_q})  match={w_p == c_p and w_q == c_q}")
    assert w_p == c_p and w_q == c_q, f"Mismatch for {b}!"

out_path = os.path.join(RES, "B_water_coverage_by_version.csv")
out.to_csv(out_path, index=False)
pd.set_option("display.max_rows", 200)
pd.set_option("display.width", 200)
print("\n=== B_water_coverage_by_version.csv ===")
print(out.to_string(index=False))
print(f"\nSaved: {out_path}")
