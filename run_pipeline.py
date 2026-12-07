"""
run_pipeline.py

Batch-processes every raw file in your five product folders, clips to
Ghana, applies each product's quality filter, and writes one Parquet file
per product-gas combo plus a coverage-density plot.

EDIT BASE_DIR AND THE FIVE FOLDER NAMES BELOW to match your workstation,
then run:  python run_pipeline.py
"""

import os
from ghg_pipeline import (
    load_ghana_boundary, process_folder, summarize_coverage,
    plot_coverage, write_output,
)
from figstyle import FIG_DIR

HERE = os.path.dirname(os.path.abspath(__file__))
DEFAULT_DATA_DIR = os.path.join(HERE, "data")

# ---------------------------------------------------------------------------
# BASE_DIR defaults to the repo's data/ folder when present; otherwise it
# falls back to the folder containing this script. Set GHG_BASE_DIR if your

# raw product folders live somewhere else.
# ---------------------------------------------------------------------------
BASE_DIR = os.environ.get(
    "GHG_BASE_DIR",
    DEFAULT_DATA_DIR if os.path.isdir(DEFAULT_DATA_DIR) else HERE,
)

OUT_DIR = os.path.join(BASE_DIR, "processed")
os.makedirs(OUT_DIR, exist_ok=True)
IMG_DIR = FIG_DIR  # CLAUDE.md: figures live in ./figures/

JOBS = [
    # (product, gas, folder_name)
    ("TROPOMI", "CH4", "S5P_CH4_HiR"),
    ("OCO-2",   "CO2", "OCO2_CO2"),
    ("OCO-3",   "CO2", "OCO3_CO2"),
    ("GOSAT",   "CO2", "GOSAT_CO2"),
    ("GOSAT",   "CH4", "GOSAT_CH4"),
    # GOSAT-2's SWFP files carry both gases in one file, so both jobs below
    # read from the same folder and just extract a different variable.
    ("GOSAT-2", "CO2", "GOSAT2_SWFP"),
    ("GOSAT-2", "CH4", "GOSAT2_SWFP"),
]

if __name__ == "__main__":
    boundary = load_ghana_boundary()
    print("Ghana boundary loaded. Extent:", boundary.bounds)

    for product, gas, folder_name in JOBS:
        folder = os.path.join(BASE_DIR, folder_name)
        if not os.path.isdir(folder):
            print(f"[SKIP] {folder} does not exist -- check folder name/BASE_DIR")
            continue

        df = process_folder(folder, product, gas, boundary)
        summarize_coverage(df, product, gas)

        out_name = f"{product}_{gas}_ghana"
        write_output(df, os.path.join(OUT_DIR, out_name + ".parquet"))
        plot_coverage(df, product, gas, os.path.join(OUT_DIR, out_name + "_coverage.png"))
        plot_coverage(df, product, gas, os.path.join(IMG_DIR, out_name + "_coverage.png"))

    print("\nDone. Combined tables and coverage plots are in:", OUT_DIR)
    print("\nDone. Combined tables are in:", OUT_DIR)
    print("Coverage plots are in:", IMG_DIR)
