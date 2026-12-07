"""Task C: rerun scripts/experiment8_co2_hotspots.py (which draws manuscript Figure 11 =
repo fig13_co2_hotspots, panels (a) and (b)) in memory with panel (b)'s y-axis label updated to:
    "Flux (Mt CO$_2$ yr$^{-1}$), annualized single overpass;\nbars = wind sensitivity"
Does NOT modify scripts/ or data/.
Outputs: revision/results/figures/Fig11b.png (300 dpi) and .svg.
"""
import os
import sys
import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SCRIPTS = os.path.join(ROOT, "scripts")
COV_DIR = os.path.join(ROOT, "data", "processed", "covariates")
OUT = os.path.join(ROOT, "revision", "results", "figures")
os.makedirs(OUT, exist_ok=True)

sys.path.insert(0, ROOT)
sys.path.insert(0, SCRIPTS)

src_path = os.path.join(SCRIPTS, "experiment8_co2_hotspots.py")
src = open(src_path, encoding="utf-8").read()

OLD_YLAB = '"CSF emission estimate (Mt CO$_2$/yr)\\n±SD across 10 m / 100 m / 1000–750 hPa winds"'
NEW_YLAB = '"Flux (Mt CO$_2$ yr$^{-1}$), annualized single overpass;\\nbars = wind sensitivity"'

assert src.count(OLD_YLAB) == 1, f"Expected 1 occurrence of OLD_YLAB, found {src.count(OLD_YLAB)}"
assert src.count("save_figure(fig, name)") == 1, "Expected 1 occurrence of save_figure(fig, name)"

src = src.replace(OLD_YLAB, NEW_YLAB)
src = src.replace("save_figure(fig, name)", "save_figure(fig, name, out_dir=OUT)")

ns = {"__name__": "exp8_patched", "__file__": src_path, "OUT": OUT}
exec(compile(src, src_path, "exec"), ns)

ns["style"]()
a = ns["daily_anomalies"]()
grid = ns["anomaly_grid"](a)
winds = ns["Winds"]()
sams, _ = ns["sam_scenes"](winds)

# Cross-check against saved CSVs (read-only)
saved_grid = pd.read_csv(os.path.join(COV_DIR, "oco_xco2_anomaly_grid.csv"))
saved_sams = pd.read_csv(os.path.join(COV_DIR, "oco3_sam_accra.csv"))
print(f"Grid rows: recomputed={len(grid)}, saved={len(saved_grid)}, max |mean diff|={np.abs(grid['mean'].to_numpy() - saved_grid['mean'].to_numpy()).max():.2e}")
q_diff = np.nanmax(np.abs(sams["Q_Mt_yr"].to_numpy() - saved_sams["Q_Mt_yr"].to_numpy()))
qsd_diff = np.nanmax(np.abs(sams["Q_sd_Mt_yr"].to_numpy() - saved_sams["Q_sd_Mt_yr"].to_numpy()))
print(f"SAM rows: recomputed={len(sams)}, saved={len(saved_sams)}, max |Q diff|={q_diff:.2e}, max |Q_sd diff|={qsd_diff:.2e}")

ns["plot"](grid, sams, "Fig11b")
