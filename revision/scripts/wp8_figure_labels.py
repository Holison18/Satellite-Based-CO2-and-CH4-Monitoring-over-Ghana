"""WP8: relabel Figures 4 (fig3_seasonal_retention), 6 (fig9_zonal_seasonal_cycles) and S1 (fig8_zonal_availability_vs_cloud).
The original scripts (scripts/experiment2_seasonal_retention.py, scripts/experiment6_zonal_modis.py) are NOT modified: this wrapper reads their source,
replaces ONLY the displayed label strings below (each replacement is asserted to match exactly the expected number of times), executes the patched
source in memory and calls their own plotting functions with the same data, figure size and dpi. Output goes to revision/results/figures/.
Every pandas read_parquet is logged (rows, columns, dtypes) before use. data/ is read-only (the cached cells parquet already exists, so nothing is built).
"""
import os, sys, io
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SCRIPTS = os.path.join(ROOT, "scripts")
OUT = os.path.join(ROOT, "revision", "results", "figures")
os.makedirs(OUT, exist_ok=True)
sys.path.insert(0, ROOT); sys.path.insert(0, SCRIPTS)

log = []
def p(s=""):
    print(s, flush=True); log.append(str(s))

_seen = set()
_orig = pd.read_parquet
def logged_read_parquet(path, *a, **k):
    df = _orig(path, *a, **k)
    key = (str(path), tuple(k.get("columns") or ()))
    if key not in _seen:
        _seen.add(key)
        p(f"INPUT {os.path.relpath(str(path), ROOT)}: {len(df):,} rows; columns/dtypes (as loaded"
          f"{', subset requested' if k.get('columns') else ''}): " + ", ".join(f"{c}:{t}" for c, t in df.dtypes.astype(str).items()))
    return df
pd.read_parquet = logged_read_parquet

def patched_module(fname, repl, name):
    path = os.path.join(SCRIPTS, fname)
    src = open(path, encoding="utf-8").read()
    for old, new, n in repl:
        assert src.count(old) == n, f"{fname}: expected {n} x {old!r}, found {src.count(old)}"
        src = src.replace(old, new)
    ns = {"__name__": name, "__file__": path}
    exec(compile(src, path, "exec"), ns)
    return ns

NEW_DRY = "dry season (Nov–Mar)"          # en dash, to match the existing "Wet season (Apr–Oct)" label
NEW_DRY_2LINE = "dry season\\n(Nov–Mar)"   # panel (a) band label: two lines so it does not collide with the "Jul 0.035x" chip
NEW_XLAB = "Wet-season ÷ dry season (Nov–Mar)\\nretention (log scale)"   # panel (c): two lines, one line overflows the axes
NEW_MODIS = "MODIS good-or-marginal-quality share"

# ---------------------------------------------------------------- Figure 4 = fig3_seasonal_retention (experiment2)
e2 = patched_module("experiment2_seasonal_retention.py", [
    ('label="Harmattan (Nov–Mar)"', f'label="{NEW_DRY}"', 1),                                   # direct label on the season dumbbell (b)
    ('"Harmattan", transform=a0.get_xaxis_transform()', f'"{NEW_DRY_2LINE}", transform=a0.get_xaxis_transform()', 1),   # shaded-band label in panel (a)
    ('"Wet-season ÷ Harmattan retention (log scale)"', f'"{NEW_XLAB}"', 1),     # panel (c) axis text
], "exp2")
p("\n=== Figure 4: fig3_seasonal_retention ===")
res = e2["compute_seasonal_retention"](e2["DATA_DIR"])
days = e2["daily_counts"](e2["DATA_DIR"])
e2["plot_fig3"](res, days, os.path.join(OUT, "fig3_seasonal_retention.png"))

# ---------------------------------------------------------------- Figures 6 and S1 (experiment6)
e6 = patched_module("experiment6_zonal_modis.py", [
    ('"MODIS clear-sky share" if product == "MODIS"', f'"{NEW_MODIS}" if product == "MODIS"', 1),   # S1 legend entry (fig8)
    ('("MODIS clear-sky share", COLORS["MODIS"]', f'("{NEW_MODIS}", COLORS["MODIS"]', 1),            # Fig 6 series label (not drawn: legend is per source)
    ('"MODIS (NDVI, clear-sky, good-quality share)"', f'"MODIS (NDVI, good-or-marginal-quality share, good-quality share)"', 1),  # Fig 6 drawn legend entry
    ('save_figure(fig, name)', 'save_figure(fig, name, out_dir=OUT)', 2),
], "exp6")
e6["OUT"] = OUT
np, ZONE_ORDER, GHG = e6["np"], e6["ZONE_ORDER"], e6["GHG"]
e6["style"]()
p("\n=== Figures 6 and S1: experiment6 data prep (identical to its __main__ block, lines 288-311) ===")
cov = e6["zone_covariates"]()
cells = e6["zone_sounding_cells"](cov)
p(f"derived table cov: {len(cov)} rows; columns " + ", ".join(f"{c}:{t}" for c, t in cov.dtypes.astype(str).items()))
p(f"derived table cells (zone x product x year x month): {len(cells)} rows; columns " + ", ".join(f"{c}:{t}" for c, t in cells.dtypes.astype(str).items()))
fits = {}
for product, gas, _ in GHG:
    d = cells[(cells["product"] == product) & (cells["gas"] == gas) & (cells["n_total"] >= e6["MIN_TOTAL_FOR_RETENTION"])].reset_index(drop=True)
    d["rate"] = d["n_pass"] / d["n_total"]
    fits[product] = (e6["fit_zone_retention"](d, d["n_total"]), d)
m = cov.dropna(subset=["clear_frac"]).reset_index(drop=True)
m["rate"] = m["clear_frac"]
fits["MODIS"] = (e6["fit_zone_retention"](m, None), m)
e6["plot_fig8"](fits, None, "fig8_zonal_availability_vs_cloud")   # Figure S1
e6["plot_fig9"](cov, cells, "fig9_zonal_seasonal_cycles")         # Figure 6
p("\nSaved to " + OUT)
with open(os.path.join(ROOT, "revision", "results", "WP8_printout.txt"), "w", encoding="utf-8") as fh:
    fh.write("\n".join(log) + "\n")
