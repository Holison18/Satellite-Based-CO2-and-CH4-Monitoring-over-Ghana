"""Task A: regenerate Figure 6 (repo fig9_zonal_seasonal_cycles) combining:
  - Bottom row from revision/scripts/wp2_fig6.py (detrended TROPOMI XCH4 climatology, bars labelled with years)
  - Label changes from revision/scripts/wp8_figure_labels.py:
      * Legend: "MODIS (NDVI, good-or-marginal-quality share, good-quality share)"
      * Shaded band: "dry season (Nov–Mar)" instead of "Harmattan"
Does not modify scripts/ or data/.
Outputs: revision/results/figures/Fig6_final.png (300 dpi) and .svg.
"""
import os
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
RES = os.path.join(ROOT, "revision", "results")
OUT = os.path.join(RES, "figures")
os.makedirs(OUT, exist_ok=True)

sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "scripts"))
from figstyle import save_figure, zero_line  # noqa: E402
from experiment5_weather_drivers import (  # noqa: E402
    style, tidy, COLORS, MARKERS, MIN_TOTAL_FOR_RETENTION,
)
from experiment6_zonal_modis import (  # noqa: E402
    zone_covariates, zone_sounding_cells, ZONE_ORDER,
)

CELLS = os.path.join(ROOT, "data", "processed", "covariates", "sounding_cells_region_month.parquet")
assert os.path.isfile(CELLS), "cells cache missing; refusing to rebuild it inside data/"

clim = pd.read_csv(os.path.join(RES, "WP2_climatologies.csv"))
ypm = pd.read_csv(os.path.join(RES, "WP2_years_per_month.csv"))
clim = clim[(clim["product"] == "TROPOMI") & (clim["gas"] == "CH4")]
ypm = ypm[(ypm["product"] == "TROPOMI") & (ypm["gas"] == "CH4")]

style()
cov = zone_covariates()
cells = zone_sounding_cells(cov)
months = np.arange(1, 13)

fig, axes = plt.subplots(
    5, 3, figsize=(15.5, 14), dpi=300, sharex=True,
    gridspec_kw={"height_ratios": [1, 1, 1.2, 1, 1.2]},
)
trop = cells[(cells["product"] == "TROPOMI") & (cells["n_total"] >= MIN_TOTAL_FOR_RETENTION)].copy()
trop["rate"] = trop["n_pass"] / trop["n_total"]
cl = lambda z, col: cov[cov.zone == z].groupby("month")[col].mean().reindex(months)

rows = [
    ("ERA5 total cloud\ncover (fraction)", (0, 1.02),
     [(None, "#34495E", "-", "o", lambda z: cl(z, "tcc_frac"))]),
    ("MODIS NDVI", (0.2, 0.8),
     [(None, COLORS["MODIS"], "-", MARKERS["MODIS"], lambda z: cl(z, "ndvi"))]),
    ("Usable-data share", (0, 1.02),
     [("TROPOMI QC retention", COLORS["TROPOMI"], "-", MARKERS["TROPOMI"],
       lambda z: trop[trop.zone == z].groupby("month")["rate"].mean().reindex(months)),
      ("MODIS good-or-marginal-quality share", COLORS["MODIS"], "--", MARKERS["MODIS"],
       lambda z: cl(z, "clear_frac"))]),
    ("MODIS good-quality\nshare (reliability 0)", (0, 1.02),
     [(None, COLORS["MODIS"], "-.", "v", lambda z: cl(z, "frac_good"))]),
]

for r, (ylabel, ylim, series) in enumerate(rows):
    for ax, zone in zip(axes[r], ZONE_ORDER):
        for label, color, ls, mk, fn in series:
            ax.plot(months, fn(zone).values, color=color, lw=2, linestyle=ls, marker=mk, ms=6,
                    markeredgecolor="white", markeredgewidth=0.8)
        ax.axvspan(0.5, 3.5, color="#F5CBA7", alpha=0.25, lw=0, zorder=0)
        ax.axvspan(10.5, 12.5, color="#F5CBA7", alpha=0.25, lw=0, zorder=0)
        ax.set_ylim(*ylim)
        tidy(ax)
    axes[r][0].set_ylabel(ylabel, fontsize=9.5)

for ax, zone in zip(axes[0], ZONE_ORDER):
    ax.set_title(f"{zone} Ghana", loc="left", fontsize=11, fontweight="bold")
axes[0][0].text(2.0, 0.04, "dry season\n(Nov–Mar)", fontsize=8, color="#935116",
                ha="center", va="bottom", linespacing=1.15)

# Bottom row: WP2 detrended climatology (trend b*(t-2019) removed, equal weight per year),
# centred on its 12-month mean, with headroom so year labels never touch the x-axis spine.
for ax, zone in zip(axes[4], ZONE_ORDER):
    c = clim[clim["zone"] == zone].set_index("month")["clim_detrended"].reindex(months)
    n = ypm[ypm["zone"] == zone].set_index("month")["n_years"].reindex(months)
    dev = c - c.mean()
    ax.bar(months, dev.values, color=COLORS["TROPOMI"], width=0.7)
    span = float(dev.max() - dev.min())
    pad = max(1.2, 0.03 * span)
    for m in months:
        v = dev[m]
        if pd.notna(v):
            ax.text(m, v + (pad if v >= 0 else -pad), f"{int(n[m])}", ha="center",
                    va="bottom" if v >= 0 else "top", fontsize=7.5, color="#444444")
    zero_line(ax)
    ax.axvspan(0.5, 3.5, color="#F5CBA7", alpha=0.25, lw=0, zorder=0)
    ax.axvspan(10.5, 12.5, color="#F5CBA7", alpha=0.25, lw=0, zorder=0)
    ax.set_ylim(float(dev.min()) - 0.14 * span, float(dev.max()) + 0.14 * span)
    ax.set_xticks(months)
    ax.set_xticklabels(list("JFMAMJJASOND"))
    ax.set_xlabel("Month", fontsize=9.5)
    tidy(ax)
    print(f"{zone}: bottom-row bars range {dev.min():.1f} .. {dev.max():.1f} ppb, A1 = {dev.max() - dev.min():.1f}")

axes[4][0].set_ylabel(
    "TROPOMI XCH4 detrended\nclimatology, minus its\n12-month mean (ppb)\n(label = years)",
    fontsize=9,
)

fig.tight_layout()

# Place framed legend above the top-row titles so the longer MODIS label does not collide with "North Ghana"
tr = axes[0][-1].get_position()
sources = [
    ("ERA5 (cloud cover)", "#34495E", "o"),
    ("MODIS (NDVI, good-or-marginal-quality share, good-quality share)", COLORS["MODIS"], MARKERS["MODIS"]),
    ("TROPOMI (QC retention, XCH₄)", COLORS["TROPOMI"], MARKERS["TROPOMI"]),
]
handles = [
    plt.Line2D([], [], color=c, lw=2, marker=m, ms=6, markeredgecolor="white", markeredgewidth=0.8)
    for _, c, m in sources
]
leg = fig.legend(
    handles, [s[0] for s in sources],
    loc="lower right", bbox_to_anchor=(tr.x1, tr.y1 + 0.025),
    fontsize=8.5, frameon=True, facecolor="white", edgecolor="#CCCCCC",
    framealpha=1.0, borderaxespad=0,
)
leg.get_frame().set_linewidth(0.6)

save_figure(fig, "Fig6_final", out_dir=OUT)
