"""WP2 step 8: redraw the zone monthly-climatology figure (repo Figure 9 = manuscript Figure 6) with the bottom row
replaced by the detrended TROPOMI XCH4 climatology from WP2. Rows 1-4 are the existing code, unchanged.
Output: revision/results/Fig6_detrended.png (300 dpi) and .pdf. Nothing is written to figures/ or data/.
"""
import os, sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
RES = os.path.join(ROOT, "revision", "results")
sys.path.insert(0, ROOT); sys.path.insert(0, os.path.join(ROOT, "scripts"))
from figstyle import zero_line  # noqa: E402
from experiment5_weather_drivers import style, tidy, COLORS, MARKERS, MIN_TOTAL_FOR_RETENTION  # noqa: E402
from experiment6_zonal_modis import zone_covariates, zone_sounding_cells, ZONE_ORDER  # noqa: E402

CELLS = os.path.join(ROOT, "data", "processed", "covariates", "sounding_cells_region_month.parquet")
assert os.path.isfile(CELLS), "cells cache missing; refusing to rebuild it inside data/"

clim = pd.read_csv(os.path.join(RES, "WP2_climatologies.csv"))
ypm = pd.read_csv(os.path.join(RES, "WP2_years_per_month.csv"))
print("INPUT WP2_climatologies.csv", clim.shape, list(clim.columns))
print("INPUT WP2_years_per_month.csv", ypm.shape, list(ypm.columns))
clim = clim[(clim["product"] == "TROPOMI") & (clim["gas"] == "CH4")]
ypm = ypm[(ypm["product"] == "TROPOMI") & (ypm["gas"] == "CH4")]

style()
cov = zone_covariates()
cells = zone_sounding_cells(cov)
months = np.arange(1, 13)

fig, axes = plt.subplots(5, 3, figsize=(15.5, 14), dpi=300, sharex=True,
                         gridspec_kw={"height_ratios": [1, 1, 1.2, 1, 1.2]})
trop = cells[(cells["product"] == "TROPOMI") & (cells["n_total"] >= MIN_TOTAL_FOR_RETENTION)].copy()
trop["rate"] = trop["n_pass"] / trop["n_total"]
cl = lambda z, col: cov[cov.zone == z].groupby("month")[col].mean().reindex(months)
rows = [
    ("ERA5 total cloud\ncover (fraction)", (0, 1.02), [(None, "#34495E", "-", "o", lambda z: cl(z, "tcc_frac"))]),
    ("MODIS NDVI", (0.2, 0.8), [(None, COLORS["MODIS"], "-", MARKERS["MODIS"], lambda z: cl(z, "ndvi"))]),
    ("Usable-data share", (0, 1.02),
     [("TROPOMI QC retention", COLORS["TROPOMI"], "-", MARKERS["TROPOMI"],
       lambda z: trop[trop.zone == z].groupby("month")["rate"].mean().reindex(months)),
      ("MODIS clear-sky share", COLORS["MODIS"], "--", MARKERS["MODIS"], lambda z: cl(z, "clear_frac"))]),
    ("MODIS good-quality\nshare (reliability 0)", (0, 1.02), [(None, COLORS["MODIS"], "-.", "v", lambda z: cl(z, "frac_good"))]),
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
axes[0][0].text(1.0, 0.04, "Harmattan", fontsize=8, color="#935116")

# bottom row: detrended climatology (trend b*(t-2019) removed, equal weight per year), centred on its 12-month mean
for ax, zone in zip(axes[4], ZONE_ORDER):
    c = clim[clim["zone"] == zone].set_index("month")["clim_detrended"].reindex(months)
    n = ypm[ypm["zone"] == zone].set_index("month")["n_years"].reindex(months)
    dev = c - c.mean()
    ax.bar(months, dev.values, color=COLORS["TROPOMI"], width=0.7)
    for m in months:
        v = dev[m]
        if pd.notna(v):
            ax.text(m, v + (1.5 if v >= 0 else -1.5), f"{int(n[m])}", ha="center",
                    va="bottom" if v >= 0 else "top", fontsize=7.5, color="#444444")
    zero_line(ax)
    ax.axvspan(0.5, 3.5, color="#F5CBA7", alpha=0.25, lw=0, zorder=0)
    ax.axvspan(10.5, 12.5, color="#F5CBA7", alpha=0.25, lw=0, zorder=0)
    ax.set_xticks(months)
    ax.set_xticklabels(list("JFMAMJJASOND"))
    ax.set_xlabel("Month", fontsize=9.5)
    tidy(ax)
    print(f"{zone}: bottom-row bars range {dev.min():.1f} .. {dev.max():.1f} ppb, A1 = {dev.max() - dev.min():.1f}")
axes[4][0].set_ylabel("TROPOMI XCH4 detrended\nclimatology, minus its\n12-month mean (ppb)\n(label = years)", fontsize=9)
fig.tight_layout()
tr = axes[0][-1].get_position()
sources = [("ERA5 (cloud cover)", "#34495E", "o"),
           ("MODIS (NDVI, clear-sky, good-quality share)", COLORS["MODIS"], MARKERS["MODIS"]),
           ("TROPOMI (QC retention, XCH₄)", COLORS["TROPOMI"], MARKERS["TROPOMI"])]
handles = [plt.Line2D([], [], color=c, lw=2, marker=m, ms=6, markeredgecolor="white", markeredgewidth=0.8) for _, c, m in sources]
leg = fig.legend(handles, [s[0] for s in sources], loc="lower right", bbox_to_anchor=(tr.x1, tr.y1 + 0.004),
                 fontsize=8.5, frameon=True, facecolor="white", edgecolor="#CCCCCC", framealpha=1.0, borderaxespad=0)
leg.get_frame().set_linewidth(0.6)
fig.savefig(os.path.join(RES, "Fig6_detrended.png"), dpi=300, bbox_inches="tight")
fig.savefig(os.path.join(RES, "Fig6_detrended.pdf"), bbox_inches="tight")
print("saved Fig6_detrended.png/.pdf")
