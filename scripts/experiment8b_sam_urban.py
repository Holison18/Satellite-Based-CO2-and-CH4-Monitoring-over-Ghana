"""
experiment8b_sam_urban.py

Experiment 8b: targeted urban assessment from OCO-3 Snapshot Area Maps
(SAM, operation_mode == 4) over Ghana -- does the Accra/Tema SAM record show
an urban XCO2 enhancement over a month-matched background?

Method:
  1. SAM inventory: all attempted SAM soundings vs the full OCO-3 record over
     Ghana (count, share, acquisition dates, QC-passed count).
  2. Urban subsets: QC-passed SAM soundings within 0.3 deg of Accra/Tema
     (centre shared with Experiment 8B) and of Kumasi.
  3. Background: QC-passed OCO-3 nadir and glint soundings (operation_mode
     0/1) over Ghana from the same year-months as the Accra/Tema SAM
     revisits, so the comparison is not confounded by the seasonal cycle or
     the growth trend.
  4. Welch's t-test (unequal variances) for urban minus background.

Outputs:
  - Printed inventory and test results
  - figures/fig18_oco3_sam_map.png + .svg (all attempted vs QC-passed SAM soundings)
  - figures/fig19_sam_urban_vs_background.png + .svg (XCO2 densities)
"""

import os
import sys
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.dirname(HERE)
sys.path.insert(0, ROOT_DIR)
sys.path.insert(0, HERE)
from figstyle import apply_style, save_figure, INK, MUTED  # noqa: E402
from experiment3_regional_variation import DATA_DIR, load_ghana_regions  # noqa: E402
from experiment8_co2_hotspots import ACCRA  # noqa: E402

KUMASI = (6.69, -1.62)
RADIUS = 0.3                       # deg, urban target radius
SAM, NADIR, GLINT = 4, 0, 1
URBAN_COLOR = "#B2182B"            # ColorBrewer RdBu ends
BG_COLOR = "#2166AC"


def within(df, centre, r=RADIUS):
    return np.hypot(df["lat"] - centre[0], df["lon"] - centre[1]) <= r


def draw_regions(ax, regions):
    for _, geom in regions:
        for poly in getattr(geom, "geoms", [geom]):
            x, y = poly.exterior.xy
            ax.plot(x, y, color="#9CA3AF", lw=0.4, zorder=1)


def plot_map(sam, regions, name):
    qc = sam[sam["quality_pass"]]
    vmin, vmax = np.percentile(qc["value"], [2, 98])
    fig, axes = plt.subplots(1, 2, figsize=(10, 5.6), dpi=300,
                             gridspec_kw=dict(width_ratios=[1, 1.15]))
    views = [("(a) Ghana", (-3.4, 1.3), (4.1, 11.3)),
             ("(b) Accra/Tema", (ACCRA[1] - 0.45, ACCRA[1] + 0.45), (ACCRA[0] - 0.35, ACCRA[0] + 0.45))]
    for ax, (title, xl, yl) in zip(axes, views):
        draw_regions(ax, regions)
        ax.scatter(sam["lon"], sam["lat"], s=1.5, color="#D1D5DB", linewidths=0, zorder=2)
        sc = ax.scatter(qc["lon"], qc["lat"], c=qc["value"], cmap="viridis", vmin=vmin, vmax=vmax,
                        s=3 if ax is axes[0] else 6, linewidths=0, zorder=3)
        ax.add_patch(Circle((ACCRA[1], ACCRA[0]), RADIUS, fill=False, ec=INK, lw=0.7, ls="--", zorder=4))
        ax.set_xlim(*xl)
        ax.set_ylim(*yl)
        ax.set_aspect("equal")
        ax.set_title(title, loc="left", fontsize=10, fontweight="bold", pad=6)
        ax.set_xlabel("Longitude (°E)", fontsize=8.5)
        ax.tick_params(labelsize=7.5)
    axes[0].set_ylabel("Latitude (°N)", fontsize=8.5)

    # Direct labels instead of a legend
    ax = axes[0]
    ax.plot(KUMASI[1], KUMASI[0], "o", ms=4, mfc="none", mec=INK, mew=0.8, zorder=4)
    ax.annotate("Kumasi", (KUMASI[1], KUMASI[0]), xytext=(-6, 4), textcoords="offset points",
                ha="right", fontsize=7.5, color=INK)
    ax.annotate("Accra/Tema", (ACCRA[1] + RADIUS, ACCRA[0] - RADIUS * 0.6), xytext=(4, 0),
                textcoords="offset points", ha="left", va="center", fontsize=7.5, color=INK)
    ax.text(0.02, 0.01, f"grey: all attempted SAM soundings (n = {len(sam):,})\n"
                        f"coloured: QC-passed (n = {len(qc):,})",
            transform=ax.transAxes, fontsize=7, color=MUTED, va="bottom")
    axes[1].text(ACCRA[1] + RADIUS * 0.75, ACCRA[0] - RADIUS * 0.75, f"{RADIUS}° radius",
                 fontsize=7, color=INK, ha="left", va="top")

    cb = fig.colorbar(sc, ax=axes, shrink=0.75, pad=0.02)
    cb.set_label("XCO$_2$ (ppm)", fontsize=8.5)
    cb.outline.set_linewidth(0.4)
    cb.ax.tick_params(labelsize=7.5)
    save_figure(fig, name)


def plot_density(urban, bg, res, name):
    fig, ax = plt.subplots(figsize=(6.5, 4), dpi=300)
    lo, hi = np.percentile(np.concatenate([urban, bg]), [0.5, 99.5])
    xs = np.linspace(lo - 1, hi + 1, 400)
    for v, color, label in [(bg, BG_COLOR, "Month-matched background"), (urban, URBAN_COLOR, "Accra/Tema SAM")]:
        dens = stats.gaussian_kde(v)(xs)
        ax.fill_between(xs, dens, color=color, alpha=0.15, lw=0)
        ax.plot(xs, dens, color=color, lw=1.4)
        ax.axvline(v.mean(), color=color, lw=1, ls="--")
        text = f"{label}\nn = {len(v):,}, mean {v.mean():.2f} ppm"
        if color == URBAN_COLOR:  # label the low-side mode, clear of the background curve
            k = np.argmax(np.where(xs < v.mean(), dens, 0))
            ax.annotate(text, (xs[k], dens[k]), xytext=(-6, 6), textcoords="offset points",
                        ha="right", va="bottom", fontsize=7.5, color=color)
        else:
            k = np.argmax(dens)
            ax.annotate(text, (xs[k], dens[k]), xytext=(18, 0), textcoords="offset points",
                        ha="left", va="top", fontsize=7.5, color=color)
    ax.text(0.02, 0.97, f"Δ = {res['delta']:+.2f} ppm\nWelch t = {res['t']:.2f}, p = {res['p']:.2g}",
            transform=ax.transAxes, ha="left", va="top", fontsize=8, color=INK)
    ax.set_ylim(0, ax.get_ylim()[1] * 1.15)
    ax.set_xlabel("XCO$_2$ (ppm)", fontsize=9)
    ax.set_ylabel("Probability density", fontsize=9)
    ax.tick_params(labelsize=8)
    save_figure(fig, name)


if __name__ == "__main__":
    apply_style()
    d = pd.read_parquet(os.path.join(DATA_DIR, "OCO-3_CO2_ghana.parquet"))
    d["time"] = pd.to_datetime(d["time"])
    regions = load_ghana_regions()

    sam = d[d["operation_mode"] == SAM]
    qc = sam[sam["quality_pass"]]
    print(f"SAM soundings: {len(sam):,} of {len(d):,} OCO-3 soundings ({len(sam) / len(d):.1%}), "
          f"{sam['time'].dt.date.nunique()} dates, {sam['time'].min():%Y-%m-%d} to {sam['time'].max():%Y-%m-%d}; "
          f"QC-passed {len(qc):,}")
    for name, centre in [("Accra/Tema", ACCRA), ("Kumasi", KUMASI)]:
        a, q = sam[within(sam, centre)], qc[within(qc, centre)]
        print(f"  {name} (<= {RADIUS} deg): attempted {len(a):,} on {a['time'].dt.date.nunique()} dates; "
              f"QC-passed {len(q):,} on {q['time'].dt.date.nunique()} dates")

    urban = qc[within(qc, ACCRA)]
    months = urban["time"].dt.to_period("M").unique()
    bg = d[d["quality_pass"] & d["operation_mode"].isin([NADIR, GLINT])
           & d["time"].dt.to_period("M").isin(months)]
    t, p = stats.ttest_ind(urban["value"], bg["value"], equal_var=False)
    res = {"delta": urban["value"].mean() - bg["value"].mean(), "t": t, "p": p}
    print(f"\nAccra/Tema SAM: n={len(urban):,}, mean {urban['value'].mean():.2f} ppm "
          f"({urban['time'].dt.date.nunique()} revisits, {len(months)} year-months)")
    print(f"Background (nadir+glint, same year-months): n={len(bg):,}, mean {bg['value'].mean():.2f} ppm")
    print(f"Delta {res['delta']:+.2f} ppm, Welch t={t:.2f}, p={p:.2g}")

    plot_map(sam, regions, "fig18_oco3_sam_map")
    plot_density(urban["value"].to_numpy(), bg["value"].to_numpy(), res, "fig19_sam_urban_vs_background")
