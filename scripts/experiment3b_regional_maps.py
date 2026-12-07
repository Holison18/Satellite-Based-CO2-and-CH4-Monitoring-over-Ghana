"""
experiment3b_regional_maps.py

Experiment 3b: map companion to Experiment 3 -- the spatial distribution of
the regional median concentration across Ghana's 16 admin-1 regions for the
three well-powered product-gas combinations (TROPOMI XCH4, OCO-2 XCO2,
OCO-3 XCO2).

Method:
  1. Assign QC-passed soundings to regions exactly as in Experiment 3
     (assign_region, GADM v4.1 level-1 polygons).
  2. Per product, take each region's median value and sounding count N.
  3. Classify the 16 medians into four quantile (quartile) classes --
     Very low / Low / Medium / High -- so each class holds ~4 regions.
     A classed choropleth with a few sequential ColorBrewer classes is the
     standard way to map a small number of areal units: readers compare
     classes, not shades on a continuous ramp. Breaks are computed per
     gas: TROPOMI XCH4 from its own 16 medians, and OCO-2 / OCO-3 XCO2 from
     their 32 medians pooled, so both XCO2 maps share one scale and a colour
     means the same ppm range on each (ranges are stated in each legend).
  4. Regions with N < 50 are hatched as sparse; their median is still
     classified but should be read with caution.

Outputs:
  - Printed per-region median, N and class
  - figures/fig17_regional_median_maps.png + .svg (CH4 panel in deep purple -> red,
    CO2 panels in ColorBrewer YlOrRd)
"""

import os
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Patch
import matplotlib.patheffects as pe

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.dirname(HERE)
sys.path.insert(0, ROOT_DIR)
from figstyle import apply_style, save_figure, LEGEND_STYLE, INK  # noqa: E402

from experiment3_regional_variation import DATA_DIR, load_ghana_regions, assign_region  # noqa: E402

CLASS_NAMES = ["Very low", "Low", "Medium", "High"]
YLORRD = ["#FFFFB2", "#FECC5C", "#FD8D3C", "#E31A1C"]      # ColorBrewer YlOrRd, 4 classes (CO2)
PURPLE_RED = ["#4A1486", "#8E2C8E", "#C2306E", YLORRD[-1]]  # deep purple -> the CO2 panels' deep red (CH4)

# (product, gas, unit, panel heading, decimals, class colours, region border colour)
PRODUCTS = [
    ("TROPOMI", "CH4", "ppb", "(a) TROPOMI XCH$_4$", 0, PURPLE_RED, "white"),
    ("OCO-2", "CO2", "ppm", "(b) OCO-2 XCO$_2$", 1, YLORRD, "#6B7280"),
    ("OCO-3", "CO2", "ppm", "(c) OCO-3 XCO$_2$", 1, YLORRD, "#6B7280"),
]
SPARSE_N = 50


def regional_medians(product, gas, regions):
    df = pd.read_parquet(os.path.join(DATA_DIR, f"{product}_{gas}_ghana.parquet"))
    df = assign_region(df[df["quality_pass"]], regions).dropna(subset=["region"])
    return df.groupby("region")["value"].agg(median="median", n="size")


def class_scale(values):
    """Quartile scale (min, [q25, q50, q75], max) for a set of regional medians."""
    return np.min(values), np.quantile(values, [0.25, 0.5, 0.75]), np.max(values)


def draw_geom(ax, geom, **kw):
    for poly in getattr(geom, "geoms", [geom]):
        ax.add_patch(Polygon(np.asarray(poly.exterior.coords), closed=True, **kw))


def plot_panel(ax, regions, stats, scale, unit, title, decimals, colors, edge, label_regions):
    lo, breaks, hi = scale
    stats = stats.assign(cls=np.searchsorted(breaks, stats["median"].to_numpy(), side="right"))
    for name, geom in regions:
        if name not in stats.index:
            draw_geom(ax, geom, facecolor="#F3F4F6", edgecolor="white", lw=0.8)
            continue
        row = stats.loc[name]
        sparse = row["n"] < SPARSE_N
        draw_geom(ax, geom, facecolor=colors[int(row["cls"])], edgecolor=edge, lw=0.5)
        if sparse:  # separate overlay so the hatch is dark whatever the fill
            draw_geom(ax, geom, facecolor="none", edgecolor="#374151", lw=0, hatch="////")
        if label_regions:
            c = geom.representative_point()
            ax.text(c.x, c.y, name.replace("Greater ", "Gt. "), ha="center", va="center",
                    fontsize=6, color=INK,
                    path_effects=[pe.withStroke(linewidth=1.8, foreground="white")])

    ax.set_title(title, loc="left", fontsize=10, fontweight="bold", pad=6)
    ax.set_aspect("equal")
    ax.set_xlim(-3.4, 1.3)
    ax.set_ylim(4.6, 11.3)
    ax.set_axis_off()
    return stats


def class_handles(scale, decimals, colors, sparse):
    lo, breaks, hi = scale
    edges = [lo, *breaks, hi]
    fmt = f"{{:.{decimals}f}}"
    handles = [Patch(facecolor=colors[i], edgecolor="#6B7280", lw=0.4,
                     label=f"{CLASS_NAMES[i]}  ({fmt.format(edges[i])}–{fmt.format(edges[i + 1])})")
               for i in range(4)]
    if sparse:
        handles.append(Patch(facecolor="white", edgecolor="#374151", hatch="////", lw=0.4,
                             label=f"Sparse (N < {SPARSE_N})"))
    return handles


def add_legend(axes, handles, title, ncol):
    """Framed legend centred below the given panels, outside the maps so it
    never covers a region. One legend per scale, so panels sharing a scale
    share a legend."""
    fig = axes[0].figure
    boxes = [ax.get_position() for ax in axes]
    x = (min(b.x0 for b in boxes) + max(b.x1 for b in boxes)) / 2
    leg = fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(x, min(b.y0 for b in boxes)),
                     ncol=ncol, title=title, fontsize=7, title_fontsize=7.5, handlelength=1.4,
                     borderpad=0.6, columnspacing=1.2, **LEGEND_STYLE)
    leg._legend_box.align = "left"
    leg.get_frame().set_linewidth(0.6)
    return leg


if __name__ == "__main__":
    apply_style()
    plt.rcParams["hatch.linewidth"] = 0.5
    regions = load_ghana_regions()

    medians = {(p, g): regional_medians(p, g, regions) for p, g, *_ in PRODUCTS}
    # One scale per gas: OCO-2 and OCO-3 XCO2 share breaks from their pooled medians
    scales = {gas: class_scale(np.concatenate([m["median"].to_numpy()
                                               for (_, g), m in medians.items() if g == gas]))
              for gas in {g for _, g in medians}}

    fig, axes = plt.subplots(1, 3, figsize=(12, 5.6), dpi=300)
    for ax, (product, gas, unit, title, dec, colors, edge) in zip(axes, PRODUCTS):
        print(f"\n=== {product} {gas} ===")
        stats = plot_panel(ax, regions, medians[(product, gas)], scales[gas], unit, title, dec,
                           colors, edge, label_regions=True)
        out = stats.assign(cls=[CLASS_NAMES[c] for c in stats["cls"]]).sort_values("median")
        print(out.to_string(float_format=lambda x: f"{x:.2f}"))

    fig.tight_layout(w_pad=0.5)

    # One legend per gas, centred under the panel(s) that use its scale
    for gas in dict.fromkeys(g for _, g, *_ in PRODUCTS):
        idx = [i for i, p in enumerate(PRODUCTS) if p[1] == gas]
        _, _, unit, _, dec, colors, _ = PRODUCTS[idx[0]]
        sparse = any((medians[PRODUCTS[i][:2]]["n"] < SPARSE_N).any() for i in idx)
        title = f"Regional median ({unit}), quartile classes"
        if len(idx) > 1:
            title += ", shared by " + " and ".join(PRODUCTS[i][3].split()[0] for i in idx)
        add_legend([axes[i] for i in idx], class_handles(scales[gas], dec, colors, sparse), title,
                   ncol=2 if len(idx) == 1 else 3)

    save_figure(fig, "fig17_regional_median_maps")
