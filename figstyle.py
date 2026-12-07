"""
figstyle.py

Shared figure style for every plot in the project, following the
visualization guidelines in CLAUDE.md: sans-serif type, no top/right
spines, a light #E2E8F0 grid and zero lines, direct labels where they
read well (framed corner legends via place_legend where they don't), and
output as SVG + 300 dpi PNG in ./figures/.
"""

import os
import numpy as np
import matplotlib.pyplot as plt

ROOT_DIR = os.path.dirname(os.path.abspath(__file__))
FIG_DIR = os.path.join(ROOT_DIR, "figures")

FONT = ["Inter", "Helvetica Neue", "Segoe UI", "Arial", "DejaVu Sans"]  # Inter/Helvetica if installed
INK = "#1C2833"
MUTED = "#6B7280"
GRID = "#E2E8F0"


def apply_style(font_size=None):
    rc = {
        "font.family": "sans-serif", "font.sans-serif": FONT,
        "mathtext.default": "regular", "svg.fonttype": "none",
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.linewidth": 0.6, "axes.edgecolor": INK, "axes.labelcolor": INK,
        "axes.axisbelow": True,
        "grid.color": GRID, "grid.linewidth": 0.6, "grid.linestyle": "-", "grid.alpha": 1.0,
        "xtick.color": INK, "ytick.color": INK, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
        "legend.frameon": False,
    }
    if font_size is not None:
        rc["font.size"] = font_size
    plt.rcParams.update(rc)


def zero_line(ax, value=0.0, axis="y", lw=1.4):
    """Reference line (zero, 1x, ...) in the light grid grey, drawn under the data."""
    (ax.axhline if axis == "y" else ax.axvline)(value, color=GRID, lw=lw, zorder=0)


def label_ends(ax, items, fontsize=7.5, pad=4, min_gap=None):
    """Direct labels in the axes' right margin, one per series, each at its
    series' last y value and nudged apart so none overlap.
    items: [(y_data, text, color), ...]. Call after the layout is final."""
    if not items:
        return
    min_gap = (min_gap or fontsize * 1.25) * ax.figure.dpi / 72
    ys = np.array([ax.transData.transform((ax.get_xlim()[1], y))[1] for y, _, _ in items])
    order = np.argsort(ys)
    placed = ys.copy()
    for k, i in enumerate(order):
        if k and placed[i] - placed[order[k - 1]] < min_gap:
            placed[i] = placed[order[k - 1]] + min_gap
    to_axes = ax.transAxes.inverted()
    for (y, text, color), py in zip(items, placed):
        ya = to_axes.transform((0, py))[1]
        ax.annotate(text, xy=(1.0, ya), xycoords="axes fraction", xytext=(pad, 0),
                    textcoords="offset points", ha="left", va="center", fontsize=fontsize,
                    color=color, annotation_clip=False)


LEGEND_STYLE = dict(frameon=True, facecolor="white", framealpha=0.92, edgecolor="#CCCCCC")


def _data_points(ax):
    """Display-space points of everything plotted on ax (line segments
    densified so a line crossing a box counts), split into solid marks and
    faint ones (alpha < 0.3, e.g. background scatter). Grid-coloured
    reference lines are skipped."""
    solid, faint = [], []

    def add(xy, alpha):
        xy = xy[np.isfinite(xy).all(axis=1)]
        if len(xy):
            (faint if alpha < 0.3 else solid).append(xy)

    for ln in ax.lines:
        if ln.get_color() == GRID:
            continue
        xy = ln.get_transform().transform(np.asarray(ln.get_xydata(), float))
        if ln.get_linestyle() not in ("None", "", " ") and len(xy) > 1:
            t = np.linspace(0, 1, 12)[:, None, None]
            xy = (xy[:-1] + t * (xy[1:] - xy[:-1])).reshape(-1, 2)
        add(xy, ln.get_alpha() if ln.get_alpha() is not None else 1.0)
    for coll in ax.collections:
        alpha = coll.get_alpha() if coll.get_alpha() is not None else 1.0
        if hasattr(coll, "get_segments") and len(coll.get_segments()):
            t = np.linspace(0, 1, 12)[:, None]
            for seg in coll.get_segments():
                seg = coll.get_transform().transform(np.asarray(seg, float))
                add(np.vstack([seg[i] + t * (seg[i + 1] - seg[i]) for i in range(len(seg) - 1)]), alpha)
        off = coll.get_offsets()
        if len(off):
            add(coll.get_offset_transform().transform(np.asarray(off, float)), alpha)
    return (np.vstack(solid) if solid else np.empty((0, 2)),
            np.vstack(faint) if faint else np.empty((0, 2)))


def _hits(bbox, pts, pad=3):
    return int(((pts[:, 0] > bbox.x0 - pad) & (pts[:, 0] < bbox.x1 + pad)
                & (pts[:, 1] > bbox.y0 - pad) & (pts[:, 1] < bbox.y1 + pad)).sum())


def place_legend(axes, handles=None, labels=None, locs=("upper right", "lower left"), **kw):
    """Framed legend (the project's former legend style) in the first
    candidate corner, across one or more axes, that covers no plotted lines
    or markers (ties broken by fewest faint background points). If every
    corner covers data, the y-limit is raised until the legend in the first
    axes' upper-right corner sits clear above it. Call after the layout is
    final; returns the legend."""
    axes = list(np.atleast_1d(axes))
    if handles is None:
        handles, labels = axes[0].get_legend_handles_labels()
    fig = axes[0].figure
    fig.canvas.draw()  # finalise autoscaled limits so data positions are measured correctly
    renderer = fig.canvas.get_renderer()
    kw = {**LEGEND_STYLE, "fontsize": 8.5, **kw}

    best = None
    for ax in axes:
        solid, faint = _data_points(ax)
        for loc in locs:
            leg = ax.legend(handles, labels, loc=loc, **kw)
            bb = leg.get_window_extent(renderer)
            score = (_hits(bb, solid), _hits(bb, faint))
            leg.remove()
            if best is None or score < best[0]:
                best = (score, ax, loc)
    (n_solid, _), ax, loc = best
    if n_solid:  # no clear corner: make headroom above the data instead
        ax, loc = axes[0], locs[0]
        for _ in range(15):
            leg = ax.legend(handles, labels, loc=loc, **kw)
            if not _hits(leg.get_window_extent(renderer), _data_points(ax)[0]):
                break
            leg.remove()
            lo, hi = ax.get_ylim()
            ax.set_ylim(lo, lo * (hi / lo) ** 1.12 if ax.get_yscale() == "log" else lo + (hi - lo) * 1.12)
    else:
        leg = ax.legend(handles, labels, loc=loc, **kw)
    leg.get_frame().set_linewidth(0.6)
    return leg


def save_figure(fig, name, out_dir=FIG_DIR):
    """Save as <out_dir>/<name>.png (300 dpi) and .svg, then close."""
    os.makedirs(out_dir, exist_ok=True)
    path = os.path.join(out_dir, f"{name}.png")
    fig.savefig(path, dpi=300, bbox_inches="tight")
    fig.savefig(os.path.join(out_dir, f"{name}.svg"), bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {path} (+ .svg)")
    return path
