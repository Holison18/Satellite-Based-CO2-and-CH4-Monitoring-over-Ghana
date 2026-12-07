"""
experiment2_seasonal_retention.py

Experiment 2: does QC retention (retrieval success) covary with season?

Splits every product-gas archive into two West African seasons:
  - Harmattan (dry, dusty):  Nov, Dec, Jan, Feb, Mar
  - Wet (monsoon/cloudy):    Apr, May, Jun, Jul, Aug, Sep, Oct

For each product-gas, computes the raw QC pass rate (retention rate) in each
season, then normalizes each product's seasonal rates by that same product's
own overall (all-season) rate. This "internally normalized availability
ratio" (seasonal rate / that product's own overall rate) is what makes the
products comparable on one axis despite wildly different absolute QC
strictness (Experiment 1: GOSAT/GOSAT-2 ~40-100% vs OCO-2/3 ~20% vs TROPOMI
~53%) -- a ratio of 1.0 means "typical for this product", not "100% pass
rate". A product with no seasonal effect sits at 1.0 in both seasons; a
product whose retrievals are seasonally suppressed shows ratio < 1 in the
suppressed season and > 1 in the other.

Outputs:
  - Printed table (raw counts, raw rates, normalized ratios) per product-gas
  - data/processed/images/fig3_seasonal_retention.png
"""

import os
import glob
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.colors
import matplotlib.lines
import matplotlib.ticker
import matplotlib.transforms
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.dirname(HERE)
DATA_DIR = os.path.join(ROOT_DIR, "data", "processed")
IMG_DIR = os.path.join(DATA_DIR, "images")
FIG_DIR = os.path.join(ROOT_DIR, "figures")  # CLAUDE.md visualization guidelines

HARMATTAN_MONTHS = {11, 12, 1, 2, 3}
WET_MONTHS = {4, 5, 6, 7, 8, 9, 10}


def season_of(month: int) -> str:
    return "Harmattan" if month in HARMATTAN_MONTHS else "Wet"


def compute_seasonal_retention(data_dir: str) -> pd.DataFrame:
    rows = []
    for fpath in sorted(glob.glob(os.path.join(data_dir, "*.parquet"))):
        df = pd.read_parquet(fpath, columns=["product", "gas", "time", "quality_pass"])
        if df.empty:
            continue
        product = df["product"].iloc[0]
        gas = df["gas"].iloc[0]
        df["season"] = pd.to_datetime(df["time"]).dt.month.map(season_of)

        overall_total = len(df)
        overall_passed = int(df["quality_pass"].sum())
        overall_rate = overall_passed / overall_total if overall_total else np.nan

        for season in ("Harmattan", "Wet"):
            sdf = df[df["season"] == season]
            total = len(sdf)
            passed = int(sdf["quality_pass"].sum())
            rate = passed / total if total else np.nan
            rows.append({
                "product": product,
                "gas": gas,
                "season": season,
                "total": total,
                "passed": passed,
                "retention_rate": rate,
                "overall_rate": overall_rate,
                "normalized_ratio": (rate / overall_rate) if overall_rate else np.nan,
            })
    return pd.DataFrame(rows)


def print_table(df: pd.DataFrame):
    print(f"\n{'Product':<9} {'Gas':<4} {'Season':<10} {'Total':>9} {'Passed':>9} "
          f"{'Retention %':>12} {'Overall %':>10} {'Norm. Ratio':>12}")
    print("-" * 80)
    for _, r in df.sort_values(["product", "gas", "season"]).iterrows():
        print(f"{r['product']:<9} {r['gas']:<4} {r['season']:<10} {r['total']:>9,} "
              f"{r['passed']:>9,} {r['retention_rate']*100:>11.1f}% "
              f"{r['overall_rate']*100:>9.1f}% {r['normalized_ratio']:>11.2f}x")


def daily_counts(data_dir: str) -> dict:
    """{(product, gas): per-day retrieved/passed counts with season}. Overpass
    days, not soundings, are the resampling unit for the confidence intervals:
    soundings from one overpass share cloud and aerosol conditions, so a
    sounding-level binomial interval would be far too narrow (the same
    pseudoreplication problem as Experiment 3)."""
    out = {}
    for fpath in sorted(glob.glob(os.path.join(data_dir, "*.parquet"))):
        df = pd.read_parquet(fpath, columns=["product", "gas", "time", "quality_pass"])
        if df.empty:
            continue
        t = pd.to_datetime(df["time"])
        d = (df.assign(day=t.dt.normalize())
             .groupby("day")["quality_pass"].agg(total="size", passed="sum").reset_index())
        d["season"] = d["day"].dt.month.map(season_of)
        out[(df["product"].iloc[0], df["gas"].iloc[0])] = d
    return out


def bootstrap_ci(d: pd.DataFrame, n_boot: int = 2000, seed: int = 0) -> dict:
    """95% day-level bootstrap CIs for each season's retention rate and its
    normalized ratio. Days are resampled within each season, and the overall
    rate is recomputed from the same resample."""
    rng = np.random.default_rng(seed)
    sums = {}
    for s in ("Harmattan", "Wet"):
        g = d[d["season"] == s]
        idx = rng.integers(0, len(g), size=(n_boot, len(g)))
        sums[s] = (g["passed"].to_numpy()[idx].sum(1), g["total"].to_numpy()[idx].sum(1))
    overall = (sums["Harmattan"][0] + sums["Wet"][0]) / (sums["Harmattan"][1] + sums["Wet"][1])
    ci = {}
    for s, (p, n) in sums.items():
        rate = p / n
        ci[(s, "rate")] = np.percentile(rate, [2.5, 97.5])
        ci[(s, "ratio")] = np.percentile(rate / overall, [2.5, 97.5])
    ci["wet_over_harm"] = np.percentile((sums["Wet"][0] / sums["Wet"][1])
                                        / (sums["Harmattan"][0] / sums["Harmattan"][1]), [2.5, 97.5])
    ci["n_days"] = {s: int((d["season"] == s).sum()) for s in ("Harmattan", "Wet")}
    return ci


def monthly_retention(d: pd.DataFrame, n_boot: int = 2000, seed: int = 0) -> pd.DataFrame:
    """Per calendar month: retention / the product's overall retention, with a
    95% day-level bootstrap CI (days resampled within the month; the overall
    rate is held at its point estimate)."""
    rng = np.random.default_rng(seed)
    overall = d["passed"].sum() / d["total"].sum()
    rows = []
    for m in range(1, 13):
        g = d[d["day"].dt.month == m]
        if g.empty:
            continue
        idx = rng.integers(0, len(g), size=(n_boot, len(g)))
        boot = g["passed"].to_numpy()[idx].sum(1) / g["total"].to_numpy()[idx].sum(1)
        lo, hi = np.percentile(boot / overall, [2.5, 97.5])
        rows.append({"month": m, "ratio": g["passed"].sum() / g["total"].sum() / overall,
                     "lo": lo, "hi": hi, "n_days": len(g)})
    return pd.DataFrame(rows)


SEASON_STYLE = {  # validated pair (dataviz validate_palette.js: CVD dE 22.7); marker shape as a second cue
    "Harmattan": dict(color="#B86E14", marker="o", label="Harmattan (Nov–Mar)"),
    "Wet": dict(color="#2C5E9E", marker="s", label="Wet season (Apr–Oct)"),
}
ROW_ORDER = [("TROPOMI", "CH4"), ("GOSAT-2", "CH4"), ("GOSAT", "CH4"),
             ("OCO-2", "CO2"), ("OCO-3", "CO2"), ("GOSAT-2", "CO2"), ("GOSAT", "CO2")]
INK, MUTED, GRID = "#1C2833", "#6B7280", "#E5E7EB"


def bubble_area(n, marker="o"):
    """Marker area (pt^2) for a pre-filter volume. Log-scaled because volumes
    span six orders of magnitude (2 to 1.3M); a linear area would reduce every
    product but TROPOMI to a dot. matplotlib's `s` is the bounding-box area,
    so a square is shrunk by pi/4 to cover the same ink as a circle."""
    area = 18.0 + 42.0 * np.log10(np.maximum(n, 1))
    return area * (np.pi / 4 if marker == "s" else 1.0)


# One entry per distinct point pair. GOSAT-2 CO2 and CH4 are the same 699
# soundings with the same pass set (Experiment 1), so they are drawn once.
# Label offsets (points) are hand-placed around each Harmattan point.
EV_PRODUCTS = [
    (("TROPOMI", "CH4"), "TROPOMI CH$_4$", (-10, 10), "right"),
    (("OCO-2", "CO2"), "OCO-2 CO$_2$", (0, -22), "center"),
    (("OCO-3", "CO2"), "OCO-3 CO$_2$", (-12, 7), "right"),
    (("GOSAT-2", "CO2"), "GOSAT-2 CO$_2$ = CH$_4$", (10, 8), "left"),
    # GOSAT CO2/CH4 points nearly coincide, so one label covers both
    (("GOSAT", "CO2"), "GOSAT CO$_2$ & CH$_4$ (only 2–4 wet-season soundings)", (-6, -14), "center"),
    (("GOSAT", "CH4"), None, (0, 0), None),
]


def plot_efficiency_volume(df: pd.DataFrame, days: dict, out_path: str):
    """Efficiency-volume plot: usable (QC-passed) soundings on a log x axis
    against QC retention on y, one point per product and season, with each
    product's Harmattan -> wet shift drawn as an arrow. Bubble area encodes
    the pre-filter (retrieved) volume. Vertical bars are 95% day-level
    bootstrap intervals on retention."""
    plt.rcParams.update({
        "font.family": "serif", "font.serif": ["Times New Roman", "DejaVu Serif"],
        "font.size": 8, "axes.linewidth": 0.6, "axes.edgecolor": INK,
        "xtick.major.width": 0.6, "ytick.major.width": 0.6,
        "xtick.major.size": 3, "ytick.major.size": 3, "xtick.color": INK, "ytick.color": INK,
        "axes.labelcolor": INK, "mathtext.default": "regular",
    })
    idx = df.set_index(["product", "gas", "season"])
    cis = {c: bootstrap_ci(days[c]) for c, *_ in EV_PRODUCTS}

    fig, ax = plt.subplots(figsize=(7.2, 4.7))

    pts = []  # every plotted (passed, rate%) for the quadrant split
    for c, label, (dx, dy), ha in EV_PRODUCTS:
        weak = cis[c]["n_days"]["Wet"] < 10  # GOSAT: 2-4 wet-season soundings
        alpha = 0.45 if weak else 1.0
        xy = {}
        for s in ("Harmattan", "Wet"):
            r = idx.loc[(c[0], c[1], s)]
            st = SEASON_STYLE[s]
            x, y = r["passed"], r["retention_rate"] * 100
            lo, hi = cis[c][(s, "rate")] * 100
            area = bubble_area(r["total"], st["marker"])
            ax.errorbar(x, y, yerr=[[y - lo], [hi - y]], fmt="none", ecolor=st["color"],
                        elinewidth=0.9, capsize=0, alpha=alpha, zorder=2)
            ax.scatter(x, y, s=area, marker=st["marker"], color=st["color"], alpha=0.3 * alpha,
                       lw=0, zorder=3)
            ax.scatter(x, y, s=area, marker=st["marker"], facecolor="none", edgecolor=st["color"],
                       lw=1.0, alpha=alpha, zorder=4)
            xy[s] = (x, y, np.sqrt(area) / 2)
            pts.append((x, y))
        (hx, hy, hr), (wx, wy, wr) = xy["Harmattan"], xy["Wet"]
        ax.annotate("", xy=(wx, wy), xytext=(hx, hy), zorder=1,
                    arrowprops=dict(arrowstyle="-|>,head_length=0.45,head_width=0.22", color="#9CA3AF",
                                    lw=0.9, shrinkA=hr + 1, shrinkB=wr + 1, alpha=alpha))
        if label:
            ax.annotate(label, (hx, hy), xytext=(dx, dy), textcoords="offset points", ha=ha,
                        va="center", fontsize=7.8, color=MUTED if weak else INK)

    # Quadrant split at the medians of the plotted points (log-median on x),
    # so "upper right" means above-typical on both axes for this set of sensors.
    px, py = np.array(pts).T
    qx, qy = 10 ** np.median(np.log10(px)), np.median(py)
    ax.axvline(qx, color=MUTED, lw=0.7, ls=(0, (4, 3)), zorder=0)
    ax.axhline(qy, color=MUTED, lw=0.7, ls=(0, (4, 3)), zorder=0)
    corner = dict(fontsize=7, color=MUTED, style="italic")
    ax.text(0.985, 0.97, "high retention, high volume", transform=ax.transAxes, ha="right", va="top", **corner)
    ax.text(0.015, 0.97, "high retention, low volume", transform=ax.transAxes, ha="left", va="top", **corner)
    ax.text(0.985, 0.03, "low retention, high volume", transform=ax.transAxes, ha="right", va="bottom", **corner)
    ax.text(0.015, 0.03, "low retention, low volume", transform=ax.transAxes, ha="left", va="bottom", **corner)

    ax.set_xscale("log")
    ax.set_xlim(0.8, 5e6)
    ax.set_ylim(0, 108)
    ax.set_yticks([0, 20, 40, 60, 80, 100])
    ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(
        lambda v, _: f"{v:,.0f}" if v >= 1 else ""))
    ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.set_xlabel("Usable soundings (QC-passed, log scale)")
    ax.set_ylabel("QC retention (% of retrieved soundings passing)")
    ax.grid(color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)

    handles = [matplotlib.lines.Line2D([], [], ls="none", marker=st["marker"], ms=7,
                                       mfc=matplotlib.colors.to_rgba(st["color"], 0.3),
                                       mec=st["color"], mew=1.0, label=st["label"])
               for st in SEASON_STYLE.values()]
    handles.append(matplotlib.lines.Line2D([], [], color="#9CA3AF", lw=0.9, marker=">", ms=4,
                                           markevery=[1], label="Harmattan → wet shift"))
    # Bubble-size key in the empty low-volume/low-retention corner. Built first
    # and re-attached, because a later ax.legend() call replaces the current one.
    size_handles = [matplotlib.lines.Line2D([], [], ls="none", marker="o", ms=np.sqrt(bubble_area(n)),
                                            mfc="none", mec=MUTED, mew=0.8, label=f"{n:,}")
                    for n in (10, 1_000, 100_000, 1_000_000)]
    size_leg = ax.legend(handles=size_handles, title="Bubble area: retrieved (pre-QC) soundings",
                         title_fontsize=7, loc="lower left", bbox_to_anchor=(0.0, 0.07), ncol=4,
                         frameon=False, fontsize=7, handletextpad=0.5, columnspacing=1.2, borderpad=0.3)
    ax.add_artist(size_leg)
    ax.legend(handles=handles, loc="lower center", ncol=3, frameon=False, fontsize=8,
              bbox_to_anchor=(0.5, 1.01), handletextpad=0.4, columnspacing=1.6)

    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    fig.savefig(out_path, dpi=600, bbox_inches="tight")
    fig.savefig(os.path.splitext(out_path)[0] + ".pdf", bbox_inches="tight")
    plt.close(fig)
    print(f"\nSaved: {out_path} (+ .pdf)")
    print(f"  quadrant split: {qx:,.0f} usable soundings, {qy:.1f}% retention")
    for c, *_ in EV_PRODUCTS:
        print(f"  {c[0]:<8} {c[1]}: days H/W = {cis[c]['n_days']['Harmattan']}/{cis[c]['n_days']['Wet']}, "
              f"wet ratio 95% CI {cis[c][('Wet', 'ratio')].round(2)}")


def plot_seasonal_ratio(df: pd.DataFrame, days: dict, out_path: str):
    """Two-panel dot plot: (a) seasonal QC retention with the product's overall
    rate, (b) the internally normalized ratio on a log2 axis. Error bars are
    95% day-level bootstrap intervals. Superseded as Figure 3 by
    plot_efficiency_volume (2026-09-28); kept for the ratio view."""
    plt.rcParams.update({
        "font.family": "serif", "font.serif": ["Times New Roman", "DejaVu Serif"],
        "font.size": 8, "axes.linewidth": 0.6, "axes.edgecolor": INK,
        "xtick.major.width": 0.6, "ytick.major.width": 0.6,
        "xtick.major.size": 3, "ytick.major.size": 0, "xtick.color": INK, "ytick.color": INK,
        "axes.labelcolor": INK, "mathtext.default": "regular",
    })
    rows = [c for c in ROW_ORDER if ((df["product"] == c[0]) & (df["gas"] == c[1])).any()]
    cis = {c: bootstrap_ci(days[c]) for c in rows}
    # CH4 block on top, a gap, then CO2
    ypos, y = {}, 0.0
    for i, c in enumerate(rows):
        if i and c[1] != rows[i - 1][1]:
            y += 0.7
        ypos[c] = -y
        y += 1.0

    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.3), sharey=True,
                             gridspec_kw=dict(width_ratios=[1.15, 1], wspace=0.16))
    off = {"Harmattan": 0.14, "Wet": -0.14}
    for c in rows:
        sub = df[(df["product"] == c[0]) & (df["gas"] == c[1])].set_index("season")
        weak = cis[c]["n_days"]["Wet"] < 10  # GOSAT: 2-4 wet-season soundings
        alpha = 0.45 if weak else 1.0
        for ax, key, col in ((axes[0], "rate", "retention_rate"), (axes[1], "ratio", "normalized_ratio")):
            scale = 100.0 if key == "rate" else 1.0
            vals = [sub.loc[s, col] * scale for s in ("Harmattan", "Wet")]
            ax.plot(vals, [ypos[c] + off[s] for s in ("Harmattan", "Wet")],
                    color="#B8BEC6", lw=0.9, zorder=1, alpha=alpha)
            for s in ("Harmattan", "Wet"):
                st = SEASON_STYLE[s]
                lo, hi = cis[c][(s, key)] * scale
                v = sub.loc[s, col] * scale
                ax.errorbar(v, ypos[c] + off[s], xerr=[[v - lo], [hi - v]], fmt=st["marker"],
                            color=st["color"], ms=4.8, mec="white", mew=0.7, elinewidth=1.0,
                            capsize=0, zorder=3, alpha=alpha)
        overall = sub["overall_rate"].iloc[0] * 100
        axes[0].plot(overall, ypos[c], marker="|", ms=9, mew=1.2, color=INK, zorder=2, alpha=alpha)

    # y labels: product, gas and sample size in overpass days
    labels = []
    for c in rows:
        nd = cis[c]["n_days"]
        gas = c[1].replace("CH4", "CH$_4$").replace("CO2", "CO$_2$")
        labels.append(f"{c[0]} {gas}\n{nd['Harmattan'] + nd['Wet']:,} days")
    axes[0].set_yticks([ypos[c] for c in rows])
    axes[0].set_yticklabels(labels, fontsize=7.5, linespacing=1.1)
    for tick, c in zip(axes[0].get_yticklabels(), rows):
        if cis[c]["n_days"]["Wet"] < 10:
            tick.set_color(MUTED)

    ax = axes[0]
    ax.set_xlim(0, 104)
    ax.set_xticks([0, 20, 40, 60, 80, 100])
    ax.set_xlabel("QC retention (% of retrieved soundings passing)")
    ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:.0f}"))

    ax = axes[1]
    ax.set_xscale("log", base=2)
    ax.set_xlim(0.24, 2.1)
    ax.set_xticks([0.25, 0.5, 1, 2])
    ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}×"))
    ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    ax.axvline(1.0, color=INK, lw=0.7, zorder=0)
    ax.set_xlabel("Seasonal retention ÷ product's overall retention (log scale)")

    for ax, tag in zip(axes, "ab"):
        ax.grid(axis="x", color=GRID, lw=0.6)
        ax.set_axisbelow(True)
        for sp in ("top", "right", "left"):
            ax.spines[sp].set_visible(False)
        ax.text(0.0, 1.02, f"({tag})", transform=ax.transAxes, fontsize=9, fontweight="bold",
                ha="left", va="bottom")
    axes[0].set_ylim(min(ypos.values()) - 0.6, 0.6)

    handles = [matplotlib.lines.Line2D([], [], ls="none", marker=st["marker"], color=st["color"],
                                       mec="white", mew=0.7, ms=5.5, label=st["label"])
               for st in SEASON_STYLE.values()]
    handles.append(matplotlib.lines.Line2D([], [], ls="none", marker="|", ms=8, mew=1.2, color=INK,
                                           label="All-season retention"))
    fig.legend(handles=handles, loc="upper center", ncol=3, frameon=False, fontsize=8,
               bbox_to_anchor=(0.55, 1.03), handletextpad=0.3, columnspacing=1.6)

    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    fig.savefig(out_path, dpi=600, bbox_inches="tight")
    fig.savefig(os.path.splitext(out_path)[0] + ".pdf", bbox_inches="tight")
    plt.close(fig)
    print(f"\nSaved: {out_path} (+ .pdf)")
    for c in rows:
        print(f"  {c[0]:<8} {c[1]}: days H/W = {cis[c]['n_days']['Harmattan']}/{cis[c]['n_days']['Wet']}, "
              f"wet ratio 95% CI {cis[c][('Wet', 'ratio')].round(2)}")


# One row per distinct product (GOSAT-2 CO2/CH4 are the same soundings; GOSAT
# CO2/CH4 are both all-pass), as (key, label). Sorted by effect size at plot time.
FIG3_ROWS = [
    (("TROPOMI", "CH4"), "TROPOMI CH$_4$"),
    (("OCO-2", "CO2"), "OCO-2 CO$_2$"),
    (("OCO-3", "CO2"), "OCO-3 CO$_2$"),
    (("GOSAT-2", "CO2"), "GOSAT-2 CO$_2$ = CH$_4$"),
    (("GOSAT", "CO2"), "GOSAT CO$_2$ & CH$_4$"),
]
MONTH_ORDER = [7, 8, 9, 10, 11, 12, 1, 2, 3, 4, 5, 6]  # Jul-Jun, so Harmattan is contiguous


def _k(n: int) -> str:
    return f"{n / 1000:.0f}k" if n >= 10_000 else f"{n / 1000:.1f}k" if n >= 1_000 else f"{n}"


def plot_fig3(df: pd.DataFrame, days: dict, out_path: str):
    """Figure 3. (a) Monthly retention relative to each product's own overall
    rate, one small panel per product, Harmattan months shaded. (b) Seasonal
    retention dumbbell with the all-season rate. (c) Wet / Harmattan retention
    ratio. Error bars are 95% day-level bootstrap intervals throughout.
    Styled per CLAUDE.md: sans-serif, light grid, direct labels instead of a
    legend, saved as SVG + 300 dpi PNG."""
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Inter", "Helvetica Neue", "Segoe UI", "Arial", "DejaVu Sans"],
        "svg.fonttype": "none",
        "font.size": 8, "axes.linewidth": 0.6, "axes.edgecolor": INK,
        "xtick.major.width": 0.6, "ytick.major.width": 0.6,
        "xtick.major.size": 3, "ytick.major.size": 3, "xtick.color": INK, "ytick.color": INK,
        "axes.labelcolor": INK, "mathtext.default": "regular",
    })
    idx = df.set_index(["product", "gas", "season"])
    cis = {c: bootstrap_ci(days[c]) for c, _ in FIG3_ROWS}
    point = {c: idx.loc[(*c, "Wet"), "retention_rate"] / idx.loc[(*c, "Harmattan"), "retention_rate"]
             for c, _ in FIG3_ROWS}
    weak = {c: cis[c]["n_days"]["Wet"] < 10 for c, _ in FIG3_ROWS}  # GOSAT: 2-4 wet-season soundings
    rows = sorted(FIG3_ROWS, key=lambda r: (weak[r[0]], point[r[0]]))

    grid = "#E2E8F0"
    ref = dict(color=grid, lw=1.6, zorder=0)  # 1x reference: the "zero line" of a ratio axis
    note = dict(fontsize=6.5, color=MUTED)
    fig = plt.figure(figsize=(7.2, 5.4))
    outer = fig.add_gridspec(2, 1, height_ratios=[1.1, 1.3], hspace=0.34)
    top = outer[0].subgridspec(1, 4, wspace=0.08)
    bottom = outer[1].subgridspec(1, 2, width_ratios=[1.15, 1], wspace=0.06)

    # (a) monthly profiles, GOSAT omitted (no wet-season sample to profile)
    monthly_rows = [r for r in rows if not weak[r[0]]]
    xpos = {m: i for i, m in enumerate(MONTH_ORDER)}
    axes_a = [fig.add_subplot(top[0, i]) for i in range(len(monthly_rows))]
    for i, (ax, (c, label)) in enumerate(zip(axes_a, monthly_rows)):
        if i:
            ax.sharey(axes_a[0])
            ax.tick_params(labelleft=False)
        mr = monthly_retention(days[c])
        mr["x"] = mr["month"].map(xpos)
        mr = mr.sort_values("x")
        ax.axvspan(xpos[11] - 0.5, xpos[3] + 0.5, color=SEASON_STYLE["Harmattan"]["color"], alpha=0.10, lw=0)
        ax.axhline(1.0, **ref)
        ax.plot(mr["x"], mr["ratio"], color="#9CA3AF", lw=0.9, zorder=1)
        # direct labels on each profile's peak and trough (well-sampled months only)
        # pinned to the panel's top/bottom edge above/below the month, on a white chip
        solid = mr[mr["n_days"] >= 10]
        xa = matplotlib.transforms.blended_transform_factory(ax.transData, ax.transAxes)
        for r, ya, va in ((solid.loc[solid["ratio"].idxmax()], 0.985, "top"),
                          (solid.loc[solid["ratio"].idxmin()], 0.015, "bottom")):
            x = r["x"]
            ax.text(x - 0.4 if x <= 1 else x + 0.4 if x >= 10 else x, ya,
                    f"{pd.Timestamp(2000, int(r['month']), 1):%b} {r['ratio']:.2g}×", transform=xa,
                    ha="left" if x <= 1 else "right" if x >= 10 else "center", va=va, zorder=5,
                    bbox=dict(fc="white", ec="none", pad=0.6), **note)
        if (mr["n_days"] < 10).any():
            ax.text(1.0, -0.15, "open markers: <10 overpass days", transform=ax.transAxes,
                    ha="right", va="top", **note)
        for _, r in mr.iterrows():
            st = SEASON_STYLE[season_of(int(r["month"]))]
            thin = r["n_days"] < 10
            ax.errorbar(r["x"], r["ratio"], yerr=[[r["ratio"] - r["lo"]], [r["hi"] - r["ratio"]]],
                        fmt="none", ecolor=st["color"], elinewidth=0.8, alpha=0.8, zorder=2)
            ax.plot(r["x"], r["ratio"], marker=st["marker"], ms=4.2, ls="none", zorder=3,
                    mfc="white" if thin else st["color"], mec=st["color"] if thin else "white",
                    mew=0.8)
        ax.set_title(label, fontsize=8, pad=3)
        ax.set_xlim(-0.6, 11.6)
        ax.set_xticks(range(12))
        ax.set_xticklabels(["JASONDJFMAMJ"[k] for k in range(12)], fontsize=6.5)
        ax.tick_params(axis="x", length=0)
        ax.grid(axis="y", color=grid, lw=0.6)
        ax.set_axisbelow(True)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
    a0 = axes_a[0]
    a0.set_yscale("log", base=2)
    a0.set_ylim(0.014, 4.5)  # headroom for the edge-pinned peak/trough labels
    a0.set_yticks([0.03125, 0.0625, 0.125, 0.25, 0.5, 1, 2])
    a0.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(
        lambda v, _: f"{v:g}×" if v >= 0.5 else f"1/{1 / v:.0f}×"))
    a0.yaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    a0.set_ylabel("Monthly retention ÷\nproduct's overall retention")
    a0.text((xpos[11] + xpos[3]) / 2, 0.015, "Harmattan", transform=a0.get_xaxis_transform(),
            ha="center", va="bottom", fontsize=6.5, color=SEASON_STYLE["Harmattan"]["color"])

    # (b) and (c) share product rows
    ax_b = fig.add_subplot(bottom[0, 0])
    ax_c = fig.add_subplot(bottom[0, 1], sharey=ax_b)
    ypos = {c: -i for i, (c, _) in enumerate(rows)}
    off = {"Harmattan": 0.14, "Wet": -0.14}
    for c, _ in rows:
        alpha = 0.45 if weak[c] else 1.0
        vals = [idx.loc[(*c, s), "retention_rate"] * 100 for s in ("Harmattan", "Wet")]
        ax_b.plot(vals, [ypos[c] + off[s] for s in ("Harmattan", "Wet")],
                  color="#B8BEC6", lw=0.9, zorder=1, alpha=alpha)
        for s, v in zip(("Harmattan", "Wet"), vals):
            st = SEASON_STYLE[s]
            lo, hi = cis[c][(s, "rate")] * 100
            ax_b.errorbar(v, ypos[c] + off[s], xerr=[[v - lo], [hi - v]], fmt=st["marker"],
                          color=st["color"], ms=4.8, mec="white", mew=0.7, elinewidth=1.0,
                          capsize=0, zorder=3, alpha=alpha)
        ax_b.plot(idx.loc[(*c, "Wet"), "overall_rate"] * 100, ypos[c], marker="|", ms=9, mew=1.2,
                  color=INK, zorder=2, alpha=alpha)

        lo, hi = cis[c]["wet_over_harm"]
        v = point[c]
        ax_c.errorbar(v, ypos[c], xerr=[[v - lo], [hi - v]], fmt="D", color=INK, ms=4.2,
                      mec="white", mew=0.7, elinewidth=1.0, capsize=0, zorder=3, alpha=alpha)
        ax_c.annotate(f"{v:.2f}×", (hi if not weak[c] else v, ypos[c]), xytext=(5, 0),
                      textcoords="offset points", va="center", fontsize=7,
                      color=MUTED if weak[c] else INK)

    labels = []
    for c, label in rows:
        h, w = (int(idx.loc[(*c, s), "passed"]) for s in ("Harmattan", "Wet"))
        suffix = " · pre-screened" if weak[c] else ""
        labels.append(f"{label}\n{_k(h)} → {_k(w)} usable{suffix}")
    ax_b.set_yticks([ypos[c] for c, _ in rows])
    ax_b.set_yticklabels(labels, fontsize=7.2, linespacing=1.15)
    for tick, (c, _) in zip(ax_b.get_yticklabels(), rows):
        if weak[c]:
            tick.set_color(MUTED)
    ax_b.tick_params(axis="y", length=0)
    ax_c.tick_params(axis="y", length=0, labelleft=False)
    ax_b.set_ylim(min(ypos.values()) - 0.55, 0.55)

    ax_b.set_xlim(0, 104)
    ax_b.set_xticks([0, 20, 40, 60, 80, 100])
    ax_b.set_xlabel("QC retention (% of retrieved soundings passing)")

    ax_c.set_xscale("log", base=2)
    ax_c.set_xlim(0.2, 1.7)
    ax_c.set_xticks([0.25, 0.5, 1])
    ax_c.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}×"))
    ax_c.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    ax_c.axvline(1.0, **ref)
    ax_c.set_xlabel("Wet-season ÷ Harmattan retention (log scale)")

    # direct labels on the top row replace a legend
    c0 = rows[0][0]
    for s, xy_off, ha, va in (("Harmattan", (12, 0), "left", "center"), ("Wet", (0, -7), "center", "top")):
        st = SEASON_STYLE[s]
        ax_b.annotate(st["label"], (idx.loc[(*c0, s), "retention_rate"] * 100, ypos[c0] + off[s]),
                      xytext=xy_off, textcoords="offset points",
                      ha=ha, va=va, fontsize=7, color=st["color"])
    ax_b.annotate("all-season", (idx.loc[(*c0, "Wet"), "overall_rate"] * 100, ypos[c0]),
                  xytext=(0, -9), textcoords="offset points", ha="center", va="top", **note)

    for ax in (ax_b, ax_c):
        ax.grid(axis="x", color=grid, lw=0.6)
        ax.set_axisbelow(True)
        for sp in ("top", "right", "left"):
            ax.spines[sp].set_visible(False)
    for ax, tag in ((a0, "a"), (ax_b, "b"), (ax_c, "c")):
        ax.text(0.0, 1.0, f"({tag})", transform=ax.transAxes, fontsize=9, fontweight="bold",
                ha="right" if tag == "a" else "left", va="bottom")
    a0.texts[-1].set_position((-0.02, 1.06))

    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    fig.savefig(os.path.splitext(out_path)[0] + ".svg", bbox_inches="tight")
    plt.close(fig)
    print(f"\nSaved: {out_path} (+ .svg)")
    for c, _ in rows:
        print(f"  {c[0]:<8} {c[1]}: wet/Harmattan = {point[c]:.2f}x, 95% CI {cis[c]['wet_over_harm'].round(2)}")
    for c, _ in monthly_rows:
        mr = monthly_retention(days[c])
        print(f"  {c[0]:<8} monthly ratio: " + " ".join(
            f"{int(r.month)}:{r.ratio:.2f}({int(r.n_days)}d)" for r in mr.itertuples()))


if __name__ == "__main__":
    result = compute_seasonal_retention(DATA_DIR)
    print_table(result)
    plot_fig3(result, daily_counts(DATA_DIR), os.path.join(FIG_DIR, "fig3_seasonal_retention.png"))
