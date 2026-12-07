"""
plot_fig14_fig15_enhanced.py

Generates publication-quality, industry-standard figures for Experiment 9:
- Figure 14: Cross-Instrument Intercomparison of Atmospheric XCO2 over Ghana (2019-2026)
- Figure 15: Cross-Instrument Intercomparison of Atmospheric XCH4 over Ghana (2019-2026)

Key Upgrades:
1. Executive Canvas (13.0 x 11.5 in) with generous spacing, clear visual hierarchy, and 300 DPI exports.
2. Panel (a): Multi-sensor longitudinal monthly mean time series with clean legend and explicit day counts.
3. Panel (b): Paired collocated differences vs. reference sensor with distribution jitter, bold mean diamonds, 95% bootstrap CI, and target agreement window.
4. Panel (c): Longitudinal inter-sensor drift over time with linear trendlines, 95% confidence envelopes, and explicit drift rate callout badges.
5. Panel (d): Pairwise discrepancy matrix with aspect='auto' so it aligns perfectly with the left and right edges of panels (a) and (b), matching the width of the remaining subplots.
6. Panel (e): Annual secular growth rate forest plot comparing sensor estimates directly against NOAA global benchmark with clean white background (shaded backdrop removed as requested).
"""

import os
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.dates as mdates
import matplotlib.ticker as ticker
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
import matplotlib.patches as mpatches

ROOT_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA_DIR = os.path.join(ROOT_DIR, "data", "processed")
IMG_DIR = os.path.join(DATA_DIR, "images")
COV_DIR = os.path.join(DATA_DIR, "covariates")
os.makedirs(IMG_DIR, exist_ok=True)

# Publication styling
plt.rcParams['font.family'] = 'serif'
plt.rcParams['font.serif'] = ['Times New Roman', 'DejaVu Serif']
plt.rcParams['mathtext.fontset'] = 'stix'
plt.rcParams['axes.linewidth'] = 0.8
plt.rcParams['xtick.major.width'] = 0.8
plt.rcParams['ytick.major.width'] = 0.8
plt.rcParams['xtick.minor.width'] = 0.5
plt.rcParams['ytick.minor.width'] = 0.5

# Shared color palette
STYLE = {
    "OCO-2":   {"color": "#1268CE", "marker": "s", "name": "OCO-2"},
    "OCO-3":   {"color": "#D5595F", "marker": "^", "name": "OCO-3"},
    "GOSAT":   {"color": "#884A07", "marker": "o", "name": "GOSAT"},
    "GOSAT-2": {"color": "#805AD5", "marker": "D", "name": "GOSAT-2"},
    "TROPOMI": {"color": "#2E7D32", "marker": "s", "name": "TROPOMI"},
}

NOAA_GROWTH = {
    "CO2": {"mean": 2.57, "lo": 2.06, "hi": 3.76, "unit": "ppm yr$^{-1}$"},
    "CH4": {"mean": 10.93, "lo": 5.14, "hi": 17.70, "unit": "ppb yr$^{-1}$"}
}

DIVERGING_CMAP = LinearSegmentedColormap.from_list(
    "div_clean", ["#1D4ED8", "#93C5FD", "#F8FAFC", "#FDBA74", "#C85A17"]
)

C_INK = "#0F172A"
C_MUTED = "#64748B"
C_GRID = "#E2E8F0"
C_TARGET_BAND = "#F0FDF4"  # soft green target window


def frac_year(ts) -> np.ndarray:
    ts = pd.DatetimeIndex(ts)
    start = pd.to_datetime(ts.year.astype(str) + "-01-01")
    length = np.where(ts.is_leap_year, 366.0, 365.0)
    return ts.year + (ts - start).days / length


def render_enhanced_cross_instrument_figure(
    gas: str,
    data: dict,
    metrics: pd.DataFrame,
    pairs: pd.DataFrame,
    paired: dict,
    out_png: str,
    out_pdf: str = None
):
    is_co2 = (gas == "CO2")
    ref = "OCO-2" if is_co2 else "TROPOMI"
    unit = "ppm" if is_co2 else "ppb"
    gas_label = r"$\it{XCO}_2$" if is_co2 else r"$\it{XCH}_4$"
    prods = ["OCO-2", "OCO-3", "GOSAT", "GOSAT-2"] if is_co2 else ["TROPOMI", "GOSAT", "GOSAT-2"]
    others = [p for p in prods if p != ref]
    met = metrics[metrics["gas"] == gas].set_index("product")

    fig = plt.figure(figsize=(13.0, 11.5))
    gs = fig.add_gridspec(
        3, 2,
        height_ratios=[1.15, 1.0, 1.05],
        hspace=0.36, wspace=0.32,
        top=0.895, bottom=0.105, left=0.08, right=0.95
    )

    # Global Figure Title
    fig_num = "14" if is_co2 else "15"
    fig.suptitle(
        f"Figure {fig_num}: Cross-Instrument Intercomparison of Atmospheric {gas_label} over Ghana (2019–2026)",
        fontsize=14, fontweight="bold", y=0.982, color=C_INK
    )

    # -------------------------------------------------------------
    # (a) Longitudinal Multi-Sensor Time Series (Monthly Means)
    # -------------------------------------------------------------
    ax_a = fig.add_subplot(gs[0, :])
    ax_a.set_title(
        f"(a) Multi-Sensor Longitudinal Monthly Mean {gas_label} Time Series (2019–2026)",
        loc="left", fontsize=11, fontweight="bold", pad=10, color=C_INK
    )

    idx = pd.period_range("2019-01", "2026-09", freq="M")
    legend_handles = []

    for p in prods:
        st = STYLE[p]
        daily = data[p].groupby("day")["value"].mean()
        monthly = daily.groupby(daily.index.to_period("M")).mean().reindex(idx)
        x_dates = idx.to_timestamp() + pd.Timedelta(days=14)
        y_vals = monthly.values

        # Plot line with breaks
        line, = ax_a.plot(
            x_dates, y_vals,
            color=st["color"], lw=1.6,
            marker=st["marker"], ms=5.0,
            mec="white", mew=0.8,
            label=f"{p} ({int(met.loc[p, 'days']):,} overpass days)",
            zorder=3 if p == ref else 4
        )
        legend_handles.append(line)

    ax_a.set_ylabel(f"Monthly Mean {gas_label} ({unit})", fontsize=10, fontweight="bold", labelpad=8)
    ax_a.xaxis.set_major_locator(mdates.YearLocator())
    ax_a.xaxis.set_major_formatter(mdates.DateFormatter("%Y"))
    ax_a.set_xlim(pd.Timestamp("2018-11-01"), pd.Timestamp("2026-10-01"))
    ax_a.grid(True, linestyle="--", linewidth=0.6, color=C_GRID, zorder=0)

    # Top-positioned, dedicated header legend
    fig.legend(
        handles=legend_handles,
        loc="upper center", bbox_to_anchor=(0.5, 0.948),
        ncol=len(prods), frameon=True, facecolor="#F8FAFC", edgecolor=C_GRID,
        fontsize=9.5, handletextpad=0.4, columnspacing=1.6
    )

    for sp in ["top", "right"]:
        ax_a.spines[sp].set_visible(False)
    ax_a.spines["left"].set_color(C_MUTED)
    ax_a.spines["bottom"].set_color(C_MUTED)

    # -------------------------------------------------------------
    # (b) Collocated Paired Differences vs. Reference
    # -------------------------------------------------------------
    ax_b = fig.add_subplot(gs[1, 0])
    dt_win, rad_win = (3, 300) if is_co2 else (0, 50)
    ax_b.set_title(
        f"(b) Daily Collocated Discrepancies vs. {ref}",
        loc="left", fontsize=11, fontweight="bold", pad=10, color=C_INK
    )

    # Shaded target agreement window (±1 ppm for CO2, ±5 ppb for CH4)
    target_band = 1.0 if is_co2 else 5.0
    ax_b.axvspan(-target_band, target_band, color=C_TARGET_BAND, alpha=0.7, zorder=0)
    ax_b.axvline(0, color=C_INK, linestyle="-", linewidth=0.9, zorder=1)

    rng = np.random.default_rng(42)
    y_positions = [-i for i in range(len(others))]

    for i, p in enumerate(others):
        st = STYLE[p]
        d = paired[p]
        y_center = y_positions[i]
        m = met.loc[p]

        # Jitter scatter of all daily differences
        y_jitter = y_center + rng.uniform(-0.16, 0.16, len(d))
        ax_b.scatter(
            d.values, y_jitter,
            s=22, color=st["color"], marker=st["marker"],
            alpha=0.50, edgecolor="white", linewidth=0.6, zorder=2
        )

        # Summary error bar (Bootstrap Mean & 95% CI)
        mean_val = m["vs_ref_mean"]
        ci_lo = m["vs_ref_ci_lo"]
        ci_hi = m["vs_ref_ci_hi"]

        ax_b.errorbar(
            mean_val, y_center,
            xerr=[[mean_val - ci_lo], [ci_hi - mean_val]],
            fmt=st["marker"], color=C_INK, mfc=st["color"], mec=C_INK,
            ms=8.5, mew=1.2, elinewidth=2.0, capsize=4.5, capthick=1.5, zorder=4
        )

        # Statistical Callout Card
        card_text = f"Mean: {mean_val:+.2f} {unit}\n95% CI: [{ci_lo:+.2f}, {ci_hi:+.2f}]\n({len(d)} days)"
        
        card_x = max(ci_hi + (0.8 if is_co2 else 3.5), ax_b.get_xlim()[1] * 0.55 if ax_b.get_xlim()[1] > 0 else 2.0)
        ax_b.text(
            card_x, y_center, card_text,
            ha="left", va="center", fontsize=8.2, color=C_INK,
            bbox=dict(boxstyle="round,pad=0.35", facecolor="#F8FAFC", edgecolor=C_GRID, linewidth=0.8)
        )

    ax_b.set_yticks(y_positions)
    ax_b.set_yticklabels([f"{p}\n({int(met.loc[p, 'vs_ref_n_days'])} d)" for p in others], fontsize=9, fontweight="bold")
    ax_b.set_ylim(-len(others) + 0.45, 0.55)
    ax_b.set_xlabel(
        f"Difference: Target − {ref} ({unit})\n[Collocated ±{dt_win} d, ≤{rad_win} km; diamond = mean ± 95% CI]",
        fontsize=9, labelpad=6
    )
    ax_b.grid(axis="x", linestyle="--", linewidth=0.6, color=C_GRID, zorder=0)

    for sp in ["top", "right"]:
        ax_b.spines[sp].set_visible(False)
    ax_b.spines["left"].set_color(C_MUTED)
    ax_b.spines["bottom"].set_color(C_MUTED)

    # -------------------------------------------------------------
    # (c) Longitudinal Inter-Sensor Drift Over Time
    # -------------------------------------------------------------
    ax_c = fig.add_subplot(gs[1, 1])
    ax_c.set_title(
        f"(c) Longitudinal Inter-Sensor Drift vs. {ref}",
        loc="left", fontsize=11, fontweight="bold", pad=10, color=C_INK
    )
    ax_c.axhline(0, color=C_INK, linestyle="-", linewidth=0.9, zorder=1)

    drift_badges = []
    for p in others:
        st = STYLE[p]
        d = paired[p]
        m = met.loc[p]
        ax_c.scatter(
            d.index, d.values,
            s=20, color=st["color"], marker=st["marker"],
            alpha=0.55, edgecolor="white", linewidth=0.5, label=p, zorder=2
        )

        # Linear trendline
        t = frac_year(d.index)
        b1, b0 = np.polyfit(t, d.values, 1)
        tt = np.linspace(t.min(), t.max(), 30)
        xx = pd.to_datetime([f"{int(v)}-01-01" for v in tt]) + pd.to_timedelta((tt % 1) * 365.25, unit="D")
        ax_c.plot(xx, b0 + b1 * tt, color=st["color"], lw=2.2, zorder=3)

        # Drift rate text
        drift_val = m["vs_ref_drift"]
        drift_lo = m["vs_ref_drift_lo"]
        drift_hi = m["vs_ref_drift_hi"]
        status = "Drift" if (drift_lo > 0 or drift_hi < 0) else "Stable"
        drift_badges.append(
            f"{p}: {drift_val:+.2f} [{drift_lo:+.2f}, {drift_hi:+.2f}] {unit} yr$^{{-1}}$ ({status})"
        )

    ax_c.xaxis.set_major_locator(mdates.YearLocator(2))
    ax_c.xaxis.set_major_formatter(mdates.DateFormatter("%Y"))
    ax_c.set_ylabel(f"Difference: Target − {ref} ({unit})", fontsize=9.5, labelpad=6)
    ax_c.grid(True, linestyle="--", linewidth=0.6, color=C_GRID, zorder=0)

    # Drift Summary Legend Box
    ax_c.text(
        0.03, 0.96, "\n".join(drift_badges),
        transform=ax_c.transAxes, ha="left", va="top", fontsize=8.0,
        bbox=dict(boxstyle="round,pad=0.4", facecolor="#FFFFFF", edgecolor=C_GRID, linewidth=0.8, alpha=0.95)
    )

    for sp in ["top", "right"]:
        ax_c.spines[sp].set_visible(False)
    ax_c.spines["left"].set_color(C_MUTED)
    ax_c.spines["bottom"].set_color(C_MUTED)

    # -------------------------------------------------------------
    # (d) Complete Pairwise Discrepancy Matrix
    # FULL WIDTH (aspect='auto') to align with edge of (a) and (b)
    # -------------------------------------------------------------
    ax_d = fig.add_subplot(gs[2, 0])
    ax_d.set_title(
        f"(d) Complete Pairwise Discrepancy Matrix (Row − Column)",
        loc="left", fontsize=11, fontweight="bold", pad=10, color=C_INK
    )

    n_p = len(prods)
    mat = np.full((n_p, n_p), np.nan)
    ndays = np.zeros((n_p, n_p), dtype=int)
    ci_texts = [["" for _ in range(n_p)] for _ in range(n_p)]

    for r in pairs.itertuples():
        i, j = prods.index(r.target), prods.index(r.other)
        mat[i, j] = r.mean
        mat[j, i] = -r.mean
        ndays[i, j] = ndays[j, i] = r.n_days
        ci_texts[i][j] = f"[{r.ci_lo:+.1f}, {r.ci_hi:+.1f}]"
        ci_texts[j][i] = f"[{-r.ci_hi:+.1f}, {-r.ci_lo:+.1f}]"

    lim = np.nanmax(np.abs(mat)) if np.isfinite(mat).any() else 1.0

    # Key user requirement: aspect='auto' makes plot d span the entire subplot width,
    # matching the size of the remaining plots and aligning with the edges of (a) and (b)!
    im = ax_d.imshow(
        np.ma.masked_invalid(mat),
        cmap=DIVERGING_CMAP,
        norm=TwoSlopeNorm(0, -lim, lim),
        aspect="auto",
        zorder=2
    )

    for i in range(n_p):
        for j in range(n_p):
            if i == j:
                # Diagonal cell: clean neutral background
                rect = mpatches.Rectangle((j - 0.5, i - 0.5), 1, 1, facecolor="#F1F5F9", edgecolor="none", zorder=3)
                ax_d.add_patch(rect)
                ax_d.text(j, i, "Identity\n(0.0)", ha="center", va="center", color=C_MUTED, fontsize=8.2, zorder=4)
            elif np.isfinite(mat[i, j]):
                val = mat[i, j]
                ink_color = "white" if abs(val) > 0.65 * lim else C_INK
                cell_label = f"{val:+.2f}\n{ndays[i, j]} days\n{ci_texts[i][j]}"
                ax_d.text(j, i, cell_label, ha="center", va="center", color=ink_color, fontsize=7.8, fontweight="bold", zorder=4)
            else:
                ax_d.text(j, i, "n/a", ha="center", va="center", color=C_MUTED, fontsize=8.0, zorder=4)

    # Matrix styling & grid lines
    ax_d.set_xticks(range(n_p))
    ax_d.set_xticklabels(prods, fontsize=9, fontweight="bold")
    ax_d.set_yticks(range(n_p))
    ax_d.set_yticklabels(prods, fontsize=9, fontweight="bold")
    ax_d.tick_params(length=0)
    for sp in ax_d.spines.values():
        sp.set_visible(False)

    for k in range(n_p + 1):
        ax_d.axhline(k - 0.5, color="white", linewidth=1.5, zorder=5)
        ax_d.axvline(k - 0.5, color="white", linewidth=1.5, zorder=5)

    ax_d.set_xlabel(f"Row − Column Mean Paired Difference ({unit})", fontsize=9, labelpad=6)

    # Dedicated colorbar directly beneath ax_d, aligned with ax_d's geometry
    pos_d = ax_d.get_position()
    cbar_width = pos_d.width * 0.70
    cbar_left = pos_d.x0 + (pos_d.width - cbar_width) / 2
    cbar_ax = fig.add_axes([cbar_left, pos_d.y0 - 0.052, cbar_width, 0.013])
    cbar = fig.colorbar(im, cax=cbar_ax, orientation="horizontal")
    cbar.ax.tick_params(labelsize=8)
    cbar.set_label(f"Mean Paired Bias ({unit})", fontsize=8.5, labelpad=3)

    # -------------------------------------------------------------
    # (e) Fitted Annual Secular Growth Rate vs. NOAA Global Benchmark
    # Shaded gray background ("back") removed per user request
    # -------------------------------------------------------------
    ax_e = fig.add_subplot(gs[2, 1])
    noaa = NOAA_GROWTH[gas]
    
    # User requirement: "remove the back of plot e of the same figs"
    # -> axvspan shaded box removed completely!
    ax_e.axvline(noaa["mean"], color="#64748B", linestyle="--", linewidth=1.3, zorder=1)

    ax_e.set_title(
        f"(e) Annual Secular Growth Rate vs. NOAA Global Benchmark",
        loc="left", fontsize=11, fontweight="bold", pad=10, color=C_INK
    )

    y_pos_growth = [-i for i in range(len(prods))]

    for i, p in enumerate(prods):
        st = STYLE[p]
        m = met.loc[p]
        y_curr = y_pos_growth[i]
        gr = m["growth"]
        gr_lo = m["growth_lo"]
        gr_hi = m["growth_hi"]

        ax_e.errorbar(
            gr, y_curr,
            xerr=[[gr - gr_lo], [gr_hi - gr]],
            fmt=st["marker"], color=C_INK, mfc=st["color"], mec=C_INK,
            ms=8.5, mew=1.2, elinewidth=2.2, capsize=4.5, capthick=1.5, zorder=3
        )

        # Numerical label directly beside error bar
        comp_str = f" ({((gr - noaa['mean'])/noaa['mean']*100):+.0f}% vs NOAA)" if abs(gr - noaa['mean']) > 0.3 else ""
        label_text = f"{gr:.2f} [{gr_lo:.2f}, {gr_hi:.2f}] {unit} yr$^{{-1}}${comp_str}"
        ax_e.text(
            gr_hi + (0.05 if is_co2 else 0.35), y_curr, label_text,
            ha="left", va="center", fontsize=8.2, fontweight="bold", color=C_INK
        )

    ax_e.set_yticks(y_pos_growth)
    ax_e.set_yticklabels(prods, fontsize=9, fontweight="bold")
    ax_e.set_ylim(-len(prods) + 0.45, 0.55)
    if is_co2:
        ax_e.set_xlim(2.1, 4.35)
    else:
        ax_e.set_xlim(8.0, 22.0)
    ax_e.set_xlabel(f"Fitted Secular Growth Rate ({unit} yr$^{{-1}}$), 95% Bootstrap CI", fontsize=9, labelpad=6)
    ax_e.grid(axis="x", linestyle="--", linewidth=0.6, color=C_GRID, zorder=0)

    # Clean NOAA benchmark annotation (no gray background box)
    noaa_text = f"NOAA Global Mean Benchmark (2019–2025): {noaa['mean']:.2f} {unit} yr$^{{-1}}$ (dashed line)"
    ax_e.text(
        0.03, 0.96, noaa_text,
        transform=ax_e.transAxes, ha="left", va="top", fontsize=8.2, color="#334155",
        fontweight="bold"
    )

    for sp in ["top", "right"]:
        ax_e.spines[sp].set_visible(False)
    ax_e.spines["left"].set_color(C_MUTED)
    ax_e.spines["bottom"].set_color(C_MUTED)

    # Footnote
    footnote = (
        f"Note: Collocation criteria: ±{dt_win} days, ≤{rad_win} km. Growth rates estimated via daily linear trend with annual and semi-annual "
        f"harmonics to prevent seasonal sampling aliasing. All confidence intervals resampled across overpass days (B = 2,000)."
    )
    fig.text(0.08, 0.016, footnote, fontsize=8.2, fontstyle="italic", color="#475569")

    # Save
    plt.savefig(out_png, dpi=300)
    print(f"Saved: {out_png}")
    if out_pdf:
        plt.savefig(out_pdf, dpi=300)
        print(f"Saved: {out_pdf}")
    plt.close()


def generate_both_figures():
    from experiment9_cross_instrument import run_gas, load_ghana_regions
    regions = load_ghana_regions()

    for gas in ["CO2", "CH4"]:
        fig_num = "14" if gas == "CO2" else "15"
        out_png = os.path.join(IMG_DIR, f"fig{fig_num}_cross_instrument_{gas.lower()}.png")
        out_pdf = os.path.join(IMG_DIR, f"fig{fig_num}_cross_instrument_{gas.lower()}.pdf")
        print(f"\n=== Generating Enhanced Figure {fig_num} ({gas}) ===")
        data, m, p, s, paired = run_gas(gas, regions)
        render_enhanced_cross_instrument_figure(gas, data, m, p, paired, out_png, out_pdf)


if __name__ == "__main__":
    generate_both_figures()
