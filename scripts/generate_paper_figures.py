"""
generate_paper_figures.py

Generates the complete suite of publication-quality figures for the Ghana GHG paper,
all in the shared figstyle (CLAUDE.md), saved to figures/ as 300 dpi PNG + SVG:
1. Seven individual product figures, figures/*_coverage.png
   - Continuous chronological timeline (2019-2026)
   - Dual-panel layout (Counts + QC pass rate %)
2. Figure 1: Multi-Sensor Temporal Availability & Coverage Overview
   (figures/fig1_temporal_coverage_overview.png)
3. Figure 2: Spatial Sampling Geometry and Sounding Distribution over Ghana
   (figures/fig2_spatial_sounding_distribution.png)
"""

import os
import sys
import glob
import pandas as pd
import numpy as np
import shapefile
from shapely.geometry import shape
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.dates as mdates

# Ensure project root is in python path
ROOT_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if ROOT_DIR not in sys.path:
    sys.path.insert(0, ROOT_DIR)

from ghg_pipeline import load_ghana_boundary, plot_coverage
from figstyle import apply_style, place_legend, save_figure, FIG_DIR

REGIONS_SHP = os.path.join(ROOT_DIR, "data", "gadm41_GHA_shp", "gadm41_GHA_1.shp")


def load_ghana_regions():
    """Read the 16 GADM v4.1 level-1 (admin-1) region polygons."""
    sf = shapefile.Reader(REGIONS_SHP)
    regions = []
    for sr in sf.shapeRecords():
        name = sr.record.as_dict()["NAME_1"]
        geom = shape(sr.shape.__geo_interface__)
        regions.append((name, geom))
    return regions

apply_style()


def generate_all_individual_figures(data_dir, img_dir):
    """Regenerate all 7 per-product coverage figures with publication quality."""
    print("\n--- Generating Individual Product Figures ---")
    parquet_files = sorted(glob.glob(os.path.join(data_dir, "*.parquet")))
    if not parquet_files:
        print(f"No parquet files found in {data_dir}!")
        return

    for fpath in parquet_files:
        base = os.path.splitext(os.path.basename(fpath))[0]
        out_png = os.path.join(img_dir, f"{base}_coverage.png")
        df = pd.read_parquet(fpath)
        product = df["product"].iloc[0]
        gas = df["gas"].iloc[0]
        print(f"Plotting {product} {gas} -> {out_png}")
        plot_coverage(df, product, gas, out_path=out_png)


def generate_figure1_overview(data_dir, img_dir):
    """Figure 1: Multi-Sensor Temporal Availability & Coverage Overview (2019-2026)."""
    print("\n--- Generating Figure 1: Temporal Coverage Overview ---")
    files = {
        ('CO2', 'OCO-2'): os.path.join(data_dir, 'OCO-2_CO2_ghana.parquet'),
        ('CO2', 'OCO-3'): os.path.join(data_dir, 'OCO-3_CO2_ghana.parquet'),
        ('CO2', 'GOSAT'): os.path.join(data_dir, 'GOSAT_CO2_ghana.parquet'),
        ('CO2', 'GOSAT-2'): os.path.join(data_dir, 'GOSAT-2_CO2_ghana.parquet'),
        ('CH4', 'TROPOMI'): os.path.join(data_dir, 'TROPOMI_CH4_ghana.parquet'),
        ('CH4', 'GOSAT'): os.path.join(data_dir, 'GOSAT_CH4_ghana.parquet'),
        ('CH4', 'GOSAT-2'): os.path.join(data_dir, 'GOSAT-2_CH4_ghana.parquet'),
    }

    full_idx = pd.date_range(start='2019-01-01', end='2026-09-01', freq='MS')
    co2_monthly = {}
    ch4_monthly = {}
    heatmap_data = []
    heatmap_labels = []

    for (gas, prod), fpath in files.items():
        if not os.path.exists(fpath):
            continue
        df = pd.read_parquet(fpath)
        df['dt'] = pd.to_datetime(df['time'])
        df['m'] = df['dt'].dt.to_period('M').dt.to_timestamp()
        passed_m = df[df['quality_pass']].groupby('m').size().reindex(full_idx, fill_value=0)

        label = f"{prod} ({gas})"
        heatmap_labels.append(label)
        heatmap_data.append(passed_m.values)

        if gas == 'CO2':
            co2_monthly[prod] = passed_m
        else:
            ch4_monthly[prod] = passed_m

    fig = plt.figure(figsize=(10.5, 9.2), dpi=300)
    gs = fig.add_gridspec(3, 1, height_ratios=[1.8, 1.8, 1.4], hspace=0.36)

    ax0 = fig.add_subplot(gs[0])
    ax1 = fig.add_subplot(gs[1], sharex=ax0)
    ax2 = fig.add_subplot(gs[2], sharex=ax0)

    # Sensor palette validated colorblind-safe across all pairs (dataviz
    # validate_palette.js --pairs all: CVD dE 8.0, normal-vision dE 16.3);
    # keep in sync with ghg_pipeline.py and experiment5_weather_drivers.py.
    colors_co2 = {'OCO-2': '#1268CE', 'OCO-3': '#D5595F', 'GOSAT': '#884A07', 'GOSAT-2': '#A681CB'}
    markers_co2 = {'OCO-2': 's', 'OCO-3': '^', 'GOSAT': 'o', 'GOSAT-2': 'D'}

    colors_ch4 = {'TROPOMI': '#388A12', 'GOSAT': '#884A07', 'GOSAT-2': '#A681CB'}
    markers_ch4 = {'TROPOMI': 's', 'GOSAT': 'o', 'GOSAT-2': 'D'}

    # Panels (a) CO2 and (b) CH4; framed legends placed clear of the lines below
    for ax, monthly, colors, markers in ((ax0, co2_monthly, colors_co2, markers_co2),
                                         (ax1, ch4_monthly, colors_ch4, markers_ch4)):
        for prod, s in monthly.items():
            non_zero = s[s > 0]
            ax.plot(non_zero.index, non_zero.values, label=f"{prod} (Total: {s.sum():,})",
                    color=colors[prod], marker=markers[prod], markersize=3.5, lw=1.3, alpha=0.95)
        ax.set_yscale('log')
        ax.set_ylabel('QC-Passed Soundings (log)', fontsize=10.5)
        ax.grid(True, which='major')
    ax0.set_ylim(0.3, 1e4)
    ax1.set_ylim(0.3, 3e5)
    ax0.set_title('(a) Atmospheric CO₂ Products', loc='left', fontsize=11, fontweight='bold', pad=8)
    ax1.set_title('(b) Atmospheric CH₄ Products', loc='left', fontsize=11, fontweight='bold', pad=8)

    # Panel (c): Heatmap matrix
    mat = np.array(heatmap_data)
    # Plot log10(N) itself (1 sounding -> 0) so the colorbar is true; months with no
    # QC-passed soundings are masked and drawn light grey, distinct from N = 1.
    log_mat = np.full(mat.shape, np.nan)
    np.log10(mat, out=log_mat, where=mat > 0)

    cmap = plt.get_cmap('YlGnBu').copy()
    cmap.set_bad('lightgrey')
    im = ax2.imshow(np.ma.masked_invalid(log_mat), aspect='auto', cmap=cmap, interpolation='nearest',
                    extent=[mdates.date2num(full_idx[0]), mdates.date2num(full_idx[-1]), -0.5, len(heatmap_labels)-0.5],
                    origin='lower')

    ax2.set_yticks(range(len(heatmap_labels)))
    ax2.set_yticklabels(heatmap_labels, fontsize=9.5)
    ax2.set_title('(c) Monthly Availability Matrix (log₁₀ soundings)', loc='left', fontsize=11, fontweight='bold', pad=8)

    ax2.xaxis_date()
    ax2.xaxis.set_major_locator(mdates.YearLocator())
    ax2.xaxis.set_major_formatter(mdates.DateFormatter('%Y'))
    ax2.xaxis.set_minor_locator(mdates.MonthLocator(bymonth=[4, 7, 10]))
    ax2.set_xlabel('Year', fontsize=11)

    for ax in (ax0, ax1, ax2):
        ax.tick_params(axis='both', which='major', labelsize=9.5)
        ax.set_xlim(pd.Timestamp('2018-11-01'), pd.Timestamp('2026-11-01'))

    cbar_ax = fig.add_axes([0.91, 0.09, 0.015, 0.17])
    cbar = fig.colorbar(im, cax=cbar_ax)
    cbar.set_label('log₁₀(N)', fontsize=9)
    cbar.ax.tick_params(labelsize=8)

    fig.subplots_adjust(left=0.12, right=0.89, top=0.96, bottom=0.07)  # no figure title: captioned in the paper
    for ax in (ax0, ax1):  # after layout, so the overlap check sees final positions
        place_legend(ax, ncol=2)
    save_figure(fig, "fig1_temporal_coverage_overview", out_dir=img_dir)


def generate_figure2_spatial(data_dir, img_dir):
    """Figure 2: Spatial Sampling Geometry of Quality-Filtered Satellite GHG Soundings
    over Ghana (2019-2026).
    3 columns by 2 rows grid with regional sectioning (16 GADM Level-1 regions):
      Row 0: (a) TROPOMI CH4, (b) OCO-2 CO2, (c) OCO-3 CO2
      Row 1: (d) GOSAT CO2 & CH4, (e) GOSAT-2 CO2 & CH4, [Empty 6th slot]
    """
    print("\n--- Generating Figure 2: Spatial Sounding Distribution Map (3x2 Grid with Regional Sectioning) ---")
    geom = load_ghana_boundary()
    regions = load_ghana_regions()
    minx, miny, maxx, maxy = geom.bounds
    pad = 0.35

    c_trop = '#1E8449'   # Emerald Green
    c_oco2 = '#1268CE'   # Blue
    c_oco3 = '#D5595F'   # Coral Red
    c_gos1 = '#884A07'   # Brown / Amber
    c_gos2 = '#8E44AD'   # Royal Purple

    def plot_base_map(ax):
        # 1. Fill country interior with very subtle off-white background
        gx, gy = geom.exterior.coords.xy
        ax.fill(gx, gy, color='#F8FAFC', zorder=1)

        # 2. Draw Lake Volta / interior water bodies
        for interior in geom.interiors:
            ix, iy = interior.coords.xy
            ax.fill(ix, iy, color='#E0F2FE', zorder=2)
            ax.plot(ix, iy, color='#0284C7', lw=0.6, linestyle=':', zorder=4)

        # 3. Draw internal regional sectioning borders (GADM level-1)
        for name, rgeom in regions:
            polys = [rgeom] if rgeom.geom_type == 'Polygon' else list(rgeom.geoms)
            for poly in polys:
                rx, ry = poly.exterior.coords.xy
                ax.plot(rx, ry, color='#64748B', lw=0.65, linestyle='-', alpha=0.85, zorder=3)

        # 4. Outer national boundary (bold)
        ax.plot(gx, gy, color='#0F172A', lw=1.2, zorder=5)

    fig, axes = plt.subplots(2, 3, figsize=(14.0, 10.2), dpi=300)

    # Row 0:
    ax0 = axes[0, 0]  # (a) TROPOMI CH4
    ax1 = axes[0, 1]  # (b) OCO-2 CO2
    ax2 = axes[0, 2]  # (c) OCO-3 CO2

    # Row 1:
    ax3 = axes[1, 0]  # (d) GOSAT CO2 & CH4
    ax4 = axes[1, 1]  # (e) GOSAT-2 CO2 & CH4
    ax5 = axes[1, 2]  # Empty slot

    # (a) TROPOMI CH4
    plot_base_map(ax0)
    df_trop = pd.read_parquet(os.path.join(data_dir, 'TROPOMI_CH4_ghana.parquet'))
    df_trop_pass = df_trop[df_trop['quality_pass']]
    ax0.scatter(df_trop_pass['lon'], df_trop_pass['lat'], s=0.25, color=c_trop, alpha=0.35, zorder=4, rasterized=True)
    ax0.set_title(f'(a) TROPOMI CH₄\n(N = {len(df_trop_pass):,})', fontsize=11, fontweight='bold', pad=8)

    # (b) OCO-2 CO2
    plot_base_map(ax1)
    df_oco2 = pd.read_parquet(os.path.join(data_dir, 'OCO-2_CO2_ghana.parquet'))
    df_oco2_pass = df_oco2[df_oco2['quality_pass']]
    ax1.scatter(df_oco2_pass['lon'], df_oco2_pass['lat'], s=0.8, color=c_oco2, alpha=0.4, zorder=4, rasterized=True)
    ax1.set_title(f'(b) OCO-2 CO₂\n(N = {len(df_oco2_pass):,})', fontsize=11, fontweight='bold', pad=8)

    # (c) OCO-3 CO2
    plot_base_map(ax2)
    df_oco3 = pd.read_parquet(os.path.join(data_dir, 'OCO-3_CO2_ghana.parquet'))
    df_oco3_pass = df_oco3[df_oco3['quality_pass']]
    ax2.scatter(df_oco3_pass['lon'], df_oco3_pass['lat'], s=0.8, color=c_oco3, alpha=0.4, zorder=4, rasterized=True)
    ax2.set_title(f'(c) OCO-3 CO₂\n(N = {len(df_oco3_pass):,})', fontsize=11, fontweight='bold', pad=8)

    # (d) GOSAT CO2 & CH4
    plot_base_map(ax3)
    df_g1_co2 = pd.read_parquet(os.path.join(data_dir, 'GOSAT_CO2_ghana.parquet'))
    df_g1_ch4 = pd.read_parquet(os.path.join(data_dir, 'GOSAT_CH4_ghana.parquet'))
    n_co2_g1 = int(df_g1_co2['quality_pass'].sum())
    n_ch4_g1 = int(df_g1_ch4['quality_pass'].sum())
    df_g1_union = pd.concat([df_g1_co2[df_g1_co2['quality_pass']], df_g1_ch4[df_g1_ch4['quality_pass']]])
    df_g1_unique = df_g1_union.drop_duplicates(subset=['lat', 'lon', 'time'])
    ax3.scatter(df_g1_unique['lon'], df_g1_unique['lat'], s=28, color=c_gos1, marker='o', edgecolors='black', lw=0.6, zorder=6)
    ax3.set_title(f'(d) GOSAT CO₂ & CH₄\n(N = {n_co2_g1} CO₂, {n_ch4_g1} CH₄)', fontsize=11, fontweight='bold', pad=8)

    # (e) GOSAT-2 CO2 & CH4
    plot_base_map(ax4)
    df_g2_co2 = pd.read_parquet(os.path.join(data_dir, 'GOSAT-2_CO2_ghana.parquet'))
    df_g2_ch4 = pd.read_parquet(os.path.join(data_dir, 'GOSAT-2_CH4_ghana.parquet'))
    n_co2_g2 = int(df_g2_co2['quality_pass'].sum())
    n_ch4_g2 = int(df_g2_ch4['quality_pass'].sum())
    df_g2_pass = df_g2_co2[df_g2_co2['quality_pass']]
    ax4.scatter(df_g2_pass['lon'], df_g2_pass['lat'], s=28, color=c_gos2, marker='^', edgecolors='black', lw=0.6, zorder=6)
    if n_co2_g2 == n_ch4_g2:
        gos2_title = f'(e) GOSAT-2 CO₂ & CH₄\n(N = {n_co2_g2} CO₂, {n_ch4_g2} CH₄)'
    else:
        gos2_title = f'(e) GOSAT-2 CO₂ & CH₄\n(N = {n_co2_g2} CO₂, {n_ch4_g2} CH₄)'
    ax4.set_title(gos2_title, fontsize=11, fontweight='bold', pad=8)

    # 6th slot: Empty as requested by user
    ax5.axis('off')

    active_axes = [
        (0, 0, ax0),
        (0, 1, ax1),
        (0, 2, ax2),
        (1, 0, ax3),
        (1, 1, ax4),
    ]

    xticks = [-3, -2, -1, 0, 1]
    xticklabels = ['3°W', '2°W', '1°W', '0°', '1°E']
    yticks = [5, 7, 9, 11]
    yticklabels = ['5°N', '7°N', '9°N', '11°N']

    for r, c, ax in active_axes:
        ax.set_xlim(minx - pad, maxx + pad)
        ax.set_ylim(miny - pad, maxy + pad)
        ax.set_aspect('equal')
        ax.set_xticks(xticks)
        ax.set_yticks(yticks)
        ax.grid(True, zorder=1)

        # Latitude ticklabels and label on Column 0 (left edge)
        if c == 0:
            ax.set_yticklabels(yticklabels, fontsize=9)
            ax.set_ylabel('Latitude', fontsize=10.5, fontweight='bold', labelpad=6)
        else:
            ax.set_yticklabels(yticklabels, fontsize=8.5)

        # Longitude ticklabels and label on bottom of visible columns:
        # ax3 (row 1, col 0), ax4 (row 1, col 1), and ax2 (row 0, col 2 since ax5 is off)
        if r == 1 or (r == 0 and c == 2):
            ax.set_xticklabels(xticklabels, fontsize=9)
            ax.set_xlabel('Longitude', fontsize=10.5, fontweight='bold', labelpad=6)
        else:
            ax.set_xticklabels(xticklabels, fontsize=8.5)

    fig.subplots_adjust(left=0.06, right=0.98, top=0.95, bottom=0.06, wspace=0.18, hspace=0.22)

    save_figure(fig, "fig2_spatial_sounding_distribution", out_dir=img_dir)


if __name__ == '__main__':
    data_dir = os.path.join(ROOT_DIR, "data", "processed")
    img_dir = FIG_DIR
    os.makedirs(img_dir, exist_ok=True)

    print("Starting paper figure generation...")
    generate_all_individual_figures(data_dir, img_dir)
    generate_figure1_overview(data_dir, img_dir)
    generate_figure2_spatial(data_dir, img_dir)
    print("\nAll publication figures successfully generated!")
