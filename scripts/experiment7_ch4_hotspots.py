"""
experiment7_ch4_hotspots.py

Experiment 7A: persistent CH4 hotspots over Ghana from TROPOMI, by
multi-year oversampling of local XCH4 enhancements.

Why not single-image plume inversion (the JRC GPI/CSF/IME approach)?
TROPOMI's single-overpass point-source detection limit is ~5 t/h under
favourable conditions (Jacob et al., 2016; Schuit et al., 2023, whose
detected plumes average 44 t/h), while the largest known Ghanaian point
sources -- the Accra (Kpone) and Kumasi dumpsites -- were not detected even by
GHGSat, whose limit is ~0.1-0.2 t/h (CATF, 2024). Sources that small can only
show up in TROPOMI as a *persistent* enhancement after averaging many
overpasses, which is what this experiment does. The single-image screening
is still run, as a documented test, in experiment7b_ch4_plume_screening.py.

Method
  1. Scenes: data/processed/tropomi_scenes/ (extract_tropomi_scenes.py), one
     per orbit, one processing stream per orbit, qa_value > 0.5.
  2. Local enhancement per scene: pixels are binned to 0.25 deg; the
     background at each bin is the median of the surrounding 5x5 bins
     (~1.25 deg, ~140 km), needing >= 8 valid bins. dXCH4 = XCH4 - background.
     This removes the seasonal cycle, the latitude gradient and day-to-day
     offsets, leaving structure on scales below ~100 km.
     The same is done for SWIR surface albedo, SWIR aerosol optical
     thickness and surface altitude (dALB, dAOT, dALT).
  3. Artefact regression: dXCH4 is regressed on dALB, dAOT, dALT across all
     pixels (Schuit et al., 2023 identify albedo and aerosol structure as
     the main sources of false plumes). The artefact-corrected enhancement
     dXCH4c = dXCH4 - fitted is carried alongside the raw one.
  4. Oversampling: each pixel's value is spread to every 0.02 deg grid cell
     whose centre lies inside the pixel's footprint quadrilateral. Each
     scene contributes one mean per cell, so overpasses (not pixels) are the
     unit of replication.
  5. Significance: per cell, mean over scenes and a one-sample t statistic
     against 0; p-values are FDR-corrected (Benjamini-Hochberg) across all
     cells. Hotspots = connected clusters of cells with q < 0.01,
     mean dXCH4c >= 5 ppb and >= 30 contributing scenes, at least 25 cells
     (0.01 deg^2, ~ 1.5 TROPOMI pixels).
  6. Artefact flags per cluster: fraction of cells over water (MODIS NDVI <
     0, which covers Lake Volta and the sea) or within 0.1 deg of water;
     cluster-mean dALB / dAOT; raw vs corrected enhancement. Near water
     (> 50% of cells), |dALB| > 0.01 and |dAOT| > 0.01 are each tested for
     every cluster; the flag column lists all that apply.

Outputs
  - data/processed/covariates/tropomi_ch4_oversampled.npz (grids)
  - data/processed/covariates/tropomi_ch4_hotspots.csv (cluster table)
  - data/processed/covariates/tropomi_ch4_anomalies.parquet (per-pixel
    anomalies, reused by experiment7c's wind test)
  - figures/fig10_ch4_hotspot_maps.png + .svg

`--plot-only` redraws the figure from the saved grids and cluster table
without re-running the oversampling.
"""

import os
import sys
import glob
import numpy as np
import pandas as pd
from scipy import ndimage, stats
from pyhdf.SD import SD, SDC
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.dirname(HERE)
SCENE_DIR = os.path.join(ROOT_DIR, "data", "processed", "tropomi_scenes")
COV_DIR = os.path.join(ROOT_DIR, "data", "processed", "covariates")
MODIS_DIR = os.path.join(ROOT_DIR, "data", "MODIS_NDVI")

sys.path.insert(0, ROOT_DIR)
sys.path.insert(0, HERE)
from ghg_pipeline import load_ghana_boundary  # noqa: E402
from figstyle import save_figure, INK  # noqa: E402
from experiment5_weather_drivers import style  # noqa: E402
from process_modis_ndvi import tile_latlon, FNAME_RE as MODIS_RE  # noqa: E402

QA_MIN = 0.5
BG_BIN = 0.25
BG_WIN = 5
BG_MIN_BINS = 8
MIN_SCENE_PIXELS = 200
RES = 0.02
LON0, LON1, LAT0, LAT1 = -3.4, 1.4, 4.6, 11.3
NX, NY = int(round((LON1 - LON0) / RES)), int(round((LAT1 - LAT0) / RES))
HARMATTAN = {11, 12, 1, 2, 3}

MIN_SCENES = 30
MIN_ENH = 5.0
FDR_Q = 0.01
MIN_CELLS = 25

# Reference locations (approximate, for labelling clusters only)
PLACES = [
    ("Accra", 5.60, -0.19), ("Tema", 5.67, 0.00), ("Kpone landfill (approx.)", 5.72, 0.04),
    ("Kumasi", 6.69, -1.62), ("Oti landfill, Kumasi (approx.)", 6.63, -1.57),
    ("Takoradi / Aboadze", 4.95, -1.70), ("Tamale", 9.40, -0.84), ("Obuasi", 6.20, -1.67),
    ("Tarkwa", 5.30, -1.99), ("Tono irrigation", 10.88, -1.14), ("Vea irrigation", 10.87, -0.85),
    ("Kpong irrigation", 6.13, 0.10), ("Keta lagoon", 5.90, 0.95), ("Lake Bosumtwi", 6.50, -1.41),
    ("Sunyani", 7.34, -2.33), ("Ho", 6.60, 0.47), ("Bolgatanga", 10.79, -0.85), ("Wa", 10.06, -2.50),
]


# ---------------------------------------------------------------- per-scene steps

def local_anomaly(lat, lon, v):
    """v minus the median of surrounding 5x5 0.25-deg bins (NaN if too sparse)."""
    ix = np.floor((lon - (LON0 - 1.5)) / BG_BIN).astype(int)
    iy = np.floor((lat - (LAT0 - 1.5)) / BG_BIN).astype(int)
    nx, ny = ix.max() + 1, iy.max() + 1
    key = iy * nx + ix
    med = pd.Series(v).groupby(key).median()
    grid = np.full(ny * nx, np.nan)
    grid[med.index.to_numpy()] = med.to_numpy()
    grid = grid.reshape(ny, nx)
    bg = ndimage.generic_filter(grid, np.nanmedian, size=BG_WIN, mode="constant", cval=np.nan)
    nvalid = ndimage.generic_filter(np.isfinite(grid).astype(float), np.sum, size=BG_WIN,
                                    mode="constant", cval=0.0)
    bg[nvalid < BG_MIN_BINS] = np.nan
    return v - bg[iy, ix]


def footprint_cells(df):
    """(pixel_row, cell_index) pairs for 0.02-deg cell centres inside each
    pixel's quadrilateral footprint (vectorised; corners ordered around the
    pixel as in the L2 product)."""
    cx = np.stack([df[f"lon_c{i}"].to_numpy() for i in range(4)], 1)
    cy = np.stack([df[f"lat_c{i}"].to_numpy() for i in range(4)], 1)
    i0 = np.floor((cx.min(1) - LON0) / RES).astype(int)
    j0 = np.floor((cy.min(1) - LAT0) / RES).astype(int)
    rows, cells = [], []
    for di in range(6):
        for dj in range(6):
            ii, jj = i0 + di, j0 + dj
            px = LON0 + (ii + 0.5) * RES
            py = LAT0 + (jj + 0.5) * RES
            inside = np.ones(len(df), bool)
            sign = None
            for k in range(4):
                ax, ay = cx[:, k], cy[:, k]
                bx, by = cx[:, (k + 1) % 4], cy[:, (k + 1) % 4]
                cross = (bx - ax) * (py - ay) - (by - ay) * (px - ax)
                s = cross >= 0
                if sign is None:
                    sign = s
                else:
                    inside &= (s == sign)
            ok = inside & (ii >= 0) & (ii < NX) & (jj >= 0) & (jj < NY)
            rows.append(np.flatnonzero(ok))
            cells.append((jj * NX + ii)[ok])
    return np.concatenate(rows), np.concatenate(cells)


# ---------------------------------------------------------------- water mask

def modis_water_mask():
    """0.02-deg grid: fraction of MODIS 1 km pixels with median NDVI < 0 over
    a dry-season sample of composites (water has negative NDVI)."""
    files = sorted(glob.glob(os.path.join(MODIS_DIR, "MOD13A2.A202[34]0[0-6]*.hdf")))
    by_tile = {}
    for f in files:
        m = MODIS_RE.search(os.path.basename(f))
        by_tile.setdefault((int(m.group(3)), int(m.group(4))), []).append(f)
    water = np.zeros(NX * NY)
    total = np.zeros(NX * NY)
    for (h, v), fs in by_tile.items():
        stack = []
        for f in fs:
            sd = SD(f, SDC.READ)
            a = sd.select("1 km 16 days NDVI")[:].astype(float)
            a[a == -3000] = np.nan
            stack.append(a / 1e4)
            sd.end()
        med = np.nanmedian(np.stack(stack), axis=0).ravel()
        lat, lon = tile_latlon(h, v)
        lat, lon = lat.ravel(), lon.ravel()
        ii = np.floor((lon - LON0) / RES).astype(int)
        jj = np.floor((lat - LAT0) / RES).astype(int)
        ok = (ii >= 0) & (ii < NX) & (jj >= 0) & (jj < NY) & np.isfinite(med)
        idx = jj[ok] * NX + ii[ok]
        np.add.at(total, idx, 1)
        np.add.at(water, idx, (med[ok] < 0).astype(float))
    frac = np.where(total > 0, water / np.maximum(total, 1), np.nan)
    return frac.reshape(NY, NX)


# ---------------------------------------------------------------- main passes

def load_scenes():
    for f in sorted(glob.glob(os.path.join(SCENE_DIR, "orbit_*.parquet"))):
        df = pd.read_parquet(f)
        if len(df) == 0:
            continue
        df = df[(df["qa"] > QA_MIN) & np.isfinite(df["xch4"])]
        if len(df) < MIN_SCENE_PIXELS:
            continue
        yield df.reset_index(drop=True)


def pass1_anomalies():
    """Per-scene anomalies for XCH4 and the three artefact covariates."""
    out = []
    for df in load_scenes():
        lat, lon = df["lat"].to_numpy(), df["lon"].to_numpy()
        d = pd.DataFrame({"orbit": df["orbit"].iloc[0], "month": df["time"].dt.month.iloc[0],
                          "time": df["time"]}, index=df.index)
        d["dx"] = local_anomaly(lat, lon, df["xch4"].to_numpy())
        d["dalb"] = local_anomaly(lat, lon, df["albedo_swir"].to_numpy())
        d["daot"] = local_anomaly(lat, lon, df["aot_swir"].to_numpy())
        d["dalt"] = local_anomaly(lat, lon, df["surface_altitude"].to_numpy() / 1000.0)
        keep = d[["dx", "dalb", "daot", "dalt"]].notna().all(axis=1)
        cols = ["lat", "lon"] + [f"{a}_c{i}" for a in ("lat", "lon") for i in range(4)]
        out.append(pd.concat([df.loc[keep, cols], d[keep]], axis=1))
    return pd.concat(out, ignore_index=True)


def artefact_regression(px):
    X = np.column_stack([np.ones(len(px)), px["dalb"], px["daot"], px["dalt"]])
    beta, *_ = np.linalg.lstsq(X, px["dx"].to_numpy(), rcond=None)
    fitted = X @ beta
    r2 = 1 - np.var(px["dx"] - fitted) / np.var(px["dx"])
    return beta, r2, px["dx"].to_numpy() - (fitted - beta[0])


def oversample(px, value_cols, scene_mask=None):
    """Scene-level oversampled means. Returns {col: (S1, S2)} and N (scenes per cell)."""
    acc = {c: [np.zeros(NX * NY), np.zeros(NX * NY)] for c in value_cols}
    N = np.zeros(NX * NY)
    for orbit, g in px.groupby("orbit", sort=False):
        if scene_mask is not None and not scene_mask(g):
            continue
        g = g.reset_index(drop=True)
        rows, cells = footprint_cells(g)
        if rows.size == 0:
            continue
        cnt = np.bincount(cells, minlength=NX * NY)
        hit = cnt > 0
        N[hit] += 1
        for c in value_cols:
            s = np.bincount(cells, weights=g[c].to_numpy()[rows], minlength=NX * NY)
            m = s[hit] / cnt[hit]
            acc[c][0][hit] += m
            acc[c][1][hit] += m * m
    return acc, N


def cell_stats(S1, S2, N):
    with np.errstate(invalid="ignore", divide="ignore"):
        mean = S1 / N
        var = (S2 - N * mean ** 2) / (N - 1)
        se = np.sqrt(var / N)
        t = mean / se
        p = 2 * stats.t.sf(np.abs(t), df=np.maximum(N - 1, 1))
    mean[N < 2] = np.nan
    t[N < 2] = np.nan
    p[~np.isfinite(t)] = np.nan
    return mean, t, p


def bh_qvalues(p):
    q = np.full_like(p, np.nan)
    ok = np.isfinite(p)
    pv = p[ok]
    order = np.argsort(pv)
    ranked = pv[order] * len(pv) / (np.arange(len(pv)) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    qq = np.empty_like(pv)
    qq[order] = np.minimum(ranked, 1)
    q[ok] = qq
    return q


def ghana_mask():
    import shapely
    g = load_ghana_boundary()
    xs = LON0 + (np.arange(NX) + 0.5) * RES
    ys = LAT0 + (np.arange(NY) + 0.5) * RES
    X, Y = np.meshgrid(xs, ys)
    return shapely.contains_xy(g, X.ravel(), Y.ravel()).reshape(NY, NX)


def nearest_place(lat, lon):
    d = [(np.hypot((lat - la) * 111, (lon - lo) * 111 * np.cos(np.radians(lat))), n) for n, la, lo in PLACES]
    dist, name = min(d)
    return name, dist


def find_clusters(mean_c, mean_raw, t, q, N, water, dalb, daot, inside):
    sig = (q < FDR_Q) & (mean_c >= MIN_ENH) & (N >= MIN_SCENES) & inside
    lab, n = ndimage.label(sig, structure=np.ones((3, 3)))
    near_water = ndimage.binary_dilation(np.nan_to_num(water) > 0.5, iterations=int(0.1 / RES))
    rows = []
    for k in range(1, n + 1):
        m = lab == k
        if m.sum() < MIN_CELLS:
            continue
        jj, ii = np.nonzero(m)
        w = mean_c[m]
        lat = LAT0 + (np.average(jj, weights=w) + 0.5) * RES
        lon = LON0 + (np.average(ii, weights=w) + 0.5) * RES
        place, dist = nearest_place(lat, lon)
        rows.append({
            "cluster": k, "lat": round(lat, 3), "lon": round(lon, 3), "cells": int(m.sum()),
            "area_km2": round(m.sum() * (RES * 111) ** 2 * np.cos(np.radians(lat)), 0),
            "mean_enh_corr_ppb": round(np.nanmean(mean_c[m]), 2),
            "peak_enh_corr_ppb": round(np.nanmax(mean_c[m]), 2),
            "mean_enh_raw_ppb": round(np.nanmean(mean_raw[m]), 2),
            "max_t": round(np.nanmax(t[m]), 1), "median_scenes": int(np.median(N[m])),
            "frac_water": round(float(np.nanmean(np.nan_to_num(water[m]) > 0.5)), 2),
            "frac_near_water": round(float(near_water[m].mean()), 2),
            "mean_dalb": round(float(np.nanmean(dalb[m])), 4),
            "mean_daot": round(float(np.nanmean(daot[m])), 4),
            "nearest_place": place, "dist_km": round(dist, 1),
        })
    table = pd.DataFrame(rows)
    if len(table):
        table = add_artefact_flags(table)
        table = table.sort_values("mean_enh_corr_ppb", ascending=False).reset_index(drop=True)
    return lab, table


def add_artefact_flags(table):
    """All three artefact checks are evaluated independently for every cluster;
    `artefact_flag` lists every check that is true, in the order water, albedo, aerosol."""
    table = table.copy()
    table["flag_water"] = table["frac_near_water"] > 0.5
    table["flag_albedo"] = table["mean_dalb"].abs() > 0.01
    table["flag_aerosol"] = table["mean_daot"].abs() > 0.01
    names = {"flag_water": "near water", "flag_albedo": "albedo contrast",
             "flag_aerosol": "aerosol contrast"}
    table["artefact_flag"] = [
        "; ".join(n for c, n in names.items() if row[c]) for _, row in table.iterrows()]
    return table


# ---------------------------------------------------------------- figure

def plot_maps(grids, table, water, name):
    boundary = load_ghana_boundary()
    extent = [LON0, LON1, LAT0, LAT1]
    # 2x2 at page width so each map stays legible when placed in a document
    fig, axes = plt.subplots(2, 2, figsize=(7.2, 9.6), dpi=300, sharex=True, sharey=True)
    axes = axes.ravel()
    panels = [
        ("(a) Mean enhancement, all scenes (artefact-corrected)", grids["mean_c"], "RdBu_r", (-12, 12), "ppb"),
        ("(b) Mean enhancement, Harmattan scenes only", grids["mean_c_dry"], "RdBu_r", (-12, 12), "ppb"),
        ("(c) Significance (t) with hotspot clusters", grids["t"], "RdBu_r", (-8, 8), "t statistic"),
        ("(d) Scenes per cell (QA > 0.5)", grids["N"], "Blues", (0, np.nanpercentile(grids["N"], 99)), "overpasses"),
    ]
    for ax, (title, g, cmap, (lo, hi), unit) in zip(axes, panels):
        gm = np.where(grids["inside_or_near"], g, np.nan)
        im = ax.imshow(gm, origin="lower", extent=extent, cmap=cmap, vmin=lo, vmax=hi, interpolation="nearest")
        x, y = boundary.exterior.coords.xy
        ax.plot(x, y, color=INK, lw=0.9)
        ax.contour(np.nan_to_num(water) > 0.5, levels=[0.5], origin="lower", extent=extent,
                   colors="#5D6D7E", linewidths=0.5)
        ax.set_title(title, loc="left", fontsize=8.5, fontweight="bold")
        # same pad on every panel so all four maps are the same size and stay aligned
        cb = fig.colorbar(im, ax=ax, orientation="horizontal", fraction=0.04, pad=0.11)
        cb.set_label(unit, fontsize=8)
        cb.ax.tick_params(labelsize=7.5)
        ax.tick_params(labelsize=8, labelbottom=True)
        ax.set_xlim(-3.4, 1.4)
        ax.set_ylim(4.6, 11.3)
    for ax in axes:
        ax.set_xlabel("Longitude (°E)", fontsize=8.5)
    for ax in axes[::2]:
        ax.set_ylabel("Latitude (°N)", fontsize=8.5)
    if len(table):
        ax = axes[2]
        for r in table.itertuples():
            ax.plot(r.lon, r.lat, "o", ms=9, mfc="none", mec="#111111", mew=1.2)
            ax.annotate(f"{r.Index + 1}", (r.lon, r.lat), xytext=(5, 4), textcoords="offset points",
                        fontsize=8, fontweight="bold", color="#111111")
    fig.tight_layout()
    save_figure(fig, name)


def plot_from_saved():
    z = np.load(os.path.join(COV_DIR, "tropomi_ch4_oversampled.npz"))
    grids = {k: z[k] for k in ("mean_raw", "mean_c", "t", "p", "mean_c_dry", "dalb", "daot", "N", "N_dry", "q")}
    grids["inside_or_near"] = ndimage.binary_dilation(z["inside"], iterations=5)
    table = pd.read_csv(os.path.join(COV_DIR, "tropomi_ch4_hotspots.csv"))
    plot_maps(grids, table, z["water"], "fig10_ch4_hotspot_maps")


if __name__ == "__main__":
    import warnings
    warnings.filterwarnings("ignore", category=RuntimeWarning)  # all-NaN windows at scene edges are expected
    style()
    if "--reflag" in sys.argv:
        # recompute the three artefact flags from the saved cluster values, then redraw
        path = os.path.join(COV_DIR, "tropomi_ch4_hotspots.csv")
        add_artefact_flags(pd.read_csv(path).drop(
            columns=["flag_water", "flag_albedo", "flag_aerosol", "artefact_flag"],
            errors="ignore")).to_csv(path, index=False)
        plot_from_saved()
        sys.exit()
    if "--plot-only" in sys.argv:
        plot_from_saved()
        sys.exit()
    print("Pass 1: per-scene local anomalies...")
    px = pass1_anomalies()
    print(f"  {len(px):,} QA>0.5 pixels in {px['orbit'].nunique()} scenes")

    beta, r2, px["dx_c"] = artefact_regression(px)
    print(f"  artefact regression dXCH4 ~ dALB + dAOT + dALT: "
          f"b_alb={beta[1]:.1f} ppb/unit, b_aot={beta[2]:.1f} ppb/unit, b_alt={beta[3]:.2f} ppb/km, R2={r2:.3f}")

    print("Pass 2: oversampling...")
    acc, N = oversample(px, ["dx", "dx_c", "dalb", "daot"])
    acc_dry, N_dry = oversample(px, ["dx_c"], scene_mask=lambda g: g["month"].iloc[0] in HARMATTAN)

    mean_raw, _, _ = cell_stats(*acc["dx"], N)
    mean_c, t, p = cell_stats(*acc["dx_c"], N)
    mean_c_dry, _, _ = cell_stats(*acc_dry["dx_c"], N_dry)
    dalb, _, _ = cell_stats(*acc["dalb"], N)
    daot, _, _ = cell_stats(*acc["daot"], N)
    shp = (NY, NX)
    grids = {k: v.reshape(shp) for k, v in dict(mean_raw=mean_raw, mean_c=mean_c, t=t, p=p,
                                                  mean_c_dry=mean_c_dry, dalb=dalb, daot=daot,
                                                  N=N, N_dry=N_dry).items()}
    inside = ghana_mask()
    q = bh_qvalues(np.where(inside.ravel(), p, np.nan)).reshape(shp)
    grids["q"] = q
    grids["inside_or_near"] = ndimage.binary_dilation(inside, iterations=5)

    print("Water mask from MODIS...")
    water = modis_water_mask()

    lab, table = find_clusters(grids["mean_c"], grids["mean_raw"], grids["t"], q, grids["N"],
                               water, grids["dalb"], grids["daot"], inside)

    inside_vals = grids["mean_c"][inside]
    print(f"\nInside Ghana: median scenes/cell = {np.nanmedian(grids['N'][inside]):.0f}, "
          f"cell-mean enhancement SD = {np.nanstd(inside_vals):.2f} ppb, "
          f"cells with q<{FDR_Q}: {(q[inside] < FDR_Q).sum()} of {inside.sum()}")
    print(f"Hotspot clusters (q<{FDR_Q}, >= {MIN_ENH} ppb, >= {MIN_SCENES} scenes, >= {MIN_CELLS} cells): {len(table)}")
    if len(table):
        pd.set_option("display.width", 250)
        print(table.to_string(index=False))

    os.makedirs(COV_DIR, exist_ok=True)
    np.savez_compressed(os.path.join(COV_DIR, "tropomi_ch4_oversampled.npz"),
                        lon0=LON0, lat0=LAT0, res=RES, water=water, inside=inside,
                        **{k: v for k, v in grids.items() if k != "inside_or_near"})
    table.to_csv(os.path.join(COV_DIR, "tropomi_ch4_hotspots.csv"), index=False)
    px[["orbit", "time", "lat", "lon", "dx", "dx_c", "dalb", "daot"]].to_parquet(
        os.path.join(COV_DIR, "tropomi_ch4_anomalies.parquet"), index=False)  # reused by experiment7c
    plot_maps(grids, table, water, "fig10_ch4_hotspot_maps")
