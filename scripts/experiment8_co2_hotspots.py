"""
experiment8_co2_hotspots.py

Experiment 8: CO2 hotspots over Ghana from OCO-2 and OCO-3.

Product choice. OCO-2 and OCO-3 are the only CO2 products with enough
soundings for hotspot work (26,278 and 18,557 QC-passed over Ghana vs 123
for GOSAT and 282 for GOSAT-2, Experiment 1), and both use the same ACOS
retrieval, so their anomalies can be pooled. GOSAT/GOSAT-2 are
target-mode points and are not used here.

8A  XCO2 anomaly map (Hakkarainen et al., 2016, 2019). For every overpass
    day and instrument, anomaly = XCO2 - median of that day's QC-passed
    soundings over Ghana (needs >= 20). This removes the seasonal cycle, the
    growth trend and inter-instrument offsets, leaving local structure.
    Anomalies are gridded at 0.25 deg; each overpass day contributes one
    mean per cell (days are the unit), with a t-test against 0 and
    Benjamini-Hochberg FDR across cells. OCO-3 SAM soundings are excluded
    from 8A (they would weight Accra-Tema by sampling density alone).

8B  Accra-Tema from OCO-3 Snapshot Area Maps -- the CO2 counterpart of the
    JRC single-image approach. For each SAM scene with >= 50 QC-passed
    soundings: ERA5 winds at the SAM time (the JRC 10 m / 100 m /
    1000-750 hPa ensemble); soundings rotated into a wind frame centred on
    Accra-Tema; background = median of upwind soundings (x < -5 km, >= 15
    soundings; else the scene's 25th percentile); enhancement dX = X - bg.
    Downwind-minus-upwind contrast per scene, and a cross-sectional flux
    (CSF; Nassar et al., 2022; JRC report sec. 2.4.2):
        Q = mean over 5-km downwind bins (5-40 km) of u * mean(dc) * 2W,
        W = 25 km crosswind half-width
    for each of the three winds; result = mean, spread = SD across winds.

Outputs
  - data/processed/covariates/oco_xco2_anomaly_grid.csv
  - data/processed/covariates/oco3_sam_accra.csv
  - figures/fig13_co2_hotspots.png + .svg
"""

import os
import sys
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.dirname(HERE)
DATA_DIR = os.path.join(ROOT_DIR, "data", "processed")
COV_DIR = os.path.join(DATA_DIR, "covariates")

sys.path.insert(0, ROOT_DIR)
sys.path.insert(0, HERE)
import plume_tools as pt  # noqa: E402
from era5_winds import Winds, ensemble  # noqa: E402
from ghg_pipeline import load_ghana_boundary  # noqa: E402
from figstyle import save_figure, zero_line  # noqa: E402
from experiment5_weather_drivers import style, tidy, COLORS  # noqa: E402
from experiment7_ch4_hotspots import bh_qvalues  # noqa: E402

GRID = 0.25
MIN_DAY_SOUNDINGS = 20
MIN_CELL_DAYS = 5
ACCRA = (5.63, -0.10)          # Accra-Tema centroid
SAM_MIN_PASS = 50
UP_MIN = 15
BIN_M = 5000.0
X_RANGE = (5000.0, 40000.0)
HALF_W = 25000.0


# ---------------------------------------------------------------- 8A

def daily_anomalies():
    parts = []
    for product in ("OCO-2", "OCO-3"):
        d = pd.read_parquet(os.path.join(DATA_DIR, f"{product}_CO2_ghana.parquet"))
        d = d[d["quality_pass"] & (d["operation_mode"] != 4)].copy()
        d["day"] = pd.to_datetime(d["time"]).dt.normalize()
        n = d.groupby("day")["value"].transform("size")
        d = d[n >= MIN_DAY_SOUNDINGS]
        d["anom"] = d["value"] - d.groupby("day")["value"].transform("median")
        d["product"] = product
        parts.append(d[["product", "day", "lat", "lon", "anom"]])
    return pd.concat(parts, ignore_index=True)


def anomaly_grid(a):
    a = a.copy()
    a["i"] = np.floor((a["lon"] + 3.5) / GRID).astype(int)
    a["j"] = np.floor((a["lat"] - 4.5) / GRID).astype(int)
    day_cell = a.groupby(["product", "day", "i", "j"])["anom"].mean().reset_index()
    g = day_cell.groupby(["i", "j"])["anom"].agg(["mean", "std", "count"]).reset_index()
    g = g[g["count"] >= MIN_CELL_DAYS].copy()
    g["t"] = g["mean"] / (g["std"] / np.sqrt(g["count"]))
    g["p"] = 2 * stats.t.sf(np.abs(g["t"]), g["count"] - 1)
    g["q"] = bh_qvalues(g["p"].to_numpy())
    g["lon"] = -3.5 + (g["i"] + 0.5) * GRID
    g["lat"] = 4.5 + (g["j"] + 0.5) * GRID
    return g


# ---------------------------------------------------------------- 8B

def sam_scenes(winds):
    d = pd.read_parquet(os.path.join(DATA_DIR, "OCO-3_CO2_ghana.parquet"))
    d = d[(d["operation_mode"] == 4) & d["quality_pass"]].copy()
    d["time"] = pd.to_datetime(d["time"])
    # a scene is a run of soundings with no gap > 2 min (an hour-based key
    # split SAMs that straddle the top of the hour)
    d = d.sort_values("time")
    start = d["time"].diff().gt(pd.Timedelta(minutes=2)).cumsum()
    d["scene"] = d["source_file"] + "_" + d.groupby(start)["time"].transform("min").dt.strftime("%Y%m%d%H%M")
    rows, examples = [], {}
    for scene, g in d.groupby("scene"):
        if len(g) < SAM_MIN_PASS:
            continue
        # only SAMs aimed at Accra-Tema (centre within ~60 km)
        if np.hypot(g["lat"].mean() - ACCRA[0], g["lon"].mean() - ACCRA[1]) > 0.55:
            continue
        t = g["time"].iloc[len(g) // 2]
        w = winds.at(t, *ACCRA)
        u10, v10 = float(w["u10"][0]), float(w["v10"][0])
        if not np.isfinite(u10):
            continue
        x, y = pt.to_wind_frame(g["lat"].to_numpy(), g["lon"].to_numpy(), *ACCRA, u10, v10)
        X = g["value"].to_numpy()
        up = x < -5000
        bg = np.median(X[up]) if up.sum() >= UP_MIN else np.percentile(X, 25)
        dX = X - bg
        down = (x > X_RANGE[0]) & (x < X_RANGE[1]) & (np.abs(y) < HALF_W)
        upbox = (x < -X_RANGE[0]) & (x > -X_RANGE[1]) & (np.abs(y) < HALF_W)
        contrast = dX[down].mean() - dX[upbox].mean() if down.sum() >= 5 and upbox.sum() >= 5 else np.nan
        p_contrast = (stats.ttest_ind(dX[down], dX[upbox], equal_var=False, alternative="greater").pvalue
                      if np.isfinite(contrast) else np.nan)
        dc = pt.column_kg_m2(dX, "CO2")
        qs = []
        for uu, vv in ensemble(w):
            uu, vv = float(uu[0]), float(vv[0])
            xw, yw = pt.to_wind_frame(g["lat"].to_numpy(), g["lon"].to_numpy(), *ACCRA, uu, vv)
            fluxes = []
            for a0 in np.arange(X_RANGE[0], X_RANGE[1], BIN_M):
                m = (xw >= a0) & (xw < a0 + BIN_M) & (np.abs(yw) < HALF_W)
                if m.sum() >= 5:
                    fluxes.append(np.hypot(uu, vv) * dc[m].mean() * 2 * HALF_W)
            qs.append(np.mean(fluxes) if len(fluxes) >= 2 else np.nan)
        qs = np.array(qs) * pt.KG_S_TO_MT_YR
        rows.append({"scene": scene, "time": t, "n_pass": len(g), "n_upwind": int(up.sum()),
                     "n_downwind": int(down.sum()), "u10_ms": np.hypot(u10, v10),
                     "wind_from_deg": (np.degrees(np.arctan2(-u10, -v10)) + 360) % 360,
                     "bg_ppm": bg, "contrast_ppm": contrast, "p_contrast": p_contrast,
                     "Q_Mt_yr": np.nanmean(qs), "Q_sd_Mt_yr": np.nanstd(qs),
                     "Q_u10": qs[0], "Q_u100": qs[1], "Q_upl": qs[2]})
        examples[scene] = pd.DataFrame({"x": x / 1e3, "y": y / 1e3, "dX": dX})
    return pd.DataFrame(rows), examples


# ---------------------------------------------------------------- figure

def plot(grid, sams, name):
    boundary = load_ghana_boundary()
    fig = plt.figure(figsize=(13, 6.4), dpi=300)
    gs = fig.add_gridspec(1, 2, width_ratios=[0.85, 1.15], wspace=0.22)

    ax = fig.add_subplot(gs[0, 0])
    sc = ax.scatter(grid["lon"], grid["lat"], c=grid["mean"], cmap="RdBu_r", vmin=-1.5, vmax=1.5,
                    s=np.clip(grid["count"], 5, 60) * 3, marker="s", linewidths=0)
    sig = grid["q"] < 0.05
    ax.scatter(grid.loc[sig, "lon"], grid.loc[sig, "lat"], s=90, marker="s", facecolors="none",
               edgecolors="#111111", linewidths=1.1)
    x, y = boundary.exterior.coords.xy
    ax.plot(x, y, color="#1C2833", lw=0.9)
    ax.plot(ACCRA[1], ACCRA[0], "*", color="#111111", ms=10)
    ax.text(ACCRA[1] + 0.1, ACCRA[0] - 0.25, "Accra–Tema", fontsize=8.5)
    cb = fig.colorbar(sc, ax=ax, shrink=0.8)
    cb.set_label("mean XCO$_2$ anomaly vs daily median (ppm)", fontsize=8.5)
    ax.set_title("(a) OCO-2 + OCO-3 daily XCO$_2$ anomalies, 0.25°",
                 loc="left", fontsize=10.5, fontweight="bold")
    ax.set_xlabel("Longitude (°E)", fontsize=9)
    ax.set_ylabel("Latitude (°N)", fontsize=9)
    ax.text(0.98, 0.02, "marker size scales with overpass days\noutlined: FDR q < 0.05",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=8,
            color="#111111")  # direct note instead of a legend
    ax.set_aspect("equal")
    ax.set_ylim(4.2, 11.5)  # room for the note below the coast

    ax = fig.add_subplot(gs[0, 1])
    s = sams.sort_values("time").reset_index(drop=True)
    xs = np.arange(len(s))
    ax.errorbar(xs, s["Q_Mt_yr"], yerr=s["Q_sd_Mt_yr"], fmt="o", color=COLORS["OCO-3"], ms=7,
                capsize=3, lw=1.2)
    zero_line(ax)
    for x0 in xs[s["Q_Mt_yr"].isna().to_numpy()]:  # no flux: too few downwind soundings
        ax.text(x0, 0, "n/a", ha="center", va="bottom", fontsize=8, color="#6B7280")
    ax.set_xticks(xs)
    ax.set_xticklabels([f"{t:%Y-%m-%d}\nn={n}" for t, n in zip(s["time"], s["n_pass"])], fontsize=7.5)
    ax.set_ylabel("CSF emission estimate (Mt CO$_2$/yr)\n±SD across 10 m / 100 m / 1000–750 hPa winds",
                  fontsize=9)
    ax.set_title("(b) Accra–Tema OCO-3 SAM cross-sectional flux", loc="left",
                 fontsize=10.5, fontweight="bold")
    tidy(ax)
    save_figure(fig, name)


if __name__ == "__main__":
    style()
    a = daily_anomalies()
    grid = anomaly_grid(a)
    print(f"8A: {a['day'].nunique()} overpass days ({a.groupby('product')['day'].nunique().to_dict()}), "
          f"{len(grid)} cells with >= {MIN_CELL_DAYS} days")
    print(f"    cell-mean anomaly SD {grid['mean'].std():.2f} ppm; cells FDR q<0.05: {(grid['q'] < 0.05).sum()}")
    pd.set_option("display.width", 220)
    print(grid.sort_values("mean", ascending=False).head(8)[["lat", "lon", "mean", "count", "t", "q"]].round(3)
          .to_string(index=False))
    grid.to_csv(os.path.join(COV_DIR, "oco_xco2_anomaly_grid.csv"), index=False)

    winds = Winds()
    sams, examples = sam_scenes(winds)
    print(f"\n8B: {len(sams)} Accra–Tema SAM scenes with >= {SAM_MIN_PASS} QC-passed soundings")
    print(sams[["time", "n_pass", "n_upwind", "n_downwind", "u10_ms", "wind_from_deg", "contrast_ppm",
                "p_contrast", "Q_Mt_yr", "Q_sd_Mt_yr"]].round(3).to_string(index=False))
    ok = sams.dropna(subset=["contrast_ppm"])
    if len(ok) >= 3:
        t, p = stats.ttest_1samp(ok["contrast_ppm"], 0, alternative="greater")
        print(f"    across scenes: mean downwind-upwind contrast {ok['contrast_ppm'].mean():+.2f} ppm "
              f"(n={len(ok)}, one-sided p={p:.3f}); median CSF {sams['Q_Mt_yr'].median():.1f} Mt/yr")
    sams.to_csv(os.path.join(COV_DIR, "oco3_sam_accra.csv"), index=False)

    plot(grid, sams, "fig13_co2_hotspots")
