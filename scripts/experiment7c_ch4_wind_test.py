"""
experiment7c_ch4_wind_test.py

Experiment 7C: are the persistent TROPOMI enhancements of Experiment 7A real
emissions or surface artefacts? A real source puts its excess methane
*downwind*, wherever the wind blows from; an albedo, water-edge or
topographic artefact is fixed to the ground and does not follow the wind.

For each target (7A hotspot clusters plus named candidate sources) and each
TROPOMI overpass with ERA5 winds:
  - pixels within 45 km are rotated into a wind frame centred on the target
    (x downwind, y crosswind; ERA5 10 m wind direction at overpass time)
  - D = mean artefact-corrected enhancement (7A's dx_c) over 5 < x < 35 km,
    |y| < 10 km, minus the same over -35 < x < -5 km (upwind)
Overpasses are the unit: mean D, its standard error and a one-sided t-test
(H1: D > 0).

Ghana's winds are regime-locked (SW monsoon, NE Harmattan), so a fixed
feature sitting slightly off-centre could still look "downwind" in one
regime. D is therefore also reported separately for winds from the
southern half (90-270 deg, monsoon) and the northern half (Harmattan).
A real source must give D > 0 in both; a fixed feature flips sign.

For targets that pass, a rough mass-balance emission estimate per overpass:
  Q = Ueff * (dc_down - dc_up) * W,  W = 20 km box width, Ueff = 0.59 * U10
(Schuit et al., 2023), averaged over overpasses. This is an order-of-
magnitude check, not an inventory-grade flux.

Outputs
  - data/processed/covariates/tropomi_ch4_wind_test.csv
  - figures/fig12_ch4_wind_rotated.png + .svg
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
COV_DIR = os.path.join(ROOT_DIR, "data", "processed", "covariates")

sys.path.insert(0, ROOT_DIR)
sys.path.insert(0, HERE)
from figstyle import save_figure, zero_line  # noqa: E402
import plume_tools as pt  # noqa: E402
from era5_winds import Winds  # noqa: E402
from experiment5_weather_drivers import style  # noqa: E402

RADIUS_KM = 45
BOX_X = (5e3, 35e3)
BOX_HALF_Y = 10e3
MIN_PX = 3
UEFF_FACTOR = 0.59
NAMED = [("Kumasi city", 6.69, -1.62), ("Accra city", 5.60, -0.19),
         ("Kpone landfill (approx.)", 5.72, 0.04), ("Oti landfill, Kumasi (approx.)", 6.63, -1.57),
         ("Tamale city", 9.40, -0.84), ("Takoradi / Aboadze", 4.95, -1.70)]


def targets():
    t = pd.read_csv(os.path.join(COV_DIR, "tropomi_ch4_hotspots.csv"))
    rows = [(f"7A cluster {i + 1} ({r.nearest_place}, {r.artefact_flag or 'no flag'})", r.lat, r.lon)
            for i, r in t.iterrows()]
    return rows + NAMED


def wind_frame_samples(px, winds, name, lat0, lon0):
    dlat = RADIUS_KM / 111.0
    dlon = dlat / np.cos(np.radians(lat0))
    near = px[(px["lat"].between(lat0 - dlat, lat0 + dlat)) & (px["lon"].between(lon0 - dlon, lon0 + dlon))]
    rows, rotated = [], []
    for orbit, g in near.groupby("orbit"):
        w = winds.at(g["time"].iloc[0], lat0, lon0)
        u, v = float(w["u10"][0]), float(w["v10"][0])
        if not np.isfinite(u) or np.hypot(u, v) < 0.5:
            continue
        x, y = pt.to_wind_frame(g["lat"].to_numpy(), g["lon"].to_numpy(), lat0, lon0, u, v)
        down = (x > BOX_X[0]) & (x < BOX_X[1]) & (np.abs(y) < BOX_HALF_Y)
        up = (x < -BOX_X[0]) & (x > -BOX_X[1]) & (np.abs(y) < BOX_HALF_Y)
        if down.sum() < MIN_PX or up.sum() < MIN_PX:
            continue
        dx = g["dx_c"].to_numpy()
        D = dx[down].mean() - dx[up].mean()
        Dalb = g["dalb"].to_numpy()[down].mean() - g["dalb"].to_numpy()[up].mean()
        wdir_from = (np.degrees(np.arctan2(-u, -v)) + 360) % 360
        ueff = UEFF_FACTOR * np.hypot(u, v)
        Q = ueff * pt.column_kg_m2(D, "CH4") * 2 * BOX_HALF_Y
        rows.append({"target": name, "orbit": orbit, "D_ppb": D, "D_albedo": Dalb,
                     "wind_from_deg": wdir_from, "u10": np.hypot(u, v), "Q_kg_s": Q})
        rotated.append(pd.DataFrame({"x": x, "y": y, "dx_c": dx}))
    return pd.DataFrame(rows), (pd.concat(rotated) if rotated else pd.DataFrame())


def summarise(s):
    def one(d):
        if len(d) < 5:
            return np.nan, np.nan, np.nan, len(d)
        t, p = stats.ttest_1samp(d, 0.0, alternative="greater")
        return d.mean(), d.std(ddof=1) / np.sqrt(len(d)), p, len(d)
    south = s["wind_from_deg"].between(90, 270)
    m, se, p, n = one(s["D_ppb"])
    ms, _, ps, ns = one(s.loc[south, "D_ppb"])
    mn, _, pn, nn = one(s.loc[~south, "D_ppb"])
    ma, _, _, _ = one(s["D_albedo"])
    q = s["Q_kg_s"] * pt.KG_S_TO_T_H
    return {"n_overpasses": n, "D_ppb": m, "D_se": se, "p_one_sided": p,
            "D_monsoon_winds": ms, "p_monsoon": ps, "n_monsoon": ns,
            "D_harmattan_winds": mn, "p_harmattan": pn, "n_harmattan": nn,
            "D_albedo": ma, "Q_t_h": q.mean() if n >= 5 else np.nan,
            "Q_se_t_h": q.std(ddof=1) / np.sqrt(n) if n >= 5 else np.nan}


def plot_rotated(comps, name, max_panels=8):
    names = list(comps)[:max_panels]
    ncol = 4
    nrow = int(np.ceil(len(names) / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(4.2 * ncol, 4.0 * nrow), dpi=300, squeeze=False)
    edges = np.arange(-45e3, 45e3 + 1, 3e3)
    for ax, name in zip(axes.ravel(), names):
        r = comps[name]
        H, _, _ = np.histogram2d(r["y"], r["x"], bins=[edges, edges], weights=r["dx_c"])
        N, _, _ = np.histogram2d(r["y"], r["x"], bins=[edges, edges])
        with np.errstate(invalid="ignore"):
            M = H / N
        M[N < 10] = np.nan
        im = ax.imshow(M, origin="lower", extent=[-45, 45, -45, 45], cmap="RdBu_r", vmin=-10, vmax=10)
        zero_line(ax, axis="x", lw=0.8)
        zero_line(ax, lw=0.8)
        for sgn in (1, -1):
            ax.add_patch(plt.Rectangle((sgn * 5 if sgn > 0 else -35, -10), 30, 20, fill=False,
                                       ec="#111111", lw=0.8, ls="--" if sgn < 0 else "-"))
        ax.annotate("", xy=(40, -38), xytext=(20, -38), arrowprops=dict(arrowstyle="->", lw=1.2))
        ax.text(21, -34, "wind", fontsize=8)
        ax.set_title(name if len(name) < 40 else name[:38] + "…", fontsize=8.5, loc="left", fontweight="bold")
        ax.set_xlabel("downwind (km)", fontsize=8)
        ax.set_ylabel("crosswind (km)", fontsize=8)
        ax.tick_params(labelsize=7.5)
    for ax in axes.ravel()[len(names):]:
        ax.axis("off")
    cb = fig.colorbar(im, ax=axes.ravel().tolist(), shrink=0.6, pad=0.02)
    cb.set_label("mean XCH4 enhancement (ppb, artefact-corrected)", fontsize=8.5)
    save_figure(fig, name)


if __name__ == "__main__":
    style()
    winds = Winds()
    px = pd.read_parquet(os.path.join(COV_DIR, "tropomi_ch4_anomalies.parquet"))
    results, comps = [], {}
    for name, lat0, lon0 in targets():
        s, rot = wind_frame_samples(px, winds, name, lat0, lon0)
        if len(s) == 0:
            continue
        res = {"target": name, "lat": lat0, "lon": lon0, **summarise(s)}
        results.append(res)
        comps[name] = rot
    out = pd.DataFrame(results)
    out["real_source_test"] = np.where(
        (out["p_one_sided"] < 0.05) & (out["D_monsoon_winds"] > 0) & (out["D_harmattan_winds"] > 0),
        "PASS", "fail")
    pd.set_option("display.width", 250)
    cols = ["target", "n_overpasses", "D_ppb", "D_se", "p_one_sided", "D_monsoon_winds", "n_monsoon",
            "D_harmattan_winds", "n_harmattan", "D_albedo", "Q_t_h", "Q_se_t_h", "real_source_test"]
    print(out[cols].round(3).to_string(index=False))
    out.to_csv(os.path.join(COV_DIR, "tropomi_ch4_wind_test.csv"), index=False)
    order = list(out.sort_values("p_one_sided")["target"])
    plot_rotated({k: comps[k] for k in order}, "fig12_ch4_wind_rotated")
