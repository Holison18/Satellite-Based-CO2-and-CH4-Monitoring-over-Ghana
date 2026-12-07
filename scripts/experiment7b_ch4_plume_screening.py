"""
experiment7b_ch4_plume_screening.py

Experiment 7B: can the JRC single-image approach (Graziosi & Manca, 2025,
JRC140914) be applied to CH4 over Ghana? Every TROPOMI overpass is screened
for plumes exactly as the report describes, surviving candidates are
quantified with IME and CSF, and each overpass gets a detection limit so
the answer is quantitative rather than "nothing found".

Per scene (orbit), on the native TROPOMI pixel grid (scanline x ground pixel):
  1. Plume detection (report sec. 2.3; Kuhlmann et al., 2019): background =
     median filter (15 x 15 pixels, ~100 km) of QA > 0.5 XCH4; residual r =
     XCH4 - background; noise sigma = robust SD of r over the scene; local
     mean of r over a 3 x 3 neighbourhood (n valid pixels);
     z = mean / (sigma / sqrt(n)); pixels with z >= z_q (q = 0.99, z = 2.33)
     are plume pixels; connected groups of >= 8 pixels are candidates.
  2. Artefact screening, using the features Schuit et al. (2023) found most
     discriminating: correlation of XCH4 with SWIR albedo in the 21 x 21
     pixel window around the candidate; mean albedo and aerosol contrast of
     the candidate; share of candidate pixels over or within ~10 km of water
     (MODIS mask from Experiment 7A); and, for elongated candidates
     (axis ratio >= 1.5), whether the long axis lies within 45 deg of the
     ERA5 10 m wind. Candidates failing any test are kept in the table,
     labelled with the reason.
  3. Quantification of survivors (report sec. 2.4): IME with L = sqrt(plume
     area) and CSF on 7 km downwind transects (+-30 km crosswind), each run
     with the three JRC winds (10 m, 100 m, 1000-750 hPa mean); the result is
     the mean and the SD across winds. GPI is not run (needs a prior per
     source).
  4. Detection limit per scene: plume_tools.min_detectable with the scene's
     noise, the scene-mean 10 m wind (Ueff = 0.59 U10, Schuit et al., 2023)
     and a 5.5 km pixel width.

Outputs
  - data/processed/covariates/tropomi_ch4_plume_candidates.csv
  - data/processed/covariates/tropomi_ch4_scene_detection_limits.csv
  - figures/fig11_ch4_detection_limits.png + .svg
"""

import os
import sys
import glob
import warnings
import numpy as np
import pandas as pd
from scipy import ndimage, stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.dirname(HERE)
SCENE_DIR = os.path.join(ROOT_DIR, "data", "processed", "tropomi_scenes")
COV_DIR = os.path.join(ROOT_DIR, "data", "processed", "covariates")

sys.path.insert(0, ROOT_DIR)
sys.path.insert(0, HERE)
from figstyle import save_figure  # noqa: E402
import plume_tools as pt  # noqa: E402
from era5_winds import Winds, ensemble  # noqa: E402
from experiment5_weather_drivers import style, tidy  # noqa: E402

QA_MIN = 0.5
MIN_SCENE_PIXELS = 200
BG_WIN = 15
Z_Q = stats.norm.ppf(0.99)
MIN_PLUME_PX = 8
CORR_WIN = 21
MAX_ALB_CORR = 0.5
MAX_CONTRAST = 0.02
MAX_WATER = 0.5
MAX_ANGLE = 45.0
UEFF_FACTOR = 0.59                 # Schuit et al. (2023): Ueff = 0.59 * U10
PIXEL_WIDTH_M = 5500.0
GHANA_BOX = (4.6, 11.3, -3.4, 1.4)   # candidates must be centred here


def load_water():
    z = np.load(os.path.join(COV_DIR, "tropomi_ch4_oversampled.npz"))
    return z["water"], float(z["lon0"]), float(z["lat0"]), float(z["res"])


def water_lookup(lat, lon, water, lon0, lat0, res):
    near = ndimage.binary_dilation(np.nan_to_num(water) > 0.5, iterations=int(0.1 / res))
    ii = np.clip(((lon - lon0) / res).astype(int), 0, water.shape[1] - 1)
    jj = np.clip(((lat - lat0) / res).astype(int), 0, water.shape[0] - 1)
    return near[jj, ii]


def to_image(df, col):
    s0, p0 = df["scanline"].min(), df["ground_pixel"].min()
    img = np.full((df["scanline"].max() - s0 + 1, df["ground_pixel"].max() - p0 + 1), np.nan)
    img[df["scanline"] - s0, df["ground_pixel"] - p0] = df[col].to_numpy()
    return img, s0, p0


def robust_sd(a):
    a = a[np.isfinite(a)]
    return 1.4826 * np.median(np.abs(a - np.median(a))) if a.size else np.nan


def axis_ratio_and_angle(x, y):
    """Elongation (major/minor SD) and major-axis direction (deg, math convention)."""
    c = np.cov(np.vstack([x - x.mean(), y - y.mean()]))
    evals, evecs = np.linalg.eigh(c)
    major = evecs[:, 1]
    ratio = np.sqrt(evals[1] / max(evals[0], 1e-12))
    return ratio, np.degrees(np.arctan2(major[1], major[0]))


def screen_scene(df, winds, water_args):
    df = df[(df["qa"] > QA_MIN) & np.isfinite(df["xch4"])].reset_index(drop=True)
    if len(df) < MIN_SCENE_PIXELS:
        return None, []
    x, s0, p0 = to_image(df, "xch4")
    alb, _, _ = to_image(df, "albedo_swir")
    aot, _, _ = to_image(df, "aot_swir")
    lat, _, _ = to_image(df, "lat")
    lon, _, _ = to_image(df, "lon")
    alt, _, _ = to_image(df, "surface_altitude")
    bg = ndimage.generic_filter(x, np.nanmedian, size=BG_WIN, mode="constant", cval=np.nan)
    r = x - bg
    sigma = robust_sd(r)
    valid = np.isfinite(r).astype(float)
    k = np.ones((3, 3))
    n = ndimage.convolve(valid, k, mode="constant")
    s = ndimage.convolve(np.nan_to_num(r), k, mode="constant")
    with np.errstate(invalid="ignore", divide="ignore"):
        z = (s / n) / (sigma / np.sqrt(n))
    mask = (z >= Z_Q) & np.isfinite(r)
    lab, nlab = ndimage.label(mask, structure=np.ones((3, 3)))
    alb_bg = ndimage.generic_filter(alb, np.nanmedian, size=BG_WIN, mode="constant", cval=np.nan)
    aot_bg = ndimage.generic_filter(aot, np.nanmedian, size=BG_WIN, mode="constant", cval=np.nan)

    t_mid = df["time"].iloc[len(df) // 2]
    lat_c = np.nanmean(df["lat"])
    lon_c = np.nanmean(df["lon"])
    w_scene = winds.at(t_mid, lat_c, lon_c)
    u10 = float(np.hypot(w_scene["u10"], w_scene["v10"])[0])
    q_min = pt.min_detectable(sigma, "CH4", UEFF_FACTOR * u10, PIXEL_WIDTH_M)
    scene = {"orbit": int(df["orbit"].iloc[0]), "time": t_mid, "n_pixels": len(df),
             "sigma_ppb": sigma, "u10_ms": u10, "q_min_t_h": q_min * pt.KG_S_TO_T_H, "n_candidates": 0}

    cands = []
    for kk in range(1, nlab + 1):
        m = lab == kk
        if m.sum() < MIN_PLUME_PX:
            continue
        clat, clon = np.nanmean(lat[m]), np.nanmean(lon[m])
        if not (GHANA_BOX[0] <= clat <= GHANA_BOX[1] and GHANA_BOX[2] <= clon <= GHANA_BOX[3]):
            continue
        jj, ii = np.nonzero(m)
        j0, j1 = max(jj.mean() - CORR_WIN // 2, 0), jj.mean() + CORR_WIN // 2 + 1
        i0, i1 = max(ii.mean() - CORR_WIN // 2, 0), ii.mean() + CORR_WIN // 2 + 1
        win = (slice(int(j0), int(j1)), slice(int(i0), int(i1)))
        wx, wa = x[win].ravel(), alb[win].ravel()
        ok = np.isfinite(wx) & np.isfinite(wa)
        corr_alb = np.corrcoef(wx[ok], wa[ok])[0, 1] if ok.sum() > 10 else np.nan
        w = winds.at(t_mid, clat, clon)
        u, v = float(w["u10"][0]), float(w["v10"][0])
        px_x, px_y = pt._local_xy(lat[m], lon[m], clat, clon)
        ratio, ang = axis_ratio_and_angle(px_x, px_y)
        wind_ang = np.degrees(np.arctan2(v, u))
        dang = abs((ang - wind_ang + 90) % 180 - 90)
        frac_water = float(water_lookup(lat[m], lon[m], *water_args).mean())
        c = {"orbit": scene["orbit"], "time": t_mid, "lat": clat, "lon": clon, "n_px": int(m.sum()),
             "mean_enh_ppb": float(np.nanmean(r[m])), "max_z": float(np.nanmax(z[m])),
             "corr_albedo": corr_alb, "d_albedo": float(np.nanmean(alb[m] - alb_bg[m])),
             "d_aot": float(np.nanmean(aot[m] - aot_bg[m])), "frac_near_water": frac_water,
             "axis_ratio": ratio, "angle_to_wind_deg": dang, "u10_ms": float(np.hypot(u, v))}
        reasons = []
        if np.isfinite(corr_alb) and abs(corr_alb) > MAX_ALB_CORR:
            reasons.append("albedo-correlated")
        if abs(c["d_albedo"]) > MAX_CONTRAST:
            reasons.append("albedo contrast")
        if abs(c["d_aot"]) > MAX_CONTRAST:
            reasons.append("aerosol contrast")
        if frac_water > MAX_WATER:
            reasons.append("water edge")
        if ratio >= 1.5 and dang > MAX_ANGLE:
            reasons.append("not wind-aligned")
        c["rejected_because"] = "; ".join(reasons)

        if not reasons:
            # quantify with the three JRC winds
            dc = pt.column_kg_m2(r[m], "CH4", alt[m])
            sel = df.set_index(["scanline", "ground_pixel"]).loc[
                list(zip(jj + s0, ii + p0)), [f"lat_c{i}" for i in range(4)] + [f"lon_c{i}" for i in range(4)]]
            area = pt.pixel_area_m2(sel[[f"lat_c{i}" for i in range(4)]].to_numpy(),
                                    sel[[f"lon_c{i}" for i in range(4)]].to_numpy())
            all_ok = np.isfinite(r)
            dc_all = pt.column_kg_m2(r[all_ok], "CH4", np.nan_to_num(alt[all_ok]))
            area_all = np.full(dc_all.shape, np.nanmedian(area))
            ime, csf = [], []
            for uu, vv in ensemble(w):
                uu, vv = float(uu[0]), float(vv[0])
                spd = np.hypot(uu, vv)
                ime.append(pt.ime_rate(dc, area, spd))
                xw, yw = pt.to_wind_frame(lat[all_ok], lon[all_ok], clat, clon, uu, vv)
                xm, _ = pt.to_wind_frame(lat[m], lon[m], clat, clon, uu, vv)
                q, _ = pt.csf_rate(xw, yw, dc_all, area_all, spd, (xm.min(), xm.max() + 7000),
                                   7000.0, 30000.0)
                csf.append(q)
            c["ime_t_h"] = np.nanmean(ime) * pt.KG_S_TO_T_H
            c["ime_sd_t_h"] = np.nanstd(ime) * pt.KG_S_TO_T_H
            c["csf_t_h"] = np.nanmean(csf) * pt.KG_S_TO_T_H
            c["csf_sd_t_h"] = np.nanstd(csf) * pt.KG_S_TO_T_H
        cands.append(c)
    scene["n_candidates"] = len(cands)
    return scene, cands


def plot_limits(scenes, cands, name):
    fig, axes = plt.subplots(1, 2, figsize=(13, 4.6), dpi=300)
    ax = axes[0]
    q = scenes["q_min_t_h"].dropna()
    ax.hist(q.clip(upper=30), bins=np.arange(0, 31, 1), color="#388A12", edgecolor="white")
    ax.axvline(q.median(), color="#1C2833", lw=1.5, linestyle="--")
    ax.text(q.median() + 0.4, ax.get_ylim()[1] * 0.9, f"median {q.median():.1f} t/h", fontsize=9)
    ax.axvspan(0.4, 2.7, color="#D5595F", alpha=0.18, lw=0)
    ax.text(0.5, ax.get_ylim()[1] * 0.75, "GHGSat-detected\nAfrican dumpsites\n0.4–2.7 t/h", fontsize=8,
            color="#7B241C")
    ax.set_xlabel("Single-overpass CH4 detection limit (t/h; values > 30 shown at 30)", fontsize=9.5)
    ax.set_ylabel("TROPOMI overpasses", fontsize=9.5)
    ax.set_title("(a) Detection limit per Ghana overpass", loc="left", fontsize=10.5, fontweight="bold")
    tidy(ax)

    ax = axes[1]
    counts = cands["rejected_because"].replace("", "passed all tests").str.split("; ").explode().value_counts()
    ax.barh(counts.index[::-1], counts.values[::-1], color="#1268CE", height=0.6)
    for i, vv in enumerate(counts.values[::-1]):
        ax.text(vv, i, f" {vv}", va="center", fontsize=8.5)
    ax.set_xlabel("Candidates (a candidate can fail several tests)", fontsize=9.5)
    ax.set_title(f"(b) Screening outcome of {len(cands)} z-test candidates", loc="left",
                 fontsize=10.5, fontweight="bold")
    tidy(ax)
    fig.tight_layout()
    save_figure(fig, name)


if __name__ == "__main__":
    warnings.filterwarnings("ignore", category=RuntimeWarning)
    style()
    winds = Winds()
    water_args = load_water()
    scenes, cands = [], []
    files = sorted(glob.glob(os.path.join(SCENE_DIR, "orbit_*.parquet")))
    for k, f in enumerate(files, 1):
        df = pd.read_parquet(f)
        if len(df) == 0:
            continue
        s, c = screen_scene(df, winds, water_args)
        if s is not None:
            scenes.append(s)
            cands.extend(c)
        if k % 500 == 0:
            print(f"  {k}/{len(files)} orbits, {len(cands)} candidates so far", flush=True)
    scenes = pd.DataFrame(scenes)
    cands = pd.DataFrame(cands)
    scenes.to_csv(os.path.join(COV_DIR, "tropomi_ch4_scene_detection_limits.csv"), index=False)
    cands.to_csv(os.path.join(COV_DIR, "tropomi_ch4_plume_candidates.csv"), index=False)

    print(f"\nScenes screened: {len(scenes)}; candidates (z >= {Z_Q:.2f}, >= {MIN_PLUME_PX} px, "
          f"centred in Ghana): {len(cands)}")
    q = scenes["q_min_t_h"]
    print(f"Detection limit (t/h): median {q.median():.1f}, 10th pct {q.quantile(0.1):.1f}, "
          f"90th pct {q.quantile(0.9):.1f}; scene noise median {scenes['sigma_ppb'].median():.1f} ppb, "
          f"U10 median {scenes['u10_ms'].median():.1f} m/s")
    print(f"Overpasses with detection limit below 2.7 t/h (largest GHGSat-detected African dumpsite): "
          f"{(q < 2.7).sum()} ({(q < 2.7).mean():.1%})")
    if len(cands):
        print("\nRejection reasons:")
        print(cands["rejected_because"].replace("", "PASSED").str.split("; ").explode().value_counts().to_string())
        surv = cands[cands["rejected_because"] == ""]
        if len(surv):
            pd.set_option("display.width", 250)
            print("\nSurvivors:")
            print(surv[["time", "lat", "lon", "n_px", "mean_enh_ppb", "max_z", "corr_albedo", "axis_ratio",
                        "angle_to_wind_deg", "u10_ms", "ime_t_h", "ime_sd_t_h", "csf_t_h", "csf_sd_t_h"]]
                  .round(2).to_string(index=False))
    plot_limits(scenes, cands, "fig11_ch4_detection_limits")
