"""
extract_tropomi_scenes.py

Re-extracts TROPOMI CH4 L2 granules (data/S5P_CH4_HiR/) as *scenes* for the
hotspot work (Experiment 7), keeping what the Ghana-clipped parquet from
ghg_pipeline.py drops:

  - a padded box (3.5-12.5N, 4.5W-2.5E) instead of the Ghana polygon, so
    background and plume detection near the border have pixels on both sides
  - scanline / ground_pixel indices and the 4 pixel corners, so each overpass
    can be treated as an image (plume detection needs pixel neighbours)
  - the retrieval diagnostics TROPOMI plume papers use to reject artefacts
    (Schuit et al., 2023; Lorente et al., 2021): SWIR surface albedo, SWIR
    aerosol optical thickness, surface altitude, SWIR chi-square, VIIRS SWIR
    cloud fraction
  - every retrieved pixel with its qa_value (QC is applied downstream)

Duplicate orbits. The archive mixes RPRO, OFFL and NRTI processing of the
same orbit (39 orbits appear in more than one stream). Keeping both would
double-count those overpasses in any multi-year average, so one stream is
kept per orbit, preferring RPRO > OFFL > NRTI (reprocessed = most consistent
processor version).

Output: data/processed/tropomi_scenes/orbit_<orbit>.parquet, one file per
orbit (several granules of an orbit are concatenated). Kept out of
data/processed/ itself because experiment2 globs every *.parquet there.
Re-running skips orbits already written.

Usage: python scripts/extract_tropomi_scenes.py [n_workers]
"""

import os
import re
import sys
import glob
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np
import pandas as pd
import netCDF4 as nc

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.dirname(HERE)
RAW_DIR = os.path.join(ROOT_DIR, "data", "S5P_CH4_HiR")
OUT_DIR = os.path.join(ROOT_DIR, "data", "processed", "tropomi_scenes")

BOX = dict(lat_min=3.5, lat_max=12.5, lon_min=-4.5, lon_max=2.5)
STREAM_PRIORITY = {"RPRO": 0, "OFFL": 1, "NRTI": 2}
FNAME_RE = re.compile(r"S5P_(\w{4})_L2__CH4____(\d{8}T\d{6})_(\d{8}T\d{6})_(\d{5})_(\d{2})_(\d{6})_")

DETAILED = "PRODUCT/SUPPORT_DATA/DETAILED_RESULTS"
INPUT = "PRODUCT/SUPPORT_DATA/INPUT_DATA"
GEO = "PRODUCT/SUPPORT_DATA/GEOLOCATIONS"
FIELDS = {
    "xch4": "PRODUCT/methane_mixing_ratio_bias_corrected",
    "xch4_precision": "PRODUCT/methane_mixing_ratio_precision",
    "qa": "PRODUCT/qa_value",
    "albedo_swir": f"{DETAILED}/surface_albedo_SWIR",
    "aot_swir": f"{DETAILED}/aerosol_optical_thickness_SWIR",
    "chi2_swir": f"{DETAILED}/chi_square_SWIR",
    "surface_altitude": f"{INPUT}/surface_altitude",
    "cloud_frac_swir": f"{INPUT}/cloud_fraction_VIIRS_SWIR_IFOV",
    "sza": f"{GEO}/solar_zenith_angle",
}


def select_files():
    """One processing stream per orbit; returns {orbit: [paths]}."""
    by_orbit = defaultdict(list)
    for f in glob.glob(os.path.join(RAW_DIR, "*.nc")):
        m = FNAME_RE.match(os.path.basename(f))
        if m:
            by_orbit[m.group(4)].append((STREAM_PRIORITY.get(m.group(1), 9), m.group(1), m.group(6), f))
    chosen = {}
    for orbit, items in by_orbit.items():
        best = min(p for p, *_ in items)
        chosen[orbit] = sorted(f for p, _, _, f in items if p == best)
    return chosen


def read_granule(path):
    ds = nc.Dataset(path)
    ds.set_auto_mask(True)
    lat = ds["PRODUCT/latitude"][0].filled(np.nan)
    lon = ds["PRODUCT/longitude"][0].filled(np.nan)
    inbox = ((lat >= BOX["lat_min"]) & (lat <= BOX["lat_max"])
             & (lon >= BOX["lon_min"]) & (lon <= BOX["lon_max"]))
    rows = np.flatnonzero(inbox.any(axis=1))
    if rows.size == 0:
        ds.close()
        return None
    s0, s1 = rows[0], rows[-1] + 1
    sl = slice(s0, s1)
    out = {"scanline": np.repeat(np.arange(s0, s1), lat.shape[1]),
           "ground_pixel": np.tile(np.arange(lat.shape[1]), s1 - s0),
           "lat": lat[sl].ravel(), "lon": lon[sl].ravel()}
    for name, var in FIELDS.items():
        out[name] = np.asarray(ds[var][0, sl].astype("float64").filled(np.nan)).ravel()
    for k, var in (("lat_c", f"{GEO}/latitude_bounds"), ("lon_c", f"{GEO}/longitude_bounds")):
        b = ds[var][0, sl].filled(np.nan).reshape(-1, 4)
        for c in range(4):
            out[f"{k}{c}"] = b[:, c]
    t = pd.to_datetime(np.array(ds["PRODUCT/time_utc"][0, sl]), utc=True).tz_localize(None)
    out["time"] = np.repeat(t.to_numpy(), lat.shape[1])
    ds.close()
    df = pd.DataFrame(out)
    keep = (inbox[sl].ravel()) & np.isfinite(df["xch4"].to_numpy())
    return df[keep]


def process_orbit(orbit, paths):
    out_path = os.path.join(OUT_DIR, f"orbit_{orbit}.parquet")
    if os.path.isfile(out_path):
        return orbit, -1
    parts = []
    for p in paths:
        g = read_granule(p)
        if g is not None and len(g):
            g["granule"] = os.path.basename(p)
            parts.append(g)
    df = pd.concat(parts, ignore_index=True) if parts else pd.DataFrame()
    df["orbit"] = int(orbit)
    df.to_parquet(out_path, index=False)  # written even if empty, so re-runs skip it
    return orbit, len(df)


if __name__ == "__main__":
    n_workers = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    os.makedirs(OUT_DIR, exist_ok=True)
    chosen = select_files()
    print(f"{len(chosen)} orbits, {sum(len(v) for v in chosen.values())} granules selected")
    done = 0
    with ProcessPoolExecutor(n_workers) as ex:
        futs = [ex.submit(process_orbit, o, p) for o, p in chosen.items()]
        for f in as_completed(futs):
            orbit, n = f.result()
            done += 1
            if done % 100 == 0 or done == len(futs):
                print(f"  {done}/{len(futs)} orbits", flush=True)
    print("Done:", OUT_DIR)
