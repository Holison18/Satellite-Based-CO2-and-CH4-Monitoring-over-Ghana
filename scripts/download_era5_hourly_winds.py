"""
download_era5_hourly_winds.py

Hourly ERA5 winds at satellite overpass times, for the plume / hotspot
quantification in Experiments 7-8. The monthly means from
download_era5_monthly.py can't be used there: every data-driven point-source
method (GPI, CSF, IME -- Graziosi & Manca 2025, JRC140914; Kuhlmann et al.
2024; Nassar et al. 2022) multiplies the plume signal by the wind at the
moment of the overpass.

Following the JRC report's wind ensemble, three wind estimates are fetched,
whose spread is used as the wind uncertainty:
  - 10 m wind (u10, v10)                 -- single levels
  - 100 m wind (u100, v100)              -- single levels
  - 1000-750 hPa layer winds (u, v)      -- pressure levels, averaged downstream

Times:
  - every day 2019-01-01 .. 2026-09-30 at 13 UTC. TROPOMI crosses Ghana at
    12-14 UTC (86% of QA-passed pixels in the 13 UTC hour) and OCO-2 at
    13 UTC; era5_winds.py takes the nearest hour within +-1 h, so one hour
    per day covers every overpass. (Ghana is UTC+0.)
  - OCO-3 SAM dates at 06-17 UTC (ISS precession puts OCO-3 overpasses
    anywhere in daylight)
Pressure levels: 1000, 950, 900, 850, 800, 750 hPa (enough for the layer mean).

Area: 12.5N, 4.5W, 3.5S, 2.5E -- the same padded box as
extract_tropomi_scenes.py. Output: GRIB (the dataset's native format; a
yearly NetCDF request was rejected by CDS as too large) under
data/era5/hourly/, one file per request. A request CDS still rejects as too
large is split into monthly requests automatically. Existing files are
skipped, so the script can be re-run. Needs CDSAPI_URL / CDSAPI_KEY in .env
(same as download_era5_monthly.py).
"""

import os
import sys
from collections import defaultdict

import cdsapi
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.dirname(HERE)
OUT_DIR = os.path.join(ROOT_DIR, "data", "era5", "hourly")
sys.path.insert(0, HERE)
from download_era5_monthly import load_env, ENV_PATH  # noqa: E402

AREA = [12.5, -4.5, 3.5, 2.5]
LEVELS = ["750", "800", "850", "900", "950", "1000"]
OVERPASS_HOURS = ["13:00"]
SAM_HOURS = [f"{h:02d}:00" for h in range(6, 18)]
YEARS = range(2019, 2027)


def requests():
    """(filename, dataset, request) tuples."""
    out = []
    for y in YEARS:
        months = [f"{m:02d}" for m in range(1, 13 if y < 2026 else 10)]
        common = {"product_type": ["reanalysis"], "year": [str(y)], "month": months,
                  "day": [f"{d:02d}" for d in range(1, 32)], "time": OVERPASS_HOURS,
                  "area": AREA, "data_format": "grib", "download_format": "unarchived"}
        out.append((f"sl_{y}.grib", "reanalysis-era5-single-levels",
                    {**common, "variable": ["10m_u_component_of_wind", "10m_v_component_of_wind",
                                            "100m_u_component_of_wind", "100m_v_component_of_wind"]}))
        out.append((f"pl_{y}.grib", "reanalysis-era5-pressure-levels",
                    {**common, "variable": ["u_component_of_wind", "v_component_of_wind"],
                     "pressure_level": LEVELS}))

    oco3 = pd.read_parquet(os.path.join(ROOT_DIR, "data", "processed", "OCO-3_CO2_ghana.parquet"),
                           columns=["time", "operation_mode"])
    sam_days = sorted(pd.to_datetime(oco3.loc[oco3["operation_mode"] == 4, "time"]).dt.normalize().unique())
    by_month = defaultdict(list)
    for d in sam_days:
        by_month[(d.year, d.month)].append(f"{d.day:02d}")
    for (y, m), days in sorted(by_month.items()):
        common = {"product_type": ["reanalysis"], "year": [str(y)], "month": [f"{m:02d}"],
                  "day": days, "time": SAM_HOURS, "area": AREA,
                  "data_format": "grib", "download_format": "unarchived"}
        out.append((f"sam_sl_{y}{m:02d}.grib", "reanalysis-era5-single-levels",
                    {**common, "variable": ["10m_u_component_of_wind", "10m_v_component_of_wind",
                                            "100m_u_component_of_wind", "100m_v_component_of_wind"]}))
        out.append((f"sam_pl_{y}{m:02d}.grib", "reanalysis-era5-pressure-levels",
                    {**common, "variable": ["u_component_of_wind", "v_component_of_wind"],
                     "pressure_level": LEVELS}))
    return out


if __name__ == "__main__":
    env = {**load_env(ENV_PATH), **os.environ}
    for k in ("CDSAPI_URL", "CDSAPI_KEY"):
        if k in env:
            os.environ[k] = env[k]
    os.makedirs(OUT_DIR, exist_ok=True)
    client = cdsapi.Client(quiet=True)
    reqs = requests()
    print(f"{len(reqs)} requests")
    def fetch(fname, dataset, req):
        path = os.path.join(OUT_DIR, fname)
        if os.path.isfile(path):
            return
        try:
            client.retrieve(dataset, req).download(path + ".part")
            os.replace(path + ".part", path)
        except Exception as e:  # CDS rejects over-large requests; split by month
            if "too large" not in str(e) or len(req["month"]) == 1:
                raise
            print(f"    {fname} too large -> splitting into {len(req['month'])} months", flush=True)
            stem, ext = os.path.splitext(fname)
            for m in req["month"]:
                fetch(f"{stem}_{m}{ext}", dataset, {**req, "month": [m]})

    # --sam-only: just the OCO-3 SAM-day files (all Experiment 8B needs)
    args = [a for a in sys.argv[1:] if a != "--sam-only"]
    if "--sam-only" in sys.argv:
        reqs = [r for r in reqs if r[0].startswith("sam_")]
        print(f"  --sam-only: {len(reqs)} SAM-day requests")
    # optional sharding for parallel workers: python ... <shard> <n_shards>
    shard, n_shards = (int(args[0]), int(args[1])) if len(args) == 2 else (0, 1)
    for i, (fname, dataset, req) in enumerate(reqs, 1):
        if (i - 1) % n_shards != shard:
            continue
        print(f"[{i}/{len(reqs)}] {fname}", flush=True)
        fetch(fname, dataset, req)
    print("Done:", OUT_DIR)
