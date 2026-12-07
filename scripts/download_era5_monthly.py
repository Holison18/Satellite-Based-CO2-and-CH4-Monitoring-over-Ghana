"""
download_era5_monthly.py

Pulls ERA5 monthly-averaged single-level fields (cloud cover, 10m wind
components, total column water vapour) for a Ghana bounding box,
2019-2026, to explain the seasonal QC-retention pattern found in
Experiment 2 and the regional concentration differences found in
Experiment 4.

Dataset: reanalysis-era5-single-levels-monthly-means, product_type
monthly_averaged_reanalysis (the plain monthly mean, not the
by-hour-of-day variant). This is the pre-aggregated product -- a single
request for the full 2019-2026 record is small (~a few MB), no chunking
needed, unlike the raw hourly dataset.

Requires a free Copernicus CDS account and API key configured in
~/.cdsapirc (https://cds.climate.copernicus.eu/how-to-api) before this
will run -- not attempted here without it.

Output format is GRIB (CDS-native for this dataset); reading it back
needs `cfgrib` (added to requirements.txt), which wraps the `eccodes` C
library. On Windows, `eccodes` alone doesn't bundle a working binary --
call `grib_support.ensure_eccodes_importable()` (this directory) before
`import cfgrib` / `xarray.open_dataset(..., engine="cfgrib")` anywhere
this is processed, or it will fail with "Cannot find the ecCodes
library". Verified working with this fix in place (2026-09-23).
"""

import os
import cdsapi

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.dirname(HERE)
OUT_DIR = os.path.join(ROOT_DIR, "data", "era5")
ENV_PATH = os.path.join(ROOT_DIR, ".env")


def load_env(path):
    """Same minimal .env parser used by sync_s5p.py / download_gosat2.py --
    never commit real credentials; this only reads the gitignored .env."""
    env = {}
    if not os.path.isfile(path):
        return env
    with open(path, encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#") or "=" not in line:
                continue
            key, value = line.split("=", 1)
            env[key.strip()] = value.strip()
    return env

dataset = "reanalysis-era5-single-levels-monthly-means"
request = {
    "product_type": ["monthly_averaged_reanalysis"],
    "variable": [
        "10m_u_component_of_wind",
        "10m_v_component_of_wind",
        "total_cloud_cover",
        "total_column_water_vapour",
    ],
    "year": ["2019", "2020", "2021", "2022", "2023", "2024", "2025", "2026"],
    "month": ["01", "02", "03", "04", "05", "06", "07", "08", "09", "10", "11", "12"],
    "time": ["00:00"],  # required by this dataset's schema even for the monthly mean
    "data_format": "grib",
    "download_format": "unarchived",
    "area": [12, -4, 4, 2],  # North, West, South, East -- Ghana + padding
}

if __name__ == "__main__":
    env = {**load_env(ENV_PATH), **os.environ}
    if "CDSAPI_URL" in env:
        os.environ["CDSAPI_URL"] = env["CDSAPI_URL"]
    if "CDSAPI_KEY" in env:
        os.environ["CDSAPI_KEY"] = env["CDSAPI_KEY"]

    os.makedirs(OUT_DIR, exist_ok=True)
    out_path = os.path.join(OUT_DIR, "era5_monthly_ghana.grib")
    client = cdsapi.Client()
    client.retrieve(dataset, request).download(out_path)
    print(f"Saved: {out_path}")
