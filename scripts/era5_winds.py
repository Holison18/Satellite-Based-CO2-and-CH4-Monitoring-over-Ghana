"""
era5_winds.py

Reads the hourly ERA5 winds fetched by download_era5_hourly_winds.py and
returns, for any (time, lat, lon), the three wind estimates of the JRC
report's wind ensemble (Graziosi & Manca, 2025, sec. 2.2):
  u10/v10   : 10 m wind
  u100/v100 : 100 m wind
  upl/vpl   : mean wind over the 1000-750 hPa pressure levels
Values are taken from the nearest hour and bilinearly interpolated in space.
"""

import os
import sys
import glob
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.dirname(HERE)
HOURLY_DIR = os.path.join(ROOT_DIR, "data", "era5", "hourly")

sys.path.insert(0, HERE)
from grib_support import ensure_eccodes_importable  # noqa: E402
ensure_eccodes_importable()
import xarray as xr  # noqa: E402  (must follow ensure_eccodes_importable)


def _open(pattern):
    files = sorted(glob.glob(os.path.join(HOURLY_DIR, pattern)))
    if not files:
        return None
    parts = []
    for f in files:
        ds = xr.open_dataset(f, engine="cfgrib", backend_kwargs={"indexpath": ""})
        if "isobaricInhPa" in ds.dims:
            ds = ds.rename({"isobaricInhPa": "pressure_level"})
        ds = ds.drop_vars([v for v in ("number", "step", "surface", "valid_time",
                                       "heightAboveGround") if v in ds.variables], errors="ignore")
        if "time" not in ds.dims:
            ds = ds.expand_dims("time")
        parts.append(ds)
    ds = xr.concat(parts, dim="time")
    return ds.sortby("time").drop_duplicates("time").sortby("latitude")  # ERA5 stores lat N->S


class Winds:
    def __init__(self):
        sl = [d for d in (_open("sl_*.grib"), _open("sam_sl_*.grib")) if d is not None]
        pl = [d for d in (_open("pl_*.grib"), _open("sam_pl_*.grib")) if d is not None]
        if not sl or not pl:
            raise FileNotFoundError(f"hourly ERA5 files missing in {HOURLY_DIR}")
        self.sl = xr.concat(sl, dim="time").sortby("time").drop_duplicates("time").load()
        p = xr.concat(pl, dim="time").sortby("time").drop_duplicates("time")
        self.pl = p[["u", "v"]].mean("pressure_level").load()
        self.times = pd.DatetimeIndex(self.sl["time"].values)
        self.pl_times = pd.DatetimeIndex(self.pl["time"].values)

    def at(self, time, lat, lon, max_dt_hours=1.0):
        """Dict of wind components (m/s) at one time and point(s); NaN if no
        ERA5 hour within max_dt_hours."""
        t = pd.Timestamp(time)
        i = self.times.get_indexer([t], method="nearest")[0]
        j = self.pl_times.get_indexer([t], method="nearest")[0]
        lat = xr.DataArray(np.atleast_1d(lat), dims="p")
        lon = xr.DataArray(np.atleast_1d(lon), dims="p")
        out = {}
        if abs(self.times[i] - t) <= pd.Timedelta(hours=max_dt_hours):
            s = self.sl.isel(time=i).interp(latitude=lat, longitude=lon)
            for k in ("u10", "v10", "u100", "v100"):
                out[k] = s[k].values
        else:
            for k in ("u10", "v10", "u100", "v100"):
                out[k] = np.full(lat.size, np.nan)
        if abs(self.pl_times[j] - t) <= pd.Timedelta(hours=max_dt_hours):
            s = self.pl.isel(time=j).interp(latitude=lat, longitude=lon)
            out["upl"], out["vpl"] = s["u"].values, s["v"].values
        else:
            out["upl"] = out["vpl"] = np.full(lat.size, np.nan)
        return out


def ensemble(w):
    """(u, v) for each of the three JRC wind estimates, as a list of tuples."""
    return [(w["u10"], w["v10"]), (w["u100"], w["v100"]), (w["upl"], w["vpl"])]
