"""
process_era5.py

Reduces the ERA5 monthly single-level means pulled by
download_era5_monthly.py (data/era5/era5_monthly_ghana.grib: 10 m u/v
wind, total cloud cover, total column water vapour on a 0.25 degree grid
over 4-12N, 4W-2E) to monthly means per GADM level-1 region and for Ghana
as a whole -- the same region x month x year unit Experiment 4 aggregates
the GHG soundings to, so the two can be joined on (region, year, month).

Weighting: several regions are only a handful of 0.25 degree cells across
(Greater Accra is ~3), so taking cells whose centre falls inside a region
would be coarse and could leave small regions with 0-1 cells. Instead each
cell is subsampled on a 10x10 point grid and weighted by the fraction of
those points inside the region, times cos(latitude) for true cell area.
The national mean uses the same weights summed over all regions.

Derived fields:
  wind_speed_of_mean = sqrt(u10^2 + v10^2) of the *monthly-mean* vector.
    This is the resultant (steadiness-weighted) wind, not the mean wind
    speed: it is smaller than the true mean speed whenever direction
    varies within the month. The true mean speed needs the
    `10m_wind_speed` variable, which isn't in the current download.
  wind_dir_from_deg: meteorological direction the resultant wind blows
    FROM (0 = N, 90 = E); north-easterly Harmattan ~ 45, south-westerly
    monsoon ~ 225.
    Use the regional rows for wind. In Dec-Feb the north has the
    north-easterly Harmattan (~35-47 deg) while the coast keeps a
    south-westerly sea breeze (~210-217 deg); the national-mean vector
    averages these away to a weak, meaningless ~85-155 deg.

Output:
  data/processed/covariates/era5_monthly_ghana.parquet
    level ("region" | "national"), region (NAME_1, or "Ghana"), year,
    month, u10_ms, v10_ms, wind_speed_of_mean_ms, wind_dir_from_deg,
    tcc_frac (0-1), tcwv_kgm2

Kept out of data/processed/ itself because experiment2 globs every
*.parquet there and expects sounding columns.
"""

import os
import sys
import numpy as np
import pandas as pd
import shapely

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.dirname(HERE)
GRIB_PATH = os.path.join(ROOT_DIR, "data", "era5", "era5_monthly_ghana.grib")
OUT_DIR = os.path.join(ROOT_DIR, "data", "processed", "covariates")

sys.path.insert(0, HERE)
from grib_support import ensure_eccodes_importable  # noqa: E402
from experiment3_regional_variation import load_ghana_regions  # noqa: E402

ensure_eccodes_importable()
import xarray as xr  # noqa: E402  (must follow ensure_eccodes_importable)

GRID_RES = 0.25
SUBSAMPLES = 10


def region_weights(lats, lons, regions):
    """(n_regions, n_lat, n_lon) area weights: in-region fraction x cos(lat)."""
    offs = (np.arange(SUBSAMPLES) + 0.5) / SUBSAMPLES * GRID_RES - GRID_RES / 2
    lat2, lon2 = np.meshgrid(lats, lons, indexing="ij")
    sub_lat = lat2[..., None, None] + offs[:, None]
    sub_lon = lon2[..., None, None] + offs[None, :]
    sub_lat, sub_lon = np.broadcast_arrays(sub_lat, sub_lon)
    flat_lat, flat_lon = sub_lat.ravel(), sub_lon.ravel()

    weights = np.zeros((len(regions), len(lats), len(lons)))
    claimed = np.zeros(flat_lat.size, dtype=bool)  # a border point counts toward one region only
    for i, (_, geom) in enumerate(regions):
        shapely.prepare(geom)
        hit = shapely.contains_xy(geom, flat_lon, flat_lat) & ~claimed
        claimed |= hit
        frac = hit.reshape(sub_lat.shape).mean(axis=(-2, -1))
        weights[i] = frac * np.cos(np.radians(lat2))
    return weights


def weighted_means(field, w):
    """field: (time, lat, lon); w: (lat, lon) -> (time,) weighted mean."""
    return np.einsum("tij,ij->t", field, w) / w.sum()


if __name__ == "__main__":
    ds = xr.open_dataset(GRIB_PATH, engine="cfgrib", backend_kwargs={"indexpath": ""})
    lats, lons = ds["latitude"].values, ds["longitude"].values
    times = pd.to_datetime(ds["time"].values)
    print(f"ERA5: {len(times)} months ({times[0]:%Y-%m} .. {times[-1]:%Y-%m}), "
          f"grid {len(lats)} x {len(lons)} at {GRID_RES} deg")

    regions = load_ghana_regions()
    names = [n for n, _ in regions]
    W = region_weights(lats, lons, regions)
    for name, w in zip(names, W):
        eff_cells = (w > 0).sum()
        print(f"  {name:15s} touches {eff_cells:3d} cells, {w.sum() / np.cos(np.radians(7.5)):5.1f} cell-equivalents")

    fields = {v: ds[v].values.astype("float64") for v in ("u10", "v10", "tcc", "tcwv")}
    if any(np.isnan(f).any() for f in fields.values()):
        sys.exit("NaNs in ERA5 fields -- unexpected for reanalysis; inspect the GRIB before continuing.")

    rows = []
    targets = [("region", n, w) for n, w in zip(names, W)] + [("national", "Ghana", W.sum(axis=0))]
    for level, name, w in targets:
        means = {v: weighted_means(f, w) for v, f in fields.items()}
        for t_i, t in enumerate(times):
            rows.append({
                "level": level, "region": name, "year": t.year, "month": t.month,
                "u10_ms": means["u10"][t_i], "v10_ms": means["v10"][t_i],
                "tcc_frac": means["tcc"][t_i], "tcwv_kgm2": means["tcwv"][t_i],
            })

    out = pd.DataFrame(rows)
    out["wind_speed_of_mean_ms"] = np.hypot(out["u10_ms"], out["v10_ms"])
    out["wind_dir_from_deg"] = (np.degrees(np.arctan2(-out["u10_ms"], -out["v10_ms"])) + 360) % 360
    out = out[["level", "region", "year", "month", "u10_ms", "v10_ms",
               "wind_speed_of_mean_ms", "wind_dir_from_deg", "tcc_frac", "tcwv_kgm2"]]
    out = out.sort_values(["level", "region", "year", "month"]).reset_index(drop=True)

    os.makedirs(OUT_DIR, exist_ok=True)
    out_path = os.path.join(OUT_DIR, "era5_monthly_ghana.parquet")
    out.to_parquet(out_path, index=False)

    nat = out[out["level"] == "national"]
    print("\nNational climatology (mean over years):")
    clim = nat.groupby("month")[["tcc_frac", "tcwv_kgm2", "wind_speed_of_mean_ms", "wind_dir_from_deg"]].mean()
    print(clim.round(2).to_string())
    print(f"\nRegional rows: {(out['level'] == 'region').sum()} "
          f"({len(names)} regions x {len(times)} months = {len(names) * len(times)})")
    print(f"Saved: {out_path}")
