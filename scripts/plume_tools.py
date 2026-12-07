"""
plume_tools.py

Data-driven point-source quantification used in Experiments 7-8, following
the JRC report (Graziosi & Manca, 2025, JRC140914, sec. 2.3-2.4) and the
papers it builds on (Varon et al., 2018; Kuhlmann et al., 2019, 2024;
Schuit et al., 2023; Nassar et al., 2022):

  column_kg_m2   dry-air mole-fraction enhancement -> gas mass column
  pixel_area_m2  footprint area from the 4 L2 corner coordinates
  to_wind_frame  rotate points into (x = downwind, y = crosswind) metres
  ime_rate       IME:  Q = U / L * sum(dc_i * A_i),  L = sqrt(plume area)
  csf_rate       CSF:  Q = mean_x( U * integral dc dy ) over downwind transects
  min_detectable Jacob et al. (2016)-type single-overpass detection limit

GPI (the third JRC method) is not implemented: it needs a prior emission
rate for each source (the report notes this "artificially enhances its
performance"), and Ghana has no independent facility-level priors.
"""

import numpy as np

G = 9.80665
M_AIR = 28.9647e-3
M_GAS = {"CH4": 16.043e-3, "CO2": 44.009e-3}
SCALE = {"CH4": 1e-9, "CO2": 1e-6}   # ppb, ppm
R_EARTH = 6371000.0


def surface_pressure_pa(altitude_m):
    return 101325.0 * np.exp(-np.asarray(altitude_m, float) / 8400.0)


def column_kg_m2(d_mixing_ratio, gas, altitude_m=0.0):
    """Enhancement in ppb (CH4) or ppm (CO2) -> kg/m2 of that gas."""
    dry_air_column = surface_pressure_pa(altitude_m) / G / M_AIR      # mol/m2 of air
    return np.asarray(d_mixing_ratio, float) * SCALE[gas] * dry_air_column * M_GAS[gas]


def _local_xy(lat, lon, lat0, lon0):
    x = np.radians(np.asarray(lon) - lon0) * R_EARTH * np.cos(np.radians(lat0))
    y = np.radians(np.asarray(lat) - lat0) * R_EARTH
    return x, y


def pixel_area_m2(lat_c, lon_c):
    """lat_c, lon_c: (n, 4) corner arrays -> (n,) areas (shoelace, local tangent plane)."""
    lat0 = np.nanmean(lat_c, axis=1, keepdims=True)
    lon0 = np.nanmean(lon_c, axis=1, keepdims=True)
    x, y = _local_xy(lat_c, lon_c, lat0, lon0)
    return 0.5 * np.abs(np.sum(x * np.roll(y, -1, 1) - np.roll(x, -1, 1) * y, axis=1))


def to_wind_frame(lat, lon, lat0, lon0, u, v):
    """Metres downwind (x) and crosswind (y, left of wind) of (lat0, lon0)."""
    x, y = _local_xy(lat, lon, lat0, lon0)
    speed = np.hypot(u, v)
    ex, ey = u / speed, v / speed
    return x * ex + y * ey, -x * ey + y * ex


def ime_rate(dc_kg_m2, area_m2, u_eff):
    """kg/s. dc/area over the plume pixels (enhancement already background-removed)."""
    ime = np.nansum(dc_kg_m2 * area_m2)
    L = np.sqrt(np.nansum(area_m2))
    return u_eff / L * ime


def csf_rate(x_m, y_m, dc_kg_m2, area_m2, u, x_range, bin_m, half_width_m):
    """kg/s: mean over downwind bins of u * line density. Line density in a
    bin = sum(dc * A) / bin width, over all pixels within +-half_width
    crosswind (plume and non-plume, so the transect covers the whole plume,
    as the JRC report requires)."""
    edges = np.arange(x_range[0], x_range[1] + bin_m, bin_m)
    fluxes = []
    for a, b in zip(edges[:-1], edges[1:]):
        m = (x_m >= a) & (x_m < b) & (np.abs(y_m) <= half_width_m) & np.isfinite(dc_kg_m2)
        if m.sum() < 3:
            continue
        q = np.sum(dc_kg_m2[m] * area_m2[m]) / bin_m
        fluxes.append(u * q)
    return (np.mean(fluxes) if fluxes else np.nan), len(fluxes)


def min_detectable(sigma_mixing_ratio, gas, u_eff, pixel_width_m, z=2.0, altitude_m=0.0):
    """kg/s. Order-of-magnitude single-overpass detection limit (Jacob et
    al., 2016 reasoning): a source is detectable when the enhancement it
    produces in the pixel containing it, ~ Q / (U * W), exceeds z times the
    single-pixel noise."""
    return z * column_kg_m2(sigma_mixing_ratio, gas, altitude_m) * u_eff * pixel_width_m


KG_S_TO_T_H = 3.6
KG_S_TO_MT_YR = 3600 * 24 * 365.25 / 1e9
