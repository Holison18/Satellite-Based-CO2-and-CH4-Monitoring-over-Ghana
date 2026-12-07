"""
process_modis_ndvi.py

Reduces the MOD13A2 v061 16-day 1 km vegetation-index tiles in
data/MODIS_NDVI/ (downloaded with 8433508706-download.sh; tiles h17v07,
h17v08, h18v07, h18v08 cover Ghana) to monthly NDVI and EVI means per GADM
level-1 region and for Ghana as a whole -- the same region x month x year
unit Experiment 4 aggregates the GHG soundings to, so the two can be
joined directly on (region, year, month).

Method:
  1. Pixel centres are converted from the MODIS sinusoidal grid to lat/lon
     analytically (sphere R = 6371007.181 m, 1200 x 1200 pixels per
     10-degree tile), then tagged with their admin-1 region by
     point-in-polygon, reusing experiment3's region loader. Pixels matching
     no region (outside Ghana, or exactly on a border) are dropped.
     Sinusoidal pixels are equal-area, so a plain pixel mean is already an
     area-weighted mean.
  2. Only pixels with pixel reliability 0 (good) or 1 (marginal) are kept;
     2 (snow/ice), 3 (cloudy) and -1 (fill) are dropped.
  3. Each 16-day composite spans month boundaries (and the DOY 353
     composite runs into the first 2-3 days of the next year), so instead
     of assigning whole composites to a month, every kept pixel is dated by
     its own "composite day of the year" layer -- the day that pixel's
     value was actually acquired -- and binned into that calendar month.
     A month's value is the mean over all pixel-observations dated in it.
  4. Months not fully spanned by the downloaded composite periods are kept
     but flagged `complete=False` (currently only the latest month, whose
     second half needs a composite LP DAAC hasn't published yet). Months
     before 2019-01 are dropped (outside the study period; the 2018353
     composite is only downloaded for its early-January-2019 days).

Caveat: cloud-screened means are biased toward whatever part of a region
was clear that month -- in the wet season that can be a small, unevenly
located fraction. In the south-western forest regions August is often
nearly fully clouded (Ahafo 2023-08 has no clear pixel at all, so that
row is absent; Ahafo 2025-08 rests on 5 pixels). `n_pixels` (valid
pixel-observations; a pixel can contribute twice in a month when two
composites overlap it) and `region_pixels` (the region's total pixel
count) are reported so thin months can be filtered or down-weighted.

Output:
  data/processed/covariates/ndvi_monthly_ghana.parquet
    level ("region" | "national"), region (NAME_1, or "Ghana"), year,
    month, ndvi_mean, evi_mean, n_pixels, region_pixels, frac_good (share
    of kept pixel-observations with reliability 0), clear_frac, complete

  clear_frac is MODIS's analogue of a GHG product's QC retention: the
  share of the region's pixels with a usable (reliability 0/1) value,
  over the composites whose midpoint (start + 7 days) falls in the month.
  It's dated by composite midpoint rather than acquisition day because a
  cloudy pixel has no acquisition day. Months with no composite midpoint
  (rare -- 16-day steps can skip a short month) get NaN.

Kept out of data/processed/ itself because experiment2 globs every
*.parquet there and expects sounding columns.
"""

import os
import re
import sys
import glob
import datetime as dt
import numpy as np
import pandas as pd
import shapely
from pyhdf.SD import SD, SDC

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.dirname(HERE)
MODIS_DIR = os.path.join(ROOT_DIR, "data", "MODIS_NDVI")
OUT_DIR = os.path.join(ROOT_DIR, "data", "processed", "covariates")

sys.path.insert(0, HERE)
from experiment3_regional_variation import load_ghana_regions  # noqa: E402

STUDY_START = (2019, 1)

# MODIS sinusoidal grid constants (MOD13A2 StructMetadata / MODIS land grid spec)
R_SPHERE = 6371007.181
TILE_SIZE_M = 1111950.519667
X_MIN = -20015109.354
Y_MAX = 10007554.677
NPIX = 1200
PIX_M = TILE_SIZE_M / NPIX

FNAME_RE = re.compile(r"MOD13A2\.A(\d{4})(\d{3})\.h(\d{2})v(\d{2})\.061\.\d+\.hdf$")


def tile_latlon(h, v):
    """Pixel-centre lat/lon (degrees) for a full 1200x1200 sinusoidal tile."""
    idx = np.arange(NPIX) + 0.5
    x = X_MIN + h * TILE_SIZE_M + idx * PIX_M
    y = Y_MAX - v * TILE_SIZE_M - idx * PIX_M
    xx, yy = np.meshgrid(x, y)
    lat = yy / R_SPHERE
    lon = xx / (R_SPHERE * np.cos(lat))
    return np.degrees(lat), np.degrees(lon)


def tile_region_index(h, v, regions):
    """Flat indices of pixels inside Ghana and each one's region index."""
    lat, lon = tile_latlon(h, v)
    lat, lon = lat.ravel(), lon.ravel()
    minx, miny, maxx, maxy = shapely.union_all([g for _, g in regions]).bounds
    cand = np.flatnonzero((lon >= minx) & (lon <= maxx) & (lat >= miny) & (lat <= maxy))
    region_idx = np.full(cand.size, -1, dtype=np.int16)
    for i, (_, geom) in enumerate(regions):
        shapely.prepare(geom)
        hit = shapely.contains_xy(geom, lon[cand], lat[cand]) & (region_idx == -1)
        region_idx[hit] = i
    keep = region_idx >= 0
    return cand[keep], region_idx[keep]


def read_sds(sd, name):
    return sd.select(name)[:].ravel()


def composite_periods(files):
    """Set of calendar dates spanned by the downloaded 16-day composites."""
    covered = set()
    for f in files:
        m = FNAME_RE.search(os.path.basename(f))
        start = dt.date(int(m.group(1)), 1, 1) + dt.timedelta(days=int(m.group(2)) - 1)
        covered.update(start + dt.timedelta(days=k) for k in range(16))
    return covered


if __name__ == "__main__":
    files = sorted(glob.glob(os.path.join(MODIS_DIR, "MOD13A2.*.hdf")))
    if not files:
        sys.exit(f"No MOD13A2 files in {MODIS_DIR}")
    print(f"{len(files)} MOD13A2 tiles found")

    regions = load_ghana_regions()
    names = [n for n, _ in regions]
    n_reg = len(regions)

    tiles = sorted({(int(FNAME_RE.search(os.path.basename(f)).group(3)),
                     int(FNAME_RE.search(os.path.basename(f)).group(4))) for f in files})
    tile_masks = {}
    for h, v in tiles:
        tile_masks[(h, v)] = tile_region_index(h, v, regions)
        print(f"  h{h:02d}v{v:02d}: {tile_masks[(h, v)][0].size:,} pixels inside Ghana")

    # Accumulators keyed by (region_idx, year, month); national computed from the same sums.
    acc = {}
    avail = {}  # (region_idx, year, month) -> [clear pixels, all pixels] over composites centred in that month

    for k, f in enumerate(files, 1):
        m = FNAME_RE.search(os.path.basename(f))
        comp_year, comp_doy = int(m.group(1)), int(m.group(2))
        pix, reg = tile_masks[(int(m.group(3)), int(m.group(4)))]

        sd = SD(f, SDC.READ)
        ndvi = read_sds(sd, "1 km 16 days NDVI")[pix]
        evi = read_sds(sd, "1 km 16 days EVI")[pix]
        rel = read_sds(sd, "1 km 16 days pixel reliability")[pix]
        doy = read_sds(sd, "1 km 16 days composite day of the year")[pix]
        sd.end()

        # Availability is a per-composite property (a cloudy pixel has no
        # acquisition day), so it is dated by the composite's midpoint instead.
        clear = ((rel == 0) | (rel == 1)) & (ndvi != -3000)
        mid = dt.date(comp_year, 1, 1) + dt.timedelta(days=comp_doy - 1 + 7)
        n_clear = np.bincount(reg[clear], minlength=n_reg)
        n_all = np.bincount(reg, minlength=n_reg)
        for r in np.flatnonzero(n_all):
            a = avail.setdefault((r, mid.year, mid.month), np.zeros(2))
            a += (n_clear[r], n_all[r])

        ok = clear & (doy > 0)
        ndvi, evi, rel, doy, reg = ndvi[ok], evi[ok], rel[ok], doy[ok], reg[ok]

        # DOY values smaller than the composite start belong to the next year.
        year = np.where(doy < comp_doy, comp_year + 1, comp_year)
        dates = (pd.to_datetime(year.astype(str), format="%Y")
                 + pd.to_timedelta(doy.astype(int) - 1, unit="D"))
        df = pd.DataFrame({
            "reg": reg, "year": dates.year, "month": dates.month,
            "ndvi": ndvi / 10000.0, "evi": evi / 10000.0, "good": rel == 0,
        })
        g = df.groupby(["reg", "year", "month"]).agg(
            ndvi_sum=("ndvi", "sum"), evi_sum=("evi", "sum"),
            n=("ndvi", "size"), n_good=("good", "sum"))
        for key, row in g.iterrows():
            a = acc.setdefault(key, np.zeros(4))
            a += row.to_numpy()

        if k % 50 == 0 or k == len(files):
            print(f"  processed {k}/{len(files)} tiles")

    sums = pd.DataFrame(
        [(r, y, mo, *vals) for (r, y, mo), vals in acc.items()],
        columns=["reg", "year", "month", "ndvi_sum", "evi_sum", "n", "n_good"])
    sums = sums[sums["year"] * 100 + sums["month"] >= STUDY_START[0] * 100 + STUDY_START[1]]

    regional = sums.copy()
    regional["level"] = "region"
    regional["region"] = regional["reg"].map(dict(enumerate(names)))
    national = sums.groupby(["year", "month"], as_index=False)[["ndvi_sum", "evi_sum", "n", "n_good"]].sum()
    national["level"] = "national"
    national["region"] = "Ghana"

    region_pixels = np.zeros(n_reg, dtype="int64")
    for _, reg in tile_masks.values():
        region_pixels += np.bincount(reg, minlength=n_reg)
    regional["region_pixels"] = region_pixels[regional["reg"].to_numpy()]
    national["region_pixels"] = int(region_pixels.sum())

    av = pd.DataFrame([(r, y, mo, c, a) for (r, y, mo), (c, a) in avail.items()],
                      columns=["reg", "year", "month", "n_clear", "n_all"])
    regional = regional.merge(av, on=["reg", "year", "month"], how="left")
    national = national.merge(av.groupby(["year", "month"], as_index=False)[["n_clear", "n_all"]].sum(),
                              on=["year", "month"], how="left")

    out = pd.concat([regional.drop(columns="reg"), national], ignore_index=True)
    out["clear_frac"] = out["n_clear"] / out["n_all"]
    out["ndvi_mean"] = out["ndvi_sum"] / out["n"]
    out["evi_mean"] = out["evi_sum"] / out["n"]
    out["n_pixels"] = out["n"].astype("int64")
    out["frac_good"] = out["n_good"] / out["n"]

    covered = composite_periods(files)
    def month_complete(y, mo):
        first = dt.date(y, mo, 1)
        last = (pd.Timestamp(first) + pd.offsets.MonthEnd(0)).date()
        return all(first + dt.timedelta(days=d) in covered for d in range((last - first).days + 1))
    out["complete"] = [month_complete(y, mo) for y, mo in zip(out["year"], out["month"])]

    out = out[["level", "region", "year", "month", "ndvi_mean", "evi_mean",
               "n_pixels", "region_pixels", "frac_good", "clear_frac", "complete"]]
    out = out.sort_values(["level", "region", "year", "month"]).reset_index(drop=True)

    os.makedirs(OUT_DIR, exist_ok=True)
    out_path = os.path.join(OUT_DIR, "ndvi_monthly_ghana.parquet")
    out.to_parquet(out_path, index=False)

    nat = out[out["level"] == "national"]
    reg_rows = out[out["level"] == "region"]
    print(f"\nNational: {len(nat)} months, {nat['year'].min()}-{nat['month'].iloc[0]:02d} .. "
          f"{nat['year'].max()}-{nat['month'].iloc[-1]:02d}; incomplete months: "
          f"{[f'{y}-{m:02d}' for y, m in nat.loc[~nat['complete'], ['year', 'month']].itertuples(index=False)]}")
    print(f"Regional: {len(reg_rows)} rows across {reg_rows['region'].nunique()} regions "
          f"(expected {n_reg} x {len(nat)} = {n_reg * len(nat)})")
    print("\nNational NDVI climatology (mean over years, complete months only):")
    clim = nat[nat["complete"]].groupby("month")["ndvi_mean"].mean()
    print("  " + "  ".join(f"{m:02d}:{v:.3f}" for m, v in clim.items()))
    print("\nMean NDVI by region (all complete months):")
    print(reg_rows[reg_rows["complete"]].groupby("region")["ndvi_mean"].mean().sort_values().round(3).to_string())
    print(f"\nSaved: {out_path}")
