"""
ghg_pipeline.py

Extraction, quality-filtering, and Ghana-clipping for five satellite GHG
products: TROPOMI (S5P) CH4, OCO-2/OCO-3 Lite CO2, GOSAT (NIES SWIR) CO2/CH4,
and GOSAT-2 (NIES TANSO-FTS-2 SWIR L2, SWFP) CO2/CH4.

All field names and quality-flag conventions below were confirmed against
real sample files (Aug 2026 for the first four; Sep 2026 for GOSAT-2), not
assumed from documentation:

  TROPOMI CH4  : /PRODUCT/methane_mixing_ratio_bias_corrected, units '1e-9' (ppb directly)
                 /PRODUCT/qa_value (uint8, scale_factor 0.01) -> recommend keep qa_value > 0.5
  OCO-2/3 CO2  : xco2 (ppm), xco2_uncertainty, xco2_quality_flag (0=Good, 1=Bad)
                 time = seconds since 1970-01-01; Sounding/operation_mode
                 (0=Nadir,1=Glint,2=Target,4=SAM -- OCO-3 only)
  GOSAT CO2/CH4: /Data/mixingRatio/XCO2BiasCorrected or XCH4BiasCorrected, units 'ppmv'
                 (CH4 is reported in ppmv in this product -- multiply by 1000 for ppb)
                 /Data/retrievalQuality/totalPostScreeningResult (0=Good, standard NIES convention)
                 /scanAttribute/time as byte string 'YYYY-MM-DD HH:MM:SS.fff'
  GOSAT-2 CO2/CH4: /RetrievalResult/xco2 or xch4, units 'ppm' (CH4 multiplied by 1000
                 for ppb, same as GOSAT). Both gases live in the same SWFP file, unlike
                 GOSAT's separate CO2/CH4 products.
                 /RetrievalResult/x{co2,ch4}_quality_flag (0=Good,1=Fair,2=Poor,3=NG --
                 4 levels, unlike every other product's binary flag; only 0/Good passes
                 here, to keep the same strict convention as the rest of the pipeline)
                 /RetrievalResult/x{co2,ch4} has an `invalidValue` attribute (-999.0),
                 not a standard netCDF _FillValue, so it isn't auto-masked -- masked here.
                 /SoundingAttribute/observationTime as ISO string
                 /SoundingGeometry/latitude, longitude

Output schema (one row per sounding/pixel), same for every product:
    product, gas, lat, lon, time (UTC), value, value_unit, uncertainty,
    quality_raw, quality_pass, source_file
"""

import os
import glob
import tarfile
import tempfile
import shutil

import numpy as np
import pandas as pd
import netCDF4 as nc
import h5py
import shapefile
from shapely.geometry import shape, Point
from shapely.prepared import prep

HERE = os.path.dirname(os.path.abspath(__file__))
GHANA_SHP = os.path.join(HERE, "data", "gadm41_GHA_shp", "gadm41_GHA_0.shp")


# ---------------------------------------------------------------------------
# Ghana boundary
# ---------------------------------------------------------------------------

def load_ghana_boundary(buffer_deg: float = 0.0):
    """Load the Ghana national boundary polygon from the GADM v4.1 level-0
    shapefile (data/gadm41_GHA_shp/gadm41_GHA_0.shp). buffer_deg optionally
    grows the polygon outward (e.g. 0.1 deg ~ 11 km) to catch soundings
    whose footprint straddles the border but whose reported center falls
    just outside it -- set to 0.0 for a strict in-country clip."""
    sf = shapefile.Reader(GHANA_SHP)
    geom = shape(sf.shape(0).__geo_interface__)
    if buffer_deg:
        geom = geom.buffer(buffer_deg)
    return geom


def clip_to_ghana(df: pd.DataFrame, boundary, lat_col="lat", lon_col="lon") -> pd.DataFrame:
    """Keep only rows whose (lat, lon) falls inside the Ghana boundary.
    Uses a fast bounding-box pre-filter before the exact point-in-polygon
    test, since the polygon test is the expensive part."""
    if df.empty:
        return df
    minx, miny, maxx, maxy = boundary.bounds
    bbox_mask = (
        (df[lon_col] >= minx) & (df[lon_col] <= maxx) &
        (df[lat_col] >= miny) & (df[lat_col] <= maxy)
    )
    candidates = df[bbox_mask]
    if candidates.empty:
        return candidates
    prepared = prep(boundary)
    inside = candidates.apply(
        lambda r: prepared.contains(Point(r[lon_col], r[lat_col])), axis=1
    )
    return candidates[inside]


# ---------------------------------------------------------------------------
# TROPOMI / Sentinel-5P CH4
# ---------------------------------------------------------------------------

def extract_tropomi_ch4(filepath: str) -> pd.DataFrame:
    ds = nc.Dataset(filepath)
    prod = ds.groups["PRODUCT"]

    lat = prod.variables["latitude"][0].filled(np.nan)          # (scanline, ground_pixel)
    lon = prod.variables["longitude"][0].filled(np.nan)
    xch4 = prod.variables["methane_mixing_ratio_bias_corrected"][0].filled(np.nan)
    xch4_prec = prod.variables["methane_mixing_ratio_precision"][0].filled(np.nan)
    qa_raw = prod.variables["qa_value"][:].astype("float64")     # already scaled by netCDF4 to 0-1
    qa = qa_raw[0]

    time_utc = prod.variables["time_utc"][0]                     # (scanline,) ISO strings, one per scanline
    n_scan, n_pix = lat.shape
    # broadcast the per-scanline timestamp across ground pixels
    ts = pd.to_datetime(np.array(time_utc), utc=True).tz_localize(None).to_numpy()
    time_2d = np.repeat(ts.reshape(-1, 1), n_pix, axis=1)

    df = pd.DataFrame({
        "lat": lat.ravel(),
        "lon": lon.ravel(),
        "time": time_2d.ravel(),
        "value": xch4.ravel(),
        "uncertainty": xch4_prec.ravel(),
        "quality_raw": qa.ravel(),
    })
    df["product"] = "TROPOMI"
    df["gas"] = "CH4"
    df["value_unit"] = "ppb"
    df["quality_pass"] = df["quality_raw"] > 0.5   # official product-team recommendation
    df["source_file"] = os.path.basename(filepath)
    df = df.dropna(subset=["lat", "lon", "value"])
    return df


# OCO-2 / OCO-3 Lite CO2

def extract_oco_co2(filepath: str, mission: str) -> pd.DataFrame:
    ds = nc.Dataset(filepath)

    lat = ds.variables["latitude"][:].filled(np.nan)
    lon = ds.variables["longitude"][:].filled(np.nan)
    xco2 = ds.variables["xco2"][:].filled(np.nan)
    unc = ds.variables["xco2_uncertainty"][:].filled(np.nan)
    qf = ds.variables["xco2_quality_flag"][:].filled(127)
    t_epoch = ds.variables["time"][:].filled(np.nan)              # seconds since 1970-01-01
    op_mode = ds.groups["Sounding"].variables["operation_mode"][:].filled(-1)

    df = pd.DataFrame({
        "lat": lat,
        "lon": lon,
        "time": pd.to_datetime(t_epoch, unit="s", origin="unix", utc=True).tz_localize(None),
        "value": xco2,
        "uncertainty": unc,
        "quality_raw": qf,
        "operation_mode": op_mode,   # 0=Nadir,1=Glint,2=Target,3=Transition,4=SAM (OCO-3 only)
    })
    df["product"] = mission
    df["gas"] = "CO2"
    df["value_unit"] = "ppm"
    df["quality_pass"] = df["quality_raw"] == 0     # 0 = Good, 1 = Bad
    df["source_file"] = os.path.basename(filepath)
    df = df.dropna(subset=["lat", "lon", "value"])
    return df


# GOSAT (NIES SWIR L2) CO2 / CH4


def extract_gosat(filepath: str, gas: str) -> pd.DataFrame:
    assert gas in ("CO2", "CH4")
    f = h5py.File(filepath, "r")

    lat = f["/Data/geolocation/latitude"][:]
    lon = f["/Data/geolocation/longitude"][:]
    var_name = f"X{gas}BiasCorrected"
    err_name = f"X{gas}BiasCorrectedError"
    value = f[f"/Data/mixingRatio/{var_name}"][:]
    err = f[f"/Data/mixingRatio/{err_name}"][:]
    qflag = f["/Data/retrievalQuality/totalPostScreeningResult"][:]

    time_bytes = f["/scanAttribute/time"][:]
    time = pd.to_datetime([t.decode("utf-8") for t in time_bytes])

    invalid = -9999.0
    value = np.where(value == invalid, np.nan, value)
    err = np.where(err == invalid, np.nan, err)

    df = pd.DataFrame({
        "lat": lat,
        "lon": lon,
        "time": time,
        "value": value,
        "uncertainty": err,
        "quality_raw": qflag,
    })

    if gas == "CH4":
        # raw product is ppmv; convert to ppb for consistency with TROPOMI
        df["value"] = df["value"] * 1000.0
        df["uncertainty"] = df["uncertainty"] * 1000.0
        df["value_unit"] = "ppb"
    else:
        df["value_unit"] = "ppm"

    df["product"] = "GOSAT"
    df["gas"] = gas
    df["quality_pass"] = df["quality_raw"] == 0   # 0 = Good (standard NIES convention)
    df["source_file"] = os.path.basename(filepath)
    df = df.dropna(subset=["lat", "lon", "value"])
    return df


def extract_gosat_tar(tar_path: str, gas: str) -> pd.DataFrame:
    """GOSAT files are distributed as one .tar per month containing one .h5
    per day. Extracts to a temp dir, processes every .h5 inside, cleans up."""
    frames = []
    with tempfile.TemporaryDirectory() as tmp:
        with tarfile.open(tar_path) as tf:
            tf.extractall(tmp)
        h5_files = glob.glob(os.path.join(tmp, "**", "*.h5"), recursive=True)
        for h5f in h5_files:
            try:
                frames.append(extract_gosat(h5f, gas))
            except Exception as e:
                print(f"  [WARN] failed on {os.path.basename(h5f)}: {e}")
    if not frames:
        return pd.DataFrame()
    return pd.concat(frames, ignore_index=True)


# ---------------------------------------------------------------------------
# GOSAT-2 (NIES TANSO-FTS-2 SWIR L2, SWFP) CO2 / CH4
# ---------------------------------------------------------------------------

def extract_gosat2(filepath: str, gas: str) -> pd.DataFrame:
    """GOSAT-2's SWFP product carries both XCO2 and XCH4 in the same file
    (unlike GOSAT, which ships them as separate SWIRL2CO2/SWIRL2CH4
    products), so this one extractor handles both gases via `gas`."""
    assert gas in ("CO2", "CH4")
    ds = nc.Dataset(filepath)

    geo = ds.groups["SoundingGeometry"]
    lat = geo.variables["latitude"][:]
    lon = geo.variables["longitude"][:]

    rr = ds.groups["RetrievalResult"]
    var_name = f"x{gas.lower()}"   # xco2 / xch4
    var = rr.variables[var_name]
    value = np.array(var[:], dtype="float64")
    err = np.array(rr.variables[f"{var_name}_uncert"][:], dtype="float64")
    qflag = np.array(rr.variables[f"{var_name}_quality_flag"][:])

    invalid = var.invalidValue   # -999.0; not a standard _FillValue, so not auto-masked
    value = np.where(value == invalid, np.nan, value)
    err = np.where(err == invalid, np.nan, err)

    time_str = ds.groups["SoundingAttribute"].variables["observationTime"][:]
    time = pd.to_datetime(list(time_str), utc=True).tz_localize(None)

    df = pd.DataFrame({
        "lat": lat,
        "lon": lon,
        "time": time,
        "value": value,
        "uncertainty": err,
        "quality_raw": qflag,
    })

    if gas == "CH4":
        # raw product is ppm; convert to ppb for consistency with TROPOMI/GOSAT
        df["value"] = df["value"] * 1000.0
        df["uncertainty"] = df["uncertainty"] * 1000.0
        df["value_unit"] = "ppb"
    else:
        df["value_unit"] = "ppm"

    df["product"] = "GOSAT-2"
    df["gas"] = gas
    # 0=Good,1=Fair,2=Poor,3=NG -- keep only "Good" to match the strict
    # pass rule used for every other product in this pipeline
    df["quality_pass"] = df["quality_raw"] == 0
    df["source_file"] = os.path.basename(filepath)
    df = df.dropna(subset=["lat", "lon", "value"])
    ds.close()
    return df


EXTRACTORS = {
    ("TROPOMI", "CH4"): lambda path: extract_tropomi_ch4(path),
    ("OCO-2", "CO2"): lambda path: extract_oco_co2(path, "OCO-2"),
    ("OCO-3", "CO2"): lambda path: extract_oco_co2(path, "OCO-3"),
    ("GOSAT", "CO2"): lambda path: extract_gosat_tar(path, "CO2") if path.endswith(".tar") else extract_gosat(path, "CO2"),
    ("GOSAT", "CH4"): lambda path: extract_gosat_tar(path, "CH4") if path.endswith(".tar") else extract_gosat(path, "CH4"),
    ("GOSAT-2", "CO2"): lambda path: extract_gosat2(path, "CO2"),
    ("GOSAT-2", "CH4"): lambda path: extract_gosat2(path, "CH4"),
}

FILE_GLOBS = {
    ("TROPOMI", "CH4"): "*.nc",
    ("OCO-2", "CO2"): "*.nc4",
    ("OCO-3", "CO2"): "*.nc4",
    ("GOSAT", "CO2"): "*.tar",
    ("GOSAT", "CH4"): "*.tar",
    ("GOSAT-2", "CO2"): "*.h5",
    ("GOSAT-2", "CH4"): "*.h5",
}


def process_folder(folder: str, product: str, gas: str, boundary, verbose=True) -> pd.DataFrame:
    """Run the right extractor over every raw file in `folder`, clip each
    granule's soundings to Ghana immediately (before concatenating, to keep
    memory use low), and return one combined DataFrame."""
    key = (product, gas)
    extractor = EXTRACTORS[key]
    pattern = FILE_GLOBS[key]
    files = sorted(glob.glob(os.path.join(folder, pattern)))

    if verbose:
        print(f"[{product}/{gas}] {len(files)} files found in {folder}")

    all_clipped = []
    for i, fp in enumerate(files):
        try:
            raw = extractor(fp)
            clipped = clip_to_ghana(raw, boundary)
            all_clipped.append(clipped)
            if verbose:
                print(f"  ({i+1}/{len(files)}) {os.path.basename(fp)}: "
                      f"{len(raw)} soundings -> {len(clipped)} over Ghana")
        except Exception as e:
            print(f"  [ERROR] {os.path.basename(fp)}: {e}")

    if not all_clipped:
        return pd.DataFrame()
    result = pd.concat(all_clipped, ignore_index=True)
    return result


def summarize_coverage(df: pd.DataFrame, product: str, gas: str):
    """Quick pre-analysis sanity check: soundings per month, before/after QC."""
    if df.empty:
        print(f"[{product}/{gas}] No soundings over Ghana in the files processed.")
        return
    df = df.copy()
    df["month"] = pd.to_datetime(df["time"]).dt.to_period("M")
    total = df.groupby("month").size()
    passed = df[df["quality_pass"]].groupby("month").size()
    print(f"\n[{product}/{gas}] Soundings over Ghana by month (total -> QC-passed):")
    for m in total.index:
        print(f"  {m}: {total[m]:>6} -> {passed.get(m, 0):>6}")


def plot_coverage(df: pd.DataFrame, product: str, gas: str, out_path: str = None):
    """Publication-quality figure of soundings and QC pass rate per month over Ghana.
    Shared figstyle (CLAUDE.md), continuous timeline, dual panels (Counts + QC Pass %),
    direct labels. Saves 300 dpi PNG + SVG if out_path is given, otherwise shows interactively."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import matplotlib.dates as mdates
    from matplotlib.ticker import FuncFormatter, MaxNLocator
    from figstyle import apply_style, save_figure, MUTED

    if df.empty:
        print(f"[{product}/{gas}] Nothing to plot -- no soundings over Ghana.")
        return

    apply_style()

    d = df.copy()
    d["dt"] = pd.to_datetime(d["time"])
    d["month_start"] = d["dt"].dt.to_period("M").dt.to_timestamp()

    start_date = pd.Timestamp("2019-01-01")
    end_date = pd.Timestamp("2026-09-01")
    full_idx = pd.date_range(start=start_date, end=end_date, freq="MS")

    total_by_m = d.groupby("month_start").size().reindex(full_idx, fill_value=0)
    passed_by_m = d[d["quality_pass"]].groupby("month_start").size().reindex(full_idx, fill_value=0)

    with np.errstate(divide="ignore", invalid="ignore"):
        pass_rate = np.where(total_by_m > 0, (passed_by_m / total_by_m) * 100.0, np.nan)
    pass_rate_s = pd.Series(pass_rate, index=full_idx)

    tot_soundings = len(d)
    tot_passed = int(d["quality_pass"].sum())
    overall_pass_pct = (tot_passed / tot_soundings * 100.0) if tot_soundings > 0 else 0.0

    fig, (ax_count, ax_rate) = plt.subplots(
        2, 1, figsize=(8.5, 5.5), sharex=True,
        gridspec_kw={"height_ratios": [2.5, 1.2], "hspace": 0.25},
        dpi=300
    )

    # Distinctive color mapping: Neutral silver-gray for total, mission color for QC-passed.
    # Sensor palette validated colorblind-safe across all pairs (dataviz validate_palette.js,
    # --pairs all: CVD dE 8.0, normal-vision dE 16.3); keep in sync with
    # scripts/generate_paper_figures.py and scripts/experiment5_weather_drivers.py.
    prod_colors = {
        'OCO-2': '#1268CE',    # Blue
        'OCO-3': '#D5595F',    # Coral Red
        'TROPOMI': '#388A12',  # Leaf Green
        'GOSAT': '#884A07',    # Brown
        'GOSAT-2': '#A681CB',  # Lavender
    }
    c_total = "#D5D8DC"       # Light neutral silver-gray
    c_total_edge = "#BDC3C7"  # Clean border for contrast
    c_pass = prod_colors.get(product, '#1268CE')
    c_rate = "#2C3E50"        # Charcoal slate for rate line
    bar_width = 23

    # Panel (a): Counts
    ax_count.bar(full_idx, total_by_m.values, width=bar_width, align="center",
                 color=c_total, edgecolor=c_total_edge, linewidth=0.5)
    ax_count.bar(full_idx, passed_by_m.values, width=bar_width, align="center",
                 color=c_pass, edgecolor="none")
    # direct labels instead of a legend
    ax_count.text(0.01, 0.98, f"All retrieved soundings (N = {tot_soundings:,})", transform=ax_count.transAxes,
                  ha="left", va="top", fontsize=9, color=MUTED)
    ax_count.text(0.01, 0.89, f"QC-passed soundings (N = {tot_passed:,})", transform=ax_count.transAxes,
                  ha="left", va="top", fontsize=9, color=c_pass)

    ax_count.set_ylabel("Soundings per month", fontsize=11)
    if total_by_m.max() > 100:
        def thousands_formatter(x, pos):
            if x >= 1e6:
                return f"{x*1e-6:.1f}M"
            elif x >= 1e3:
                return f"{x*1e-3:.0f}k" if x % 1000 == 0 else f"{x*1e-3:.1f}k"
            else:
                return f"{int(x)}"
        ax_count.yaxis.set_major_formatter(FuncFormatter(thousands_formatter))
    else:
        ax_count.yaxis.set_major_locator(MaxNLocator(integer=True))

    # Headroom (1.3x) for the two direct labels at top-left
    ax_count.set_ylim(0, max(1, total_by_m.max()) * 1.3)
    ax_count.grid(axis="y")
    ax_count.set_title(f"(a) {product} {gas} Monthly Sounding Volume (2019–2026)",
                       loc="left", fontsize=11.5, fontweight="bold", pad=8)

    # Panel (b): QC Pass Rate %
    ax_rate.plot(full_idx, pass_rate_s.values, color=c_rate, lw=1.5, marker="o", markersize=3,
                 markerfacecolor=c_rate, markeredgecolor="none")
    ax_rate.axhline(overall_pass_pct, color=MUTED, linestyle=":", lw=1.2)
    ax_rate.annotate(f"mean {overall_pass_pct:.1f}%", xy=(1.0, overall_pass_pct),
                     xycoords=("axes fraction", "data"), xytext=(4, 0), textcoords="offset points",
                     ha="left", va="center", fontsize=8.5, color=MUTED)

    ax_rate.set_ylabel("QC Pass (%)", fontsize=10)
    ax_rate.set_ylim(-5, 105)
    ax_rate.set_yticks([0, 25, 50, 75, 100])
    ax_rate.grid(axis="y")
    ax_rate.set_title("(b) Monthly Quality Retention Rate (%)",
                      loc="left", fontsize=10.5, fontweight="bold", pad=6)

    ax_rate.set_xlim(pd.Timestamp("2018-11-01"), pd.Timestamp("2026-11-01"))
    ax_rate.xaxis.set_major_locator(mdates.YearLocator())
    ax_rate.xaxis.set_major_formatter(mdates.DateFormatter("%Y"))
    ax_rate.xaxis.set_minor_locator(mdates.MonthLocator(bymonth=[4, 7, 10]))
    ax_rate.set_xlabel("Year", fontsize=11)

    for ax in (ax_count, ax_rate):
        ax.tick_params(axis="both", which="major", labelsize=10, direction="out", length=4)
        ax.tick_params(axis="x", which="minor", direction="out", length=2.5)

    if out_path:
        out_dir, name = os.path.split(os.path.abspath(out_path))
        save_figure(fig, os.path.splitext(name)[0], out_dir=out_dir)
    else:
        plt.show()


def write_output(df: pd.DataFrame, out_path: str):
    """Write the harmonized, Ghana-clipped table to Parquet (falls back to
    CSV if pyarrow isn't available on the workstation)."""
    if df.empty:
        print(f"Nothing to write for {out_path} -- empty result.")
        return
    try:
        df.to_parquet(out_path, index=False)
    except Exception:
        csv_path = out_path.rsplit(".", 1)[0] + ".csv"
        df.to_csv(csv_path, index=False)
        print(f"pyarrow unavailable -- wrote CSV instead: {csv_path}")
        return
    print(f"Wrote {len(df)} rows -> {out_path}")
