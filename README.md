# Ghana Satellite GHG Pipeline

Processing, quality-filtering, analysis, and figure-generation pipeline for multi-sensor satellite observations of atmospheric XCO₂ and XCH₄ over Ghana (2019–2026) from **Sentinel-5P TROPOMI**, **OCO-2**, **OCO-3**, **GOSAT**, and **GOSAT-2**, together with **ERA5** meteorology and **MODIS** vegetation covariates.

> **Dataset versions:** Exact product names, builds, and processor versions for every dataset used in the study are summarized in the table below (matching **Supplementary Material Table S1**; see also the full per-granule TROPOMI stream/version manifest in [revision/results/WP1_manifest.csv](revision/results/WP1_manifest.csv)).

---

## Dataset Versions

Satellite and ancillary datasets used in this study:

| Product / sensor | Data record & version | Native spatial resolution | Temporal sampling | Period used | Access portal |
|---|---|---|---|---|---|
| Sentinel-5P TROPOMI | L2__CH4___; RPRO/OFFL/NRTI streams; processor v02.02.00–v02.09.01 (non-uniform — see `WP1_manifest.csv`) | 7 × 7 km² (nadir) through 5 Aug 2019; 5.5 × 7 km² from 6 Aug 2019 | Daily; ~13:30 LT | Jan 2019 – Sep 2026 | dataspace.copernicus.eu |
| OCO-2 | OCO2_L2_Lite_FP; build B11210Ar (Dec 2018–Mar 2024) → B11211Ar (Apr 2024–Mar 2026) | 1.29 × 2.25 km² | 16-day repeat; ~13:36 LT | Jan 2019 – Mar 2026 | disc.gsfc.nasa.gov |
| OCO-3 (ISS) | OCO3_L2_Lite_FP; build B11072Ar (Aug 2019–Apr 2025) → B11077Ar (Feb 2025–Apr 2026) → B11080Ar (May–Jun 2026) | ~1.6 × 2.2 km² | Precessing ISS orbit; variable LT | Aug 2019 – Jun 2026 | disc.gsfc.nasa.gov |
| GOSAT TANSO-FTS | NIES SWIR L2 XCO₂/XCH₄; V03.05 (uniform across record) | 10.5 km (diameter) | 3-day repeat; ~13:00 LT | Feb 2019 – Jun 2026 | data2.gosat.nies.go.jp |
| GOSAT-2 TANSO-FTS-2 | NIES SWFP L2 XCO₂/XCH₄; product V02.30, algorithm V01.00 (uniform); internal input-data tag advanced 0023→0028 across four release batches | 9.7 km (diameter) | 6-day repeat cycle (pointing-driven ~3-day revisit); LTDN ~13:00 ± 0.15 h | Mar 2019 – Jun 2026 | data2.gosat.nies.go.jp |
| GADM v4.1 | gadm41_GHA, level 0 used for clipping (levels 1–2 available) | Vector polygon (level 0: 35,250 vertices, 17 rings) | Static | — | gadm.org/download_country.html |

---

## What Is Included in This Repository

To stay well within GitHub repository size limits (~93 MB total; largest single file 31.1 MB), this repository tracks all code, documentation, manifests, compact derived datasets, and final figures, while excluding the ~535 GB of raw Level-2 satellite archives and two large intermediate TROPOMI tables:

- **Core pipeline & experiment scripts:** `ghg_pipeline.py`, `run_pipeline.py`, `figstyle.py`, `scripts/*.py` (Experiments 2–9, covariate processors, download/sync helpers).
- **Compact Ghana-clipped sounding tables (`data/processed/*_ghana.parquet`, 38 MB total):** Quality-flagged, Ghana-clipped Parquet tables for all seven product–gas combinations (`TROPOMI_CH4`, `OCO-2_CO2`, `OCO-3_CO2`, `GOSAT_CO2`, `GOSAT_CH4`, `GOSAT-2_CO2`, `GOSAT-2_CH4`).
- **Collocation summaries, scene-level outputs & covariates (`data/processed/covariates/`, 4.6 MB total):**
  - `cross_instrument_metrics.csv`, `cross_instrument_pairs.csv`, `cross_instrument_sensitivity.csv`
  - `oco3_sam_accra.csv`, `oco_xco2_anomaly_grid.csv`, `tropomi_ch4_hotspots.csv`, `tropomi_ch4_oversampled.npz`
  - `era5_monthly_ghana.parquet`, `ndvi_monthly_ghana.parquet`, `sounding_cells_region_month.parquet`
- **SAM reconciliation & revision analyses:** `sam_reconciliation/`, `revision/` (including `WP1_manifest.csv`, `WP1_history_table.csv`, WP0–WP8 scripts/results, and `revision_2026-12-07/`).
- **Final experiment figures:** `figures/` and `revision/results/figures/`.
- **Documentation & boundaries:** `ghana_boundary.geojson`, `README.md`.

**Excluded via `.gitignore` (pull separately to rerun raw ingestion or pixel-level hotspot scripts):**
- Raw archives under `data/`: `S5P_CH4_HiR/` (~244 GB), `OCO2_CO2/` (~153 GB), `OCO3_CO2/` (~119 GB), `MODIS_NDVI/` (~11 GB), `GOSAT2_SWFP/` (~6.4 GB), `GOSAT_CO2/` (~1.4 GB), `GOSAT_CH4/` (~1.3 GB), `era5/` (~46 MB), and `gadm41_GHA_shp/` (~14 MB).
- Large intermediate TROPOMI derived tables: `data/processed/tropomi_scenes/` (~591 MB, 3,490 per-orbit Parquet files) and `data/processed/covariates/tropomi_ch4_anomalies.parquet` (~98 MB, 2.91M regional pixels). Both are deterministically rebuilt by `scripts/extract_tropomi_scenes.py` and `scripts/experiment7_ch4_hotspots.py`.

---

## Installation

Python 3.11+ is recommended. Create a virtual environment and install dependencies:

```bash
python -m venv .venv
# Linux / macOS:
source .venv/bin/activate
# Windows (PowerShell):
.venv\Scripts\Activate.ps1

pip install -r requirements.txt
```

Copy `.env.example` to `.env` and fill in your personal portal credentials if you plan to run the automated download scripts (`.env` is gitignored and should never be committed):

```bash
cp .env.example .env
```

---

## Pulling the Raw & Ancillary Datasets

If you only need to rerun analyses that operate on the Ghana-clipped Parquet tables or covariate summaries (e.g., Experiments 2–6, 8A, 9, and most revision checks), the files already included under `data/processed/` are sufficient — you only need to download **GADM v4.1** for scripts that use Ghana's 16 admin-1 region polygons.

To rebuild everything from raw Level-2 files, place the downloaded archives in the folder layout below (exact versions and builds are listed in **Supplementary Material Table S1**):

```text
data/
├── S5P_CH4_HiR/        # Sentinel-5P TROPOMI L2__CH4___ (*.nc)
├── OCO2_CO2/           # OCO-2 L2 Lite FP (*.nc4)
├── OCO3_CO2/           # OCO-3 L2 Lite FP (*.nc4)
├── GOSAT_CO2/          # GOSAT NIES SWIR L2 CO2 (*.tar / *.h5)
├── GOSAT_CH4/          # GOSAT NIES SWIR L2 CH4 (*.tar / *.h5)
├── GOSAT2_SWFP/        # GOSAT-2 NIES SWFP L2 (*.h5)
├── MODIS_NDVI/         # MODIS MOD13A2 16-day 1 km HDF tiles (*.hdf)
├── era5/               # ERA5 monthly & hourly wind GRIB files
│   └── hourly/         # ERA5 hourly 10 m / 100 m / pressure-level winds
└── gadm41_GHA_shp/     # GADM v4.1 Ghana shapefiles (gadm41_GHA_0..2.shp)
```

### Download Portals & Helper Scripts

| Dataset | Portal | How to pull |
|---|---|---|
| **Sentinel-5P TROPOMI CH₄** | [Copernicus Data Space Ecosystem (CDSE)](https://dataspace.copernicus.eu) | Set `CDSE_USER` / `CDSE_PASSWORD` in `.env` and run `python scripts/sync_s5p.py --apply` (dry-run by default without `--apply`). |
| **OCO-2 & OCO-3 L2 Lite FP** | [NASA GES DISC](https://disc.gsfc.nasa.gov) | Download `OCO2_L2_Lite_FP` and `OCO3_L2_Lite_FP` granules for the Table S1 builds/dates using NASA Earthdata Login into `data/OCO2_CO2/` and `data/OCO3_CO2/`. |
| **GOSAT TANSO-FTS** | [NIES GOSAT Data Archive Service (GDAS)](https://data2.gosat.nies.go.jp) | Download NIES SWIR L2 XCO₂ and XCH₄ monthly archives (version per Table S1) into `data/GOSAT_CO2/` and `data/GOSAT_CH4/`. |
| **GOSAT-2 TANSO-FTS-2** | [NIES GOSAT-2 Product Archive Service](https://data2.gosat.nies.go.jp) | Set `GOSAT2_USER` / `GOSAT2_PASSWORD` in `.env` and run `python scripts/download_gosat2.py` (downloads `SWFP` L2 `.h5` files into `data/GOSAT2_SWFP/`). |
| **MODIS MOD13A2** | [NASA Earthdata / LP DAAC](https://search.earthdata.nasa.gov) | Download MOD13A2 tiles covering Ghana (`h17v07`, `h17v08`, `h18v07`, `h18v08`) for 2019–2026 into `data/MODIS_NDVI/`. |
| **ERA5 Meteorology & Winds** | [Copernicus Climate Data Store (CDS)](https://cds.climate.copernicus.eu) | Set `CDSAPI_URL` / `CDSAPI_KEY` in `.env` and run `python scripts/download_era5_monthly.py` and `python scripts/download_era5_hourly_winds.py`. |
| **GADM v4.1 Ghana Shapefiles** | [GADM](https://gadm.org/download_country.html) | Download Ghana (`GHA`) v4.1 shapefile ZIP and extract all `gadm41_GHA_*` files into `data/gadm41_GHA_shp/`. |

---

## Reproducing the Processing & Experiments

1. **Core Ghana-clipped Parquet tables** (from raw Level-2 files):
   ```bash
   python run_pipeline.py
   ```
   *(Auto-detects `./data` by default, or override via `GHG_BASE_DIR`.)*

2. **Ancillary covariates & per-orbit TROPOMI scenes:**
   ```bash
   python scripts/process_era5.py
   python scripts/process_modis_ndvi.py
   python scripts/extract_tropomi_scenes.py
   ```

3. **Paper figures & experiments:**
   ```bash
   python scripts/generate_paper_figures.py
   python scripts/experiment2_seasonal_retention.py
   python scripts/experiment3_regional_variation.py
   python scripts/experiment3b_regional_maps.py
   python scripts/experiment4_mixed_effects.py
   python scripts/experiment5_weather_drivers.py
   python scripts/experiment6_zonal_modis.py
   python scripts/experiment7_ch4_hotspots.py
   python scripts/experiment8_co2_hotspots.py
   python scripts/experiment8b_sam_urban.py
   python scripts/experiment9_cross_instrument.py
   ```

4. **Revision checks & updated figures:** see scripts in `revision/scripts/` (all read-only against `data/`).

---

## Product Fields & QC Rules (Confirmed Against Raw Files)

| Product | Value field | Units | Quality field | Pass rule |
|---|---|---|---|---|
| TROPOMI CH₄ | `methane_mixing_ratio_bias_corrected` | ppb (stored as `1e-9`) | `qa_value` (auto-scaled 0–1 by `netCDF4`) | `qa_value > 0.5` |
| OCO-2 / OCO-3 CO₂ | `xco2` | ppm | `xco2_quality_flag` | `== 0` (0 = Good, 1 = Bad) |
| GOSAT CO₂ / CH₄ | `XCO2BiasCorrected` / `XCH4BiasCorrected` | ppmv (CH₄ converted ×1000 to ppb) | `totalPostScreeningResult` | `== 0` |
| GOSAT-2 CO₂ / CH₄ | `RetrievalResult/xco2` / `xch4` | ppm (CH₄ converted ×1000 to ppb) | `x{co2,ch4}_quality_flag` | `== 0` (Good only) |

### Notes from Inspecting Raw Files
- **OCO-3 `operation_mode == 4`:** Represents **SAM (Snapshot Area Map)** mode (inherited `long_name` only lists 0–3). The pipeline preserves `operation_mode` so SAM soundings can be isolated or excluded downstream.
- **TROPOMI `qa_value` scaling:** Stored as an integer with `scale_factor = 0.01`; `netCDF4` applies this automatically on read (if reading via raw `h5py`, scale manually).
- **GOSAT CH₄ units:** Stored in **ppmv** and converted to **ppb** (`×1000`) during ingestion to match TROPOMI.
- **GOSAT-2 shared files:** `GOSAT2_SWFP` carries both XCO₂ and XCH₄ in the same daily `.h5` file; both jobs in `run_pipeline.py` read from `data/GOSAT2_SWFP/`.
- **Point-in-polygon clipping:** `clip_to_ghana` tests each sounding's center coordinate against the GADM v4.1 level-0 polygon (`load_ghana_boundary(buffer_deg=0.05)` can be used if a ~5 km border buffer is needed for footprint overlap).
