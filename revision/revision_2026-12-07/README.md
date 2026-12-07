# Revision Work Summary — 2026-12-07 (Tasks A–E)

All analyses were run **read-only** against `data/` without modifying any original scripts under `scripts/`.

## Folder Contents

- `README.md` — this summary of Tasks A–E, methods, verification checks, and key findings.
- `figures/`
  - `Fig6_final.png` (300 dpi), `Fig6_final.svg` — Task A
  - `Fig11b.png` (300 dpi), `Fig11b.svg` — Task C
- `results/`
  - `B_water_coverage_by_version.csv` — Task B
  - `D_pooled_vs_equal.csv` — Task D
  - `E_hierarchical_replication.csv` — Task E
- `scripts/`
  - `task_a_fig6_final.py`
  - `task_b_water_coverage_by_version.py`
  - `task_c_fig11b.py`
  - `task_d_pooled_vs_equal.py`
  - `task_e_hierarchical_replication.py`

*(Note: original copies of the figures, CSVs, and scripts also remain at the paths specified in Tasks A–E under `revision/results/` and `revision/scripts/`.)*

---

## Task A — Final Figure 6 (`Fig6_final.png` / `.svg`)

- **Goal:** Regenerate manuscript Figure 6 (repo `fig9_zonal_seasonal_cycles`) combining:
  1. The WP2 bottom row (`revision/scripts/wp2_fig6.py`): detrended TROPOMI XCH₄ monthly climatology minus its 12-month mean, with year-count labels on every bar.
  2. The WP8 label updates (`revision/scripts/wp8_figure_labels.py`):
     - Legend entry updated to `MODIS (NDVI, good-or-marginal-quality share, good-quality share)` and positioned clear of the `North Ghana` panel title.
     - Shaded dry-season band labelled `dry season (Nov–Mar)` instead of `Harmattan`.
- **Bottom-row ranges & amplitudes:**
  - South Ghana: `-29.9 .. +14.7 ppb` (`A1 = 44.6 ppb`)
  - Middle Ghana: `-37.3 .. +17.6 ppb` (`A1 = 54.9 ppb`)
  - North Ghana: `-17.8 .. +12.6 ppb` (`A1 = 30.4 ppb`)
- **Script:** `scripts/task_a_fig6_final.py` (original `scripts/` untouched).

---

## Task B — Near-Water TROPOMI Pixel Coverage by Year & Processor Version (`B_water_coverage_by_version.csv`)

- **Goal:** For the three boxes in `WP5_diag_coverage.csv` — Kumasi control (`6.55–6.80°N, -1.75 to -1.50°E`), Kpone (`id 11`, `5.60–6.00°N, 0.25–0.55°E`), and Kpong (`id 51`, `6.55–6.85°N, -0.35 to -0.02°E`) — count pixels with `qa > 0.5` and pixels with any QA value per calendar year and processor version (joining orbit scene `granule` names to `WP1_manifest.csv`).
- **Verification:** Scanned all 3,490 orbit parquet files (2,897 non-empty); **0 unmatched granules**, **0 NaN `qa` values**. Box totals match `WP5_diag_coverage.csv` identically:
  - Kumasi control: `2,792` any-QA / `1,415` `qa > 0.5`
  - Kpone (`id 11`): `5,870` any-QA / `1,325` `qa > 0.5`
  - Kpong (`id 51`): `5,575` any-QA / `1,605` `qa > 0.5`
- **Key Finding:**
  - **Kpong (near Lake Volta):** Under `02.04.00` (2019–early 2023), only **1.9%–3.7%** of pixels pass `qa > 0.5` (`48 / 1,938` across 4+ years). Retention rises to **10.3%** in `02.05.00` (2023), then jumps sharply at **`02.06.00`** to **52.2%** (2023) and **50.8%** (2024), reaching **74.6%** (late 2024) and **47.0%** (2025) under `02.08.00`.
  - **Kpone (coastal):** **10.1%–19.8%** under `02.04.00` (2019–early 2023), jumping to **48.5%** (2023) and **31.7%** (2024) under `02.06.00`, and **54.9%** (late 2024) under `02.08.00`.
  - **Kumasi control (inland):** Already **31.9%–71.8%** under `02.04.00` and comparable (**51.8%–75.2%**) under `02.06.00`–`02.09.01`, confirming the early-vs-late near-water coverage step is driven by the TROPOMI processor upgrade (starting `02.06.00`).

---

## Task C — Manuscript Figure 11b (`Fig11b.png` / `.svg`)

- **Route Taken:** **Found original plotting code** in `scripts/experiment8_co2_hotspots.py` (which draws the two-panel figure `figures/fig13_co2_hotspots.png/.svg` = manuscript Figures 11a and 11b).
- **What Was Done:** Patched `experiment8_co2_hotspots.py` in memory (`scripts/task_c_fig11b.py`, without modifying `scripts/` or `data/`), reran `daily_anomalies()`, `anomaly_grid()`, and `sam_scenes(Winds())`, verified exact numerical agreement against `oco_xco2_anomaly_grid.csv` (175 rows, max `|diff| = 5.94e-08`) and `oco3_sam_accra.csv` (6 rows, `0.00e+00` diff on `Q_Mt_yr` and `Q_sd_Mt_yr`), and updated panel (b)'s y-axis label to:
  > `Flux (Mt CO₂ yr⁻¹), annualized single overpass; bars = wind sensitivity`

---

## Task D — National TROPOMI XCH₄: Equal-Weight vs. Overpass-Day Pooled Climatology (`D_pooled_vs_equal.csv`)

Computed on the WP2 national TROPOMI XCH₄ monthly table (91 year-months, 1,452 overpass days, Jan 2019–Aug 2026):

| Method | Detrending | Amplitude (ppb) | Peak Month | Trough Month |
|---|---|---:|---|---|
| Equal weight per year | None (raw) | **28.84** | Feb (1913.23) | Jul (1884.39) |
| Pooled (overpass-day weighted) | None (raw) | **29.60** | Oct (1916.00) | Jul (1886.39) |
| Equal weight per year | WP2 OLS (`+10.00 ppb/yr`) | **33.01** | Feb (1876.96) | Jul (1843.95) |
| Pooled (overpass-day weighted) | WP2 OLS (`+10.00 ppb/yr`) | **33.00** | Feb (1876.81) | Jul (1843.81) |

*(Reference: day-weighted WLS trend `+10.18 ppb/yr` gives pooled detrended amplitude `33.12 ppb`.)*

- **August overpass-day share from largest single year:** **2026** contributes **8 of 29** August overpass days (**27.59%**; followed by 2020 with 7/29 = 24.14%, while 2019, 2021, 2022, 2024, 2025 each have 2–3 days and 2023 has 0).
- Weighting by overpass days pulls raw August up by `+4.24 ppb` (`1886.63 → 1890.88 ppb`) because 2026 sits at the top of the upward trend; after detrending, the August shift shrinks to `+1.29 ppb` (`1846.08 → 1847.36 ppb`) and the full-cycle amplitude is essentially unchanged (`33.01` vs. `33.00 ppb`).

---

## Task E — Section 3.3 Hierarchical Climatology Replication & Detrending (`E_hierarchical_replication.csv`)

- **Script Search:** No script in the repository implements the Section 3.3 hierarchical climatology (consistent with WP7). Implemented directly from `data/processed/*_ghana.parquet` (monthly sounding means within each year with `>= 10` TROPOMI or `>= 5` OCO QC-passed soundings, averaged with equal weight per year), both raw and after subtracting the WP2 trend `b*(t - 2019)`.

| Series | Window | Retained Yr-Mo | Published | Raw Hierarchical | Peak / Trough (Raw) | WP2 Trend `b` | Detrended Hierarchical | Peak / Trough (Det.) | WP2 `A1_new` (ref) |
|---|---|---:|---:|---:|---|---:|---:|---|---:|
| **OCO pooled** (`>=5`) | Jan 2019–Jun 2026 | 71 | **10.2 ppm** | **10.16 ppm** | May / Aug | `+2.572` | **8.38 ppm** | Apr / Sep | 8.04 ppm |
| **OCO-2** (`>=5`) | Jan 2019–Mar 2026 | 63 | **8.1 ppm** | **8.12 ppm** | May / Aug | `+2.575` | **7.48 ppm** | Apr / Sep | 8.00 ppm |
| **OCO-3** (`>=5`) | Aug 2019–Jun 2026 | 43 | **16.7 ppm** | **16.71 ppm** | Apr / Aug | `+2.562` | **9.29 ppm** | Apr / Sep | 8.28 ppm |
| **TROPOMI** (`>=10`) | All rows (to Sep 2026) | 90 | **41.6 ppb** | **33.04 ppb** | Oct / Aug | `+10.005` | **35.66 ppb** | Oct / Aug | 33.01 ppb |
| **TROPOMI** (`>=10`) | Jan 2019–Aug 2026 (dedup) | 89 | 41.6 ppb | **32.86 ppb** | Oct / Aug | `+10.005` | **35.48 ppb** | Oct / Aug | 33.01 ppb |
| **TROPOMI** (`>=10`) | Pre-Aug 2026 (`<2026-08-01`) | 88 | 41.6 ppb | **41.21 ppb** | Oct / Aug | `+10.005` | **37.88 ppb** | Oct / Aug | 33.01 ppb |

- **Key Diagnostics:**
  - **CO₂:** Exact replication to 0.1 ppm (`10.16 → 10.2`, `8.12 → 8.1`, `16.71 → 16.7`). Raw OCO-3 (`16.71 ppm`) is inflated by secular trend aliasing because OCO-3 April comes solely from **2025** (`428.51 ppm`, `n = 33`) while August comes exclusively from **2020–2022** (`411.80 ppm`). Detrending brings OCO-3 down to **9.29 ppm**, aligned with OCO-2 (**7.48 ppm**) and pooled OCO (**8.38 ppm**).
  - **TROPOMI:** The 18 Sep 2026 `sync_s5p.py` update added late-August 2026 (318 soundings at `1934.2 ppb`), raising the multi-year August mean from `1876.9` to `1885.1 ppb` and shifting raw hierarchical amplitude from `41.21` (pre-Aug 2026, within `0.4 ppb` of published `41.6 ppb` due to 75 superseded granules) to `33.04 ppb`. Detrending gives **35.66 ppb** (full record) / **37.88 ppb** (pre-Aug 2026).
