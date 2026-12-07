WP2 (steps 1-8 done). Read-only on data/.
Step 8: Fig6_detrended.png (300 dpi) / .pdf, script revision/scripts/wp2_fig6.py. "Figure 6" = the zone monthly-climatology figure, which is
  repo Figure 9 (figures/fig9_zonal_seasonal_cycles.png, scripts/experiment6_zonal_modis.py::plot_fig9). It has 15 panels (5 rows x South/Middle/North), not six;
  layout, colours, rows 1-4 and legend are unchanged, only the bottom row is replaced by the WP2 detrended TROPOMI XCH4 climatology
  (bars = detrended climatology minus its own 12-month mean, so bars are centred on zero; labels = number of years behind each month).
Script: revision/scripts/wp2_climatology.py   Console output: WP2_printout.txt

Files used: data/processed/{TROPOMI_CH4,OCO-2_CO2,OCO-3_CO2,GOSAT_CO2,GOSAT_CH4,GOSAT-2_CO2,GOSAT-2_CH4}_ghana.parquet (time, value, quality_pass; TROPOMI also lat, lon, source_file),
  revision/results/WP1_manifest.csv (duplicate rule), data/gadm41_GHA_shp/gadm41_GHA_1.shp (zones as in scripts/experiment6_zonal_modis.py),
  data/processed/covariates/sounding_cells_region_month.parquet (only to replicate the old Figure 9 bottom row).
Filters: quality_pass == True (TROPOMI qa_value > 0.5); Jan 2019-Aug 2026; TROPOMI after WP1a duplicate rule (863,167 soundings).
Aggregation: overpass-day mean (UTC day; within the zone for zones) -> monthly value = mean of day means. No minimum number of days per month.
Pooled OCO = OCO-2 and OCO-3 soundings pooled, then day means. GOSAT-2 XCO2 and XCH4 are separate series (same 282 soundings).
Fit: value = a + b(t-2019) + sin/cos(2 pi t) + sin/cos(4 pi t), t = year + (month-0.5)/12, OLS. b = trend.
New climatology: subtract b(t-2019), mean by calendar month over years (equal weight per year). A1 = max-min of the 12 values; A2 = 2 sqrt(c^2+s^2) of the annual terms.
Old method (for comparison): monthly value minus that year's mean of available months, mean by calendar month, A1_old = max-min (the Figure 9 / experiment6 recipe, applied to the same monthly table).
  A1_old_fig9_exact_replication = the original Figure 9 numbers (region-month cells, >=5 passed soundings per zone-month) for TROPOMI zones.
Bootstrap: years resampled with replacement (each year's months kept together), 2000 draws, seed 0, draws lacking any of the 12 calendar months skipped (n_boot_valid).
TROPOMI common years: only calendar years with all 12 months in that series (WP2_TROPOMI_common_years.csv).
Outputs: WP2_amplitudes.csv (one row per product/zone), WP2_years_per_month.csv (step 6, single_year_only flag), WP2_TROPOMI_common_years.csv,
  WP2_climatologies.csv (the 12 numbers, new and old), WP2_monthly_tables.csv (step 1 tables).
Caveats: GOSAT XCO2/XCH4 have data in only 7 calendar months, so no 12-month climatology, A1 or bootstrap is possible (A2 is reported but unreliable).

Follow-up simulation: revision/scripts/wp2_simulation.py -> WP2_simulation.csv
  Truth = trend + annual/semi-annual harmonics fitted to each real monthly table (WP2_monthly_tables.csv); simulated data placed on the real year-months.
  Noise scenarios: none (sampling + trend only), iid (real residual SD), year (half the variance a per-year offset), days (variance ~ 1/overpass days). 1000 draws each (1 for 'none').
  Caveat: truth is exactly the fitted model (2 harmonics + linear trend), which favours the detrended/harmonic estimators; GOSAT excluded (7 calendar months only).
