WP3: local revisit gaps and single-day region-months. Read-only on data/.
Script: revision/scripts/wp3_gaps.py   Console output: WP3_printout.txt
Files used: data/processed/{TROPOMI_CH4,OCO-2_CO2,OCO-3_CO2}_ghana.parquet (lat, lon, time, quality_pass; TROPOMI also source_file),
  revision/results/WP1_manifest.csv (duplicate rule), data/gadm41_GHA_shp/gadm41_GHA_1.shp (admin-1 regions -> zones),
  data/processed/covariates/sounding_cells_region_month.parquet (cross-check only).
Filters: quality_pass == True (TROPOMI qa_value > 0.5); Jan 2019-Aug 2026; TROPOMI after the duplicate rule (863,167 soundings).
Gaps: cell = 0.25 deg (floor(lat/0.25), floor(lon/0.25)); unit = (cell, zone), because each sounding gets both; distinct UTC dates;
  gap = days between consecutive distinct dates (includes the long wet-season gaps). Cells with a single date have no gaps (counted in n_cells,
  excluded from the gap medians: n_cells_with_gap_stats). Summary = median across units of the median, 90th percentile and longest gap.
Zones: South/Middle/North from the admin-1 regions as in scripts/experiment6_zonal_modis.py. Text S1 is NOT in the repository; please check it uses the same regions.
Eligibility: Section 2.3.2 is NOT in the repository. Rule used = the code's (experiment4 MIN_SOUNDINGS_PER_CELL, experiment5/6 MIN_PASS_FOR_VALUE):
  region x year x month with >= 5 QC-passed soundings. Cross-check vs the existing cells file: OCO-2 258 and OCO-3 158 identical; TROPOMI 982 vs 990 (the
  existing file predates the duplicate rule / Aug 2026 cut). Variant: also >= 10 distinct days (TROPOMI) or >= 5 (OCO-2, OCO-3).
Outputs: WP3_local_gaps.csv (zone x product), WP3_single_day_months.csv, WP3_cell_gaps.csv (every cell-zone unit), WP3_printout.txt
Update: WP3_single_day_months.csv also has remaining_if_min_days_2 / _3 (and regions still represented) for every product, as OCO thresholds of 5 days leave 0 (OCO-2) and 5 (OCO-3) region-months.
