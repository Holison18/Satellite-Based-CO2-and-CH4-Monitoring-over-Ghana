WP4: scene-level urban test, Accra-Tema OCO-3 SAM. Read-only on data/; quality filters unchanged (quality_pass).
Script: revision/scripts/wp4_sam.py   Console output: WP4_printout.txt
Files used: data/processed/OCO-3_CO2_ghana.parquet (lat, lon, time, value, quality_pass, operation_mode, source_file), data/era5/hourly (ERA5 winds via scripts/era5_winds.py),
  data/processed/covariates/oco3_sam_accra.csv (comparison of the reproduced scene contrasts only).
Centre = (5.63 N, 0.10 W) (ACCRA in experiment8); radius 0.3 deg, planar degrees; SAM = operation_mode 4; 538 soundings on 12 dates reproduced.
Main background = experiment8b's: QC-passed nadir+glint (modes 0,1) over Ghana in the same year-month. Reproduced pooled -0.275 ppm (Welch p = 0.012, urban n = 538, bg n = 2712).
Per-date difference = date's urban mean minus its year-month background mean. 2026-05-17 has no nadir/glint soundings that month, so 11 of 12 dates have a difference.
Alternatives: (B) same-day retained SAM soundings 0.3-1.0 deg from centre; (C) nadir/glint with lat < 7 N, same year-month.
Tests on per-date differences: one-sample t (two-sided), 95% t interval, exact Wilcoxon signed-rank (two-sided).
Wind scenes: experiment8.sam_scenes() logic (>=50 retained, centroid <= 0.55 deg, ERA5 10 m wind, downwind 5-40 km / upwind -40 to -5 km, |y| < 25 km, >=5 per box);
  SE = sqrt(s_down^2/n_down + s_up^2/n_up) from the sounding scatter. Reproduces the saved contrasts (0.599, -0.200, 0.387, -0.059).
Outputs: WP4_scene_values.csv (12 rows, all three backgrounds), WP4_summary.csv, WP4_wind_scenes.csv (6 scenes, 4 usable), WP4_printout.txt
Extras in WP4_summary.csv: pooled Welch reference and a month-stratified pooled difference (weights = urban soundings per month).
WP4_TableS2_extended.csv: the six selected scenes (4 usable) with box counts/means/SDs, Welch t and p (two-sided and one-sided), plus the saved contrast, wind and flux columns from oco3_sam_accra.csv (column n_background_set_x_lt_-5km_saved is the background set, not the upwind box).
