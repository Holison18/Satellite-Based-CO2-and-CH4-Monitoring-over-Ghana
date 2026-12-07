WP6: robustness of the regional TROPOMI XCH4 differences (Equation 1, Section 3.4). Read-only on data/.
Script: revision/scripts/wp6_regional_effects.py   Console output: WP6_printout.txt
Equation 1 = scripts/experiment4_mixed_effects.py: cell mean ~ C(region) + C(season) + (1|year) + (1|month), region x year x month cells with >= 5 QC-passed soundings,
  statsmodels MixedLM (crossed variance components, REML). Effects = deviation from the unweighted mean of the 16 regions, 95% Wald CI (est +/- 1.96 se). The manuscript's +8.2 [5.6, 10.9] is reproduced.
Files used: data/processed/TROPOMI_CH4_ghana.parquet (lat, lon, time, value, quality_pass), data/processed/covariates/tropomi_ch4_anomalies.parquet (dalb, daot per pixel,
  matched on time+lat+lon; 97.9% of soundings matched, the 18,023 unmatched are kept), data/processed/covariates/tropomi_ch4_oversampled.npz (water mask), data/gadm41_GHA_shp/gadm41_GHA_1.shp.
Fits: (a) as published (experiment4's functions, unchanged); (b) (a) + variance component for year-month; (c) (b) after dropping soundings within 0.1 deg of water
  (MODIS NDVI<0 mask >0.5, dilated 5 cells of 0.02 deg, as the hotspot 'near water' rule) and soundings with |dALB| > 0.01 or |dAOT| > 0.01; (c2) as (c) but open-sea cells (no MODIS land value, NaN in the mask) also count as water.
Outputs: WP6_regional_effects.csv (region, fit, estimate, se, lo95, hi95, cells; four fits x 16 regions), WP6_regional_effects.png/.svg (fits a, b, c), WP6_printout.txt
Caveats: the per-pixel 0.01 threshold was designed for cluster-mean anomalies; applied to pixels it removes 72% of soundings (625,133 of 863,385). The saved water mask does not flag the open sea (NaN), hence c2.
