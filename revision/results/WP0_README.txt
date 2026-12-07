WP0 (inventory + four checks). Read-only; nothing under data/ was modified.

Scripts: revision/scripts/wp0_inventory.py (A), revision/scripts/wp0_bcd.py (B, C, D)
Outputs:
  WP0_answers.txt           plain-English answers on top, supporting printouts below
  WP0_inventory.txt         task A
  WP0_B_counts.csv          task B: per product-gas retrieved/retained (all rows and Jan 2019-Aug 2026), season split, figure labels
  WP0_C_hotspot_domain.csv  task C: box, pixel counts, per-scene stats, reconciliation to Table 1
  WP0_D_gosat2.csv          task D: GOSAT-2 unique-sounding counts
  WP0_bcd_printout.txt      full console output of wp0_bcd.py (includes column/dtype/row-count of every input)

Files used:
  B, D: data/processed/{TROPOMI_CH4,OCO-2_CO2,OCO-3_CO2,GOSAT-2_CO2,GOSAT-2_CH4,GOSAT_CO2,GOSAT_CH4}_ghana.parquet
  C:    data/processed/covariates/tropomi_ch4_anomalies.parquet, tropomi_ch4_oversampled.npz,
        data/processed/tropomi_scenes/orbit_*.parquet (3,490 files), data/gadm41_GHA_shp/gadm41_GHA_0.shp
Filters:
  Retrieved = all rows in the *_ghana.parquet; Retained = quality_pass == True (as Table 1).
  Seasons as in experiment2: Harmattan = Nov-Mar, Wet = Apr-Oct, all years pooled.
  Window columns use 2019-01-01 <= time < 2026-09-01; the main counts use all rows, because that is what Table 1 shows.
  Ghana membership = pixel centre inside the GADM level-0 polygon (shapely.contains_xy).
  GOSAT-2 sounding identity = (source_file, time, lat, lon) rounded to 6 decimals.
Caveats: sea pixels are identified with the MODIS water mask saved in the npz (NaN = no MODIS land NDVI = open sea), a proxy.
