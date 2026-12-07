WP5: split-period recurrence of the TROPOMI XCH4 hotspot clusters. Read-only on data/; nothing written there.
Scripts: revision/scripts/wp5_split_recurrence.py (main), revision/scripts/wp5_diag_water.py (coverage diagnostic). Console output: WP5_printout.txt
Method: scripts/experiment7_ch4_hotspots.py is NOT modified. The wrapper imports it, replaces e7.load_scenes in memory by a date-filtered version of the original
  generator (scene date = earliest pixel time of the orbit; early 2019-01-01..2022-12-31 = 624 scenes, late 2023-01-01..2026-08-31 = 546 scenes), and calls the script's own
  pass1_anomalies, artefact_regression, oversample, cell_stats, bh_qvalues, find_clusters with its constants (QA 0.5, 0.25 deg / 5x5 background, 0.02 deg grid, q < 0.01,
  >= 5 ppb, >= 30 scenes per cell, >= 25 cells). The artefact regression is refitted within each half. The MODIS water mask and Ghana mask come from the saved full-record npz.
Full-record clusters: find_clusters re-run on the saved full-record grids; identical to tropomi_ch4_hotspots.csv (12 clusters).
Numbering: Table 3 / figure numbering = rank by mean corrected enhancement (the figure labels clusters Index+1). Column `cluster` is that rank; `label_id` is the id stored in
  tropomi_ch4_hotspots.csv. "Cluster 11" = rank 11 = id 44 (Lake Bosumtwi); id 11 (Kpone) is also printed.
Per cluster, on the full-record cells: early_mean / late_mean = nanmean of the half's corrected enhancement over those cells (cells with no data in the half are ignored, so the
  mean can rest on few cells); early_scenes / late_scenes = median scenes per cell (0 means more than half the cells have no scene);
  recovered_* = a cluster found by the half-record search overlaps >= 50% of the full-record cluster's cells; recurs_both = early_mean >= 5 and late_mean >= 5 ppb.
Outputs: WP5_table3_recurrence.csv (required columns first, extras after), WP5_clusters_early.csv, WP5_clusters_late.csv, WP5_diag_coverage.csv, WP5_printout.txt
