WP8: figure label updates. Read-only on data/.
Script: revision/scripts/wp8_figure_labels.py (console log: WP8_printout.txt, incl. columns/dtypes/rows of every parquet read). Label list: WP8_label_changes.csv
Method: scripts/experiment2_seasonal_retention.py and scripts/experiment6_zonal_modis.py are NOT modified. The wrapper patches the label strings in memory
  (each replacement asserted) and calls their own plot_fig3 / plot_fig8 / plot_fig9 on the same data, figsize and 300 dpi. Output: revision/results/figures/ (.png + .svg).
Done: Figure 4 = fig3_seasonal_retention; Figure S1 = fig8_zonal_availability_vs_cloud; Figure 6 = fig9_zonal_seasonal_cycles (repo name; no 'seasonal_availability' file exists).
NOT done: Figure 11b. No script in scripts/, sam_reconciliation/ or revision/scripts/ draws a wind-sensitivity / SD-across-ERA5-winds axis;
  the SAM figures in the repo (fig18_oco3_sam_map, fig19_sam_urban_vs_background) have no such axis. Nothing was guessed.
Size: figure sizes are unchanged; PNG pixel dimensions grow slightly (bbox_inches='tight') because the new text is longer (fig3 2147x1479 -> 2147x1521,
  fig8/fig9 +18 px each way). Panel (a) band label and panel (c) x-axis text of Figure 4 are wrapped on two lines (one line collided / overflowed).
