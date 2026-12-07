WP1a: TROPOMI CH4 processing manifest. Read-only on data/; analysis data not changed.
Script: revision/scripts/wp1a_manifest.py   Console output: WP1_printout.txt

Files used:
  data/S5P_CH4_HiR/*.nc (3,545 names; the pipeline globs '*.nc' non-recursively, so the 75 files in _superseded/ are not analysed)
  data/processed/TROPOMI_CH4_ghana.parquet (columns source_file, quality_pass, time) for per-file sounding counts
Definitions:
  retrieved = rows of the parquet from that file (Ghana-clipped); retained = rows with quality_pass == True (qa_value > 0.5)
  quarter = calendar quarter of the granule start time (UTC)
  rule = per orbit keep the best stream (RPRO > OFFL > NRTI); all granules of the winning stream are kept
         (same as scripts/extract_tropomi_scenes.py). A literal "one file per orbit" would remove real granules.
Outputs:
  WP1_manifest.csv       all 3,620 file names (3,545 analysed + 75 _superseded, see `location`), parsed fields, counts, kept_by_rule
  WP1_duplicates.csv     the 39 orbits present in two streams, one row per orbit x stream
  WP1_history_table.csv  quarter x stream x processor version: files, retained, retrieved, files/retained after the rule
