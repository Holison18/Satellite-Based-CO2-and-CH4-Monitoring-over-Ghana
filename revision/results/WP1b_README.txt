WP1b: TROPOMI XCH4 trend sensitivity. Read-only on data/.
Script: revision/scripts/wp1b_trend.py   Console output: WP1b_printout.txt

Method (the manuscript text is NOT in the repository; method taken from scripts/experiment9_cross_instrument.py::dlm_growth,
which its docstring and experiments.md identify as the Section 3.3 estimator): unobserved-components model, local linear trend +
12-month seasonal (2 harmonics), ML fit, on monthly means of QC-passed soundings; trend = time-averaged smoothed slope x 12,
SE = time-averaged smoothed-slope SE x 12, 95% interval = +/-1.96 SE. Replication check: running that code on its original input
gives 9.739 +/- 2.254 [5.32, 14.16], identical to cross_instrument_metrics.csv (WP1_trend_replication.csv).
Monthly aggregation as coded = mean over soundings in the month (docstring says "monthly means of daily means"; that variant gives 9.83 +/- 2.07).

Files: data/processed/TROPOMI_CH4_ghana.parquet (time, value, quality_pass, source_file), revision/results/WP1_manifest.csv (stream, version, kept_by_rule, start)
Filters: quality_pass (qa_value > 0.5); rows from the 54 NRTI files removed by the duplicate rule; time < 2026-09-01 (Jan 2019-Aug 2026).
Fits: 1 baseline; 2 time >= 2019-08-06; 3 stream == RPRO (all RPRO files); 3b RPRO 02.04.00 only (extra, see note);
      4 baseline + 3 step regressors (extra 4b uses alternative dates). Step regressor = fraction of each month on/after the step date.
Output: WP1_trend_sensitivity.csv (one row per fit; months = months with data / months in span).
