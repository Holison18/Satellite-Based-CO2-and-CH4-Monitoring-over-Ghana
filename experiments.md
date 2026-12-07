# Experiments Log

Running record of analyses performed on the Ghana satellite GHG archive.
Each entry documents method, results, and supporting figures so later
experiments can be reproduced or challenged.

---

## Experiment 1: Data Preprocessing and Harmonization

**Date:** 2026-09-22
**Code:** [`ghg_pipeline.py`](ghg_pipeline.py), [`run_pipeline.py`](run_pipeline.py)

### Method

Every granule across five satellite products (TROPOMI CH4, OCO-2 CO2, OCO-3
CO2, GOSAT CO2/CH4, GOSAT-2 CO2/CH4) was passed through a common four-step
pipeline:

1. **Extraction.** Each product's native format (netCDF4 for TROPOMI/OCO/
   GOSAT-2, HDF5 for GOSAT) was read with a product-specific extractor that
   pulls latitude, longitude, time, the gas mixing-ratio field, its reported
   uncertainty, and a quality flag into a common row-per-sounding schema.
2. **Spatial subsetting.** Each granule was clipped to Ghana with an exact
   point-in-polygon test (`clip_to_ghana`): a cheap bounding-box pre-filter
   first discards soundings clearly outside Ghana's extent, then a `shapely`
   prepared-geometry `contains` test is applied to the survivors against
   the official **GADM v4.1 level-0** boundary (`data/gadm41_GHA_shp/
   gadm41_GHA_0.shp`, confirmed by inspecting `ghg_pipeline.py`'s
   `load_ghana_boundary()`), not the earlier simplified `ghana_boundary.geojson`
   this section originally described. **Provenance note:** this repository
   has no version history, so exactly when the switch from the geojson
   outline to the GADM shapefile happened cannot be reconstructed here — only
   that the code and the current `data/processed/*.parquet` files agree on
   the GADM boundary now. The counts in the Results table below were
   corrected on 2026-09-23 to match what the current parquet files actually
   contain (see Experiment 2 for how this discrepancy was caught).
3. **Quality filtering.** Each product's own documented pass rule was
   applied and retained as a boolean `quality_pass` column (soundings that
   fail are kept in the output, not dropped, so downstream analysis can
   choose its own threshold):
   - TROPOMI CH4: `qa_value > 0.5` (product-team recommendation)
   - OCO-2 / OCO-3: `xco2_quality_flag == 0` (0=Good, 1=Bad)
   - GOSAT CO2/CH4: `totalPostScreeningResult == 0` (standard NIES
     convention, binary)
   - GOSAT-2 CO2/CH4: `x{co2,ch4}_quality_flag == 0`. GOSAT-2 uses its
     **own**, separate flag per gas (0=Good, 1=Fair, 2=Poor, 3=NG — a
     4-level convention, unlike every other product's binary flag). Only
     "Good" passes, to keep the same strict convention used everywhere
     else in the pipeline. Note this is *not* the same field as GOSAT-1's
     `totalPostScreeningResult`, despite both missions being NIES products
     — the two flags have different names, different value ranges, and
     were confirmed (Experiment 0 pushback check) to disagree in their raw
     values between CO2 and CH4 for the same sounding even when their
     "Good" sets happen to coincide.
4. **Unit harmonization.** CO2 is reported as ppm across all products with
   no conversion needed. CH4 required harmonizing to a common unit of ppb:
   TROPOMI already reports ppb; GOSAT and GOSAT-2 report CH4 in ppmv/ppm and
   are multiplied by 1000 in the extractor. GOSAT-2's `invalidValue`
   attribute (-999.0) is not a standard netCDF `_FillValue`, so it is
   masked explicitly rather than relying on automatic masking.

Output: one Parquet file per product-gas combination
(`data/processed/<product>_<gas>_ghana.parquet`) with a shared schema —
`product, gas, lat, lon, time, value, value_unit, uncertainty, quality_raw,
quality_pass, source_file` (plus `operation_mode` for OCO-2/OCO-3) — so
every later test in this log applies identically across products, and a
monthly coverage plot (`images/*_coverage.png`) per combination.

### Results

All raw files currently in the five product folders were processed with
zero extraction errors: 3,545 TROPOMI granules, 2,576 OCO-2 granules, 2,073
OCO-3 granules, 66+60 GOSAT monthly archives, and 2,581 GOSAT-2 daily files.

| Gas | Product | Retrieved (Ghana-clipped) | QC-passed |
|---|---|---:|---:|
| CO2 | OCO-2 | 130,987 | 26,278 |
| CO2 | OCO-3 | 84,059 | 18,557 |
| CO2 | GOSAT | 123 | 123 |
| CO2 | GOSAT-2 | 699 | 282 |
| **CO2 subtotal** | | **215,868** | **45,240** |
| CH4 | TROPOMI | 1,636,047 | 863,385 |
| CH4 | GOSAT | 103 | 103 |
| CH4 | GOSAT-2 | 699 | 282 |
| **CH4 subtotal** | | **1,636,849** | **863,770** |
| **Grand total** | | **1,852,717** | **909,010** |

"Retrieved" = rows surviving spatial clip + non-null value (a retrieval was
produced); "QC-passed" = the subset also passing the product's own quality
flag. GOSAT-2 CO2 and CH4 draw from the same 699 soundings (shared sounding
geometry per file) but their quality flags are evaluated independently —
in this record they happen to agree on which 282 pass, which is a property
of this specific archive, not a structural guarantee (verified directly:
CO2's raw flag only takes values {0,1} across these soundings while CH4's
takes {0,1,2}).

**Correction (2026-09-23):** the original version of this table (714/285 for
GOSAT-2, 131,857/27,218 for OCO-2, 84,435/18,546 for OCO-3, 1,648,509/869,738
for TROPOMI) did not match the `data/processed/*.parquet` files — it had
simply never been regenerated from them. There is no evidence any of the
underlying data was reprocessed to produce this correction; the parquet
files' modification times predate this fix, so the table above now just
reports what those files actually contain. The "Files contributing ≥1
sounding" column from the original table could not be reconstructed without
re-running extraction against the raw archive and has been dropped rather
than guessed.

### Figures

#### Figure 1: Multi-Sensor Temporal Coverage and Observation Density Overview
Consolidated comparison of all satellite streams over Ghana (2019–2026):
- **(a) Atmospheric CO₂ Products**: OCO-2 (Blue), OCO-3 (Coral Red), GOSAT (Brown), and GOSAT-2 (Lavender).
- **(b) Atmospheric CH₄ Products**: TROPOMI (Leaf Green), GOSAT (Brown), and GOSAT-2 (Lavender).
- **(c) Monthly Availability Matrix**: 7-stream log₁₀ sounding density heatmap over 2019–2026.

![Figure 1: Multi-Sensor Temporal Coverage Overview](figures/fig1_temporal_coverage_overview.png)

#### Figure 2: Spatial Sampling Geometry of Quality-Filtered Satellite GHG Soundings over Ghana (2019–2026)
5-panel comparative spatial sampling geometry over Ghana (GADM v4.1 boundary) with identical subplot dimensions, aspect ratios, and heights:
- **(a) TROPOMI CH₄**: Full-coverage contiguous swath soundings (N = 863,385; Leaf Green).
- **(b) OCO-2 CO₂**: 16-day repeating Sun-synchronous orbit tracks (N = 26,278; Blue).
- **(c) OCO-3 CO₂**: Inclined ISS precessing tracks and SAM target rasters (N = 18,557; Coral Red).
- **(d) GOSAT CO₂ & CH₄**: Discrete targeted point soundings from GOSAT's two independently-screened
  L2 products (N = 123 CO₂, 103 CH₄; Brown). Panel plots each unique sounding location once —
  a spatial join on (lat, lon, time) between the two products found 64 soundings retrieved in both
  gases, 59 CO₂-only, and 39 CH₄-only, i.e. 162 unique locations plotted from 226 total (CO₂+CH₄)
  QC-passed rows.
- **(e) GOSAT-2 CO₂ & CH₄**: Discrete intelligent-pointing soundings (N = 282; Lavender). Unlike
  GOSAT, GOSAT-2's CO2 and CH4 retrievals share one sounding geometry per file (see Results above), so
  no deduplication is needed here.

![Figure 2: Spatial Sounding Distribution over Ghana](figures/fig2_spatial_sounding_distribution.png)

#### Per-Product Coverage Figures (Counts & QC Pass Rate %)
Dual-panel figures showing (a) total retrieved soundings (neutral silver-gray) vs. QC-passed soundings
(sensor signature color) per month, and (b) monthly QC pass retention rate (%):

- **TROPOMI CH₄**:
![TROPOMI CH4 coverage](figures/TROPOMI_CH4_ghana_coverage.png)

- **OCO-2 CO₂**:
![OCO-2 CO2 coverage](figures/OCO-2_CO2_ghana_coverage.png)

- **OCO-3 CO₂**:
![OCO-3 CO2 coverage](figures/OCO-3_CO2_ghana_coverage.png)

- **GOSAT CO₂**:
![GOSAT CO2 coverage](figures/GOSAT_CO2_ghana_coverage.png)

- **GOSAT CH₄**:
![GOSAT CH4 coverage](figures/GOSAT_CH4_ghana_coverage.png)

- **GOSAT-2 CO₂**:
![GOSAT-2 CO2 coverage](figures/GOSAT-2_CO2_ghana_coverage.png)

- **GOSAT-2 CH₄**:
![GOSAT-2 CH4 coverage](figures/GOSAT-2_CH4_ghana_coverage.png)

### Notes / Caveats

- **Boundary is GADM v4.1 level-0, not the originally-planned simplified
  outline.** The code (`load_ghana_boundary()` in `ghg_pipeline.py`) and the
  current parquet files agree on this. The provenance concern this bullet
  originally raised (unverified source/version) no longer applies to the
  shapefile in use, but this repo has no version history to confirm when or
  how the switch happened, so treat that part of the story as unconfirmed —
  only the current state (GADM v4.1 shapefile, confirmed present at
  `data/gadm41_GHA_shp/gadm41_GHA_0.shp`) is verified.
- **TROPOMI processor/stream heterogeneity** (RPRO/OFFL/NRTI, v02.02.00–
  v02.09.01) and the **7×7 km² → 5.5×7 km² pixel-size change on 6 Aug 2019**
  are both present in this harmonized table and are not corrected for at
  this stage — they are documented in `section2.md` §2.2.1 and will need
  to be accounted for in any trend-estimation experiment.
- QC-passed fraction varies enormously by product (GOSAT/GOSAT-2 ~40-100%
  on very small samples vs. OCO-2/OCO-3 ~20% vs. TROPOMI ~53%) — this
  reflects each mission's own screening strictness, not a pipeline
  artifact, but means naive cross-product comparison of raw sounding
  counts would be misleading without normalizing by QC-passed volume.

---

## Experiment 2: Seasonal Covariation of QC Retention (Harmattan vs. Wet Season)

**Date:** 2026-09-23
**Code:** [`scripts/experiment2_seasonal_retention.py`](scripts/experiment2_seasonal_retention.py)

### Method

Motivated by Experiment 1's note that QC-passed fraction varies enormously
by product, this experiment asks a narrower question: within each product,
does that fraction itself vary with season, in a way that would constrain
how any later concentration trend should be read?

Every sounding in the seven harmonized `data/processed/*.parquet` tables was
assigned to one of two calendar-month seasons by its `time` column:

- **Harmattan** (dry, dust-laden): November–March
- **Wet season** (monsoon, cloud-prone): April–October

For each product-gas combination, the QC pass rate (`quality_pass` mean) was
computed within each season and also overall (both seasons combined). Because
Experiment 1 already established that absolute QC-pass rates are not
comparable across products (a strict binary flag vs. a lenient one, a
targeted vs. a swath instrument), each seasonal rate is additionally divided
by that same product's own overall rate to give an **internally normalized
availability ratio**:

```
normalized_ratio = seasonal_retention_rate / that_product's_own_overall_retention_rate
```

A ratio of 1.0 means "typical for this product's own baseline"; values above
or below 1.0 show relative seasonal lift or suppression on a scale that is
comparable across products regardless of each one's absolute strictness.

### Results

| Product | Gas | Season | Total | Passed | Retention % | Overall % | Norm. Ratio |
|---|---|---|---:|---:|---:|---:|---:|
| GOSAT | CH4 | Harmattan | 101 | 101 | 100.0% | 100.0% | 1.00x |
| GOSAT | CH4 | Wet | 2 | 2 | 100.0% | 100.0% | 1.00x |
| GOSAT | CO2 | Harmattan | 119 | 119 | 100.0% | 100.0% | 1.00x |
| GOSAT | CO2 | Wet | 4 | 4 | 100.0% | 100.0% | 1.00x |
| GOSAT-2 | CH4 | Harmattan | 532 | 226 | 42.5% | 40.3% | 1.05x |
| GOSAT-2 | CH4 | Wet | 167 | 56 | 33.5% | 40.3% | 0.83x |
| GOSAT-2 | CO2 | Harmattan | 532 | 226 | 42.5% | 40.3% | 1.05x |
| GOSAT-2 | CO2 | Wet | 167 | 56 | 33.5% | 40.3% | 0.83x |
| OCO-2 | CO2 | Harmattan | 107,439 | 23,231 | 21.6% | 20.1% | 1.08x |
| OCO-2 | CO2 | Wet | 23,548 | 3,047 | 12.9% | 20.1% | 0.64x |
| OCO-3 | CO2 | Harmattan | 61,217 | 15,496 | 25.3% | 22.1% | 1.15x |
| OCO-3 | CO2 | Wet | 22,842 | 3,061 | 13.4% | 22.1% | 0.61x |
| TROPOMI | CH4 | Harmattan | 1,317,093 | 802,166 | 60.9% | 52.8% | 1.15x |
| TROPOMI | CH4 | Wet | 318,954 | 61,219 | 19.2% | 52.8% | 0.36x |

Every product-gas combination with a usable sample (i.e. excluding GOSAT,
see caveats) sits **above 1.0x in Harmattan and below 1.0x in the wet
season** — the direction of the seasonal effect is consistent across five
independent instruments with five different quality-screening conventions.
The magnitude varies: TROPOMI CH4 shows the strongest suppression (retention
falls to 0.36x its own baseline in the wet season — from 60.9% to 19.2%
pass rate), OCO-2/OCO-3 CO2 show a moderate effect (~0.61–0.64x), and
GOSAT-2 shows the weakest (~0.83x). This ordering is physically consistent
with retrieval method: TROPOMI and OCO-2/3 are passive SWIR sounders whose
quality flags are dominated by cloud/aerosol contamination, which the
Harmattan's dry, largely cloud-free skies favor and the monsoon's cloud
cover suppresses; GOSAT-2's smaller, more targeted sounding set is less
exposed to this effect in this sample.

### Figure

![Figure 3: Monthly and seasonal QC retention](figures/fig3_seasonal_retention.png)

#### Figure 3: Monthly and Seasonal QC Retention

**Replotted 2026-10-20** (`plot_fig3()`) as three panels, styled to the
CLAUDE.md visualization guidelines. It has a sans-serif font, a light grid,
and direct labels instead of a legend. It is saved to `figures/` as SVG and
300 dpi PNG. All error bars are 95% bootstrap intervals over overpass days.
- **(a) Monthly profile.** One small panel per product (GOSAT omitted). Each
  month's retention is divided by the product's overall rate and shown on a
  log2 axis. Months run Jul→Jun so the shaded Harmattan block (Nov–Mar) is
  contiguous. Hollow markers are months with fewer than 10 overpass days.
- **(b) Seasonal retention.** Harmattan (ochre circle) and wet season (blue
  square) per product, with the all-season rate as a black tick. Row labels
  give usable soundings, Harmattan → wet.
- **(c) Wet ÷ Harmattan retention.** One ratio per product, log2 axis. 95%
  intervals: TROPOMI 0.32× (0.26–0.37), OCO-3 0.53× (0.34–0.82), OCO-2
  0.60× (0.37–0.91), GOSAT-2 0.79× (0.55–1.08). GOSAT is greyed
  (pre-screened, 4 wet-season soundings).

Rows are sorted by effect size. GOSAT-2 CO₂/CH₄ and GOSAT CO₂/CH₄ are each
drawn once. The seasons keep the same colour and marker shape in every panel.

**What the monthly view adds.** TROPOMI's profile is a clean seasonal
cycle: about 1.1–1.3× Nov–Feb, already down to 0.55× in March, and lowest in
Jul–Aug (~0.04×) before recovering through Sep–Oct. The calendar
split fits it well, apart from March behaving like a wet month. OCO-2 and
OCO-3 are noisier. February and March are already low, and Sep–Oct sit
near baseline. So for the OCO sensors the Nov–Mar / Apr–Oct boundaries cut
across the real transition, and their seasonal ratios understate how peaked
the December maximum is (see the season-boundary caveat below).

The previous versions are kept in the script: the efficiency–volume bubble
plot (`plot_efficiency_volume()`, described next) and the two-panel ratio view
(`plot_seasonal_ratio()`).

##### Previous version (2026-09-28): efficiency–volume plot
- **x (log):** usable (QC-passed) soundings.
- **y:** QC retention %.
- **Points:** one per product and season. Harmattan is an ochre circle and
  the wet season a blue square. A grey arrow runs from each product's
  Harmattan point to its wet-season point.
- **Bubble area:** the retrieved (pre-QC) volume on a log scale, with a size
  key. This is redundant with x and y (retrieved = passed ÷ retention) and
  is included as a reading aid. Squares are shrunk by π/4 so both shapes
  carry equal ink.
- **Quadrant lines:** drawn at the medians of the plotted points
  (~830 soundings on a log scale, 38% retention). The "upper right" label
  is therefore relative to this set of sensors, not an absolute standard.
- **GOSAT-2:** CO₂ and CH₄ are drawn once, because they are the same
  soundings with the same pass set.
- **GOSAT:** faded, and CO₂/CH₄ share one label.

**Reading.** Only TROPOMI's Harmattan point lies in the upper right. Every
product moves down-left into the wet season. TROPOMI falls the furthest on
retention (60.9 → 19.2%) yet stays the highest-volume product in both
seasons. OCO-2 and OCO-3 overlap almost exactly in the wet season. GOSAT
sits at 100% retention only because its archive is pre-screened.

The vertical bars are 95% bootstrap intervals that **resample whole
overpass days** (2,000 resamples, days resampled within each season). A
sounding-level binomial interval would be far too narrow, since soundings
from one overpass share their cloud and aerosol conditions (the same
pseudoreplication issue as Experiment 3). Season colours are a validated
CVD-safe pair (ΔE 22.7), and each season also has its own marker shape.
Saved as PNG (600 dpi) and vector PDF. The earlier ratio view is still
available as `plot_seasonal_ratio()` in the script.

**What the intervals add (2026-09-25):** the wet-season ratio intervals are
- TROPOMI: 0.30–0.42×
- OCO-2: 0.41–0.92×
- OCO-3: 0.40–0.86×
- GOSAT-2: 0.62–1.06×

The first three exclude 1. **GOSAT-2's interval includes 1**, so its
wet-season suppression (0.83×) is not distinguishable from no seasonal
effect at the overpass-day level. The claim above that the direction is
consistent across instruments should rest on TROPOMI, OCO-2 and OCO-3.
GOSAT-2 is consistent in direction but not significant.

### Notes / Caveats

- **GOSAT (product, not GOSAT-2) is not informative here.** Its wet-season
  sample is only 2 (CH4) and 4 (CO2) soundings total, both 100% passed —
  the same as its Harmattan and overall rates. A ratio of 1.00x in both
  seasons is the arithmetic result of dividing near-identical, near-saturated
  rates on a handful of points, not evidence of season-independence. This
  product should be excluded from any claim about the direction or
  magnitude of the seasonal effect; it is retained in the table only for
  completeness.
- **GOSAT-2 CO2 and CH4 rows are identical by construction, not
  coincidence.** As documented in Experiment 1, GOSAT-2's CO2 and CH4
  retrievals share the same 699 underlying soundings (same sounding
  geometry per file), and in this archive their "Good" quality sets happen
  to coincide exactly — so the seasonal split necessarily matches too. This
  is one data point about GOSAT-2's overall behavior, not two independent
  confirmations of the seasonal effect.
- **This measures retention among soundings that were already retrieved,
  not total data loss.** `quality_pass` is evaluated only on rows that
  survived extraction and Ghana-clipping (Experiment 1's "Retrieved"
  column); soundings that a product's own L1→L2 processing discarded before
  ever reaching these archives (e.g. scenes flagged unprocessable for cloud
  cover upstream of the L2 quality flag) are invisible to this analysis.
  The seasonal suppression measured here is therefore a **lower bound** on
  the true seasonal swing in usable data — the wet-season shortfall in
  concentration data downstream is at least this large, likely larger.
- **Season boundaries are a calendar-month simplification.** Harmattan
  onset/retreat varies year to year and regionally within Ghana; a fixed
  Nov–Mar / Apr–Oct split will misclassify some transitional days in either
  direction. This is not expected to change the direction of the effect
  given its size, but would matter for any analysis sensitive to the exact
  timing of the seasonal transition.
- **Downstream implication.** Because QC retention is season-dependent for
  every well-sampled product, any month-to-month or year-to-year comparison
  of concentration values computed only from QC-passed soundings is
  implicitly comparing samples of very different size and composition
  across the year. This is the caveat that should accompany every
  concentration result computed from this archive: apparent seasonal cycles
  in mean XCO2/XCH4 must be checked against this retention pattern before
  being interpreted as atmospheric signal rather than sampling artifact.

---

## Experiment 3: Spatial Variation Across GADM Level-1 (Administrative) Regions

**Date:** 2026-09-23
**Code:** [`scripts/experiment3_regional_variation.py`](scripts/experiment3_regional_variation.py)

> **Superseded by Experiment 4 (2026-09-23).** The Kruskal-Wallis/Levene's/
> post-hoc significance tests below are **pseudoreplicated** — they treat
> each sounding as an independent sample, when soundings from the same
> overpass/day/region are highly correlated, which inflated H and drove
> every p-value to ≈0 regardless of true effect size. The descriptive
> statistics (means, medians, IQRs) are still valid and unaffected. Do not
> cite this experiment's p-values or post-hoc pair counts; see Experiment 4
> for the corrected regional test and a mixed-effects model. In particular,
> Experiment 4 found the OCO-2/OCO-3 regional "differences" reported below
> **do not survive the fix** — they appear to have been pseudoreplication
> and the season-sampling confound (noted in the caveats below) rather than
> a real regional CO2 signal.

### Method

Every QC-passed sounding was assigned to one of Ghana's 16 GADM v4.1
level-1 regions (`data/gadm41_GHA_shp/gadm41_GHA_1.shp`) — the
administrative unit policy actually operates at, one level finer than the
national boundary used in Experiment 1 — via an exact point-in-polygon
test (`shapely.contains_xy`, vectorized for speed on TROPOMI's 863k
points). Every QC-passed sounding across all seven product-gas
combinations matched exactly one region; there were no unmatched or
multiply-matched points to resolve.

Analysis was run **per product-gas combination, not pooled across
instruments** — for the same reason given in Experiment 2: different
instruments have different calibration and, critically, very different
spatial sampling patterns (TROPOMI: full daily swath; OCO-2/OCO-3: narrow
repeating orbit tracks; GOSAT/GOSAT-2: a handful of fixed target points —
see Experiment 1's Figure 2). Pooling would let "which instrument happened
to fly over this region" masquerade as "regional atmospheric difference."

For each product-gas, per region: n, mean, median, std, IQR, min, max, and
the % of that region's soundings falling in Harmattan vs. wet season (using
Experiment 2's season definition) — reported because Experiment 2 already
showed retention covaries with season, and Ghana's regions run roughly
north–south along that same climate gradient, so a raw regional difference
could be real spatial atmospheric variation or could be an artifact of
which season a region happened to be sampled in more.

Formal significance testing (**Kruskal-Wallis** across the 16 regions,
**Levene's test**, center='median', for dispersion, and **pairwise
Mann-Whitney U with Benjamini-Hochberg FDR correction** as post-hoc where
Kruskal-Wallis was significant) was run only for the three well-powered
combinations — **TROPOMI CH4, OCO-2 CO2, OCO-3 CO2**. GOSAT and GOSAT-2
(123–282 soundings total spread over 16 regions) get descriptive stats
only: most regions have single-digit or zero soundings, and a formal test
there would be noise dressed up as a result. (Mann-Whitney U + FDR is used
in place of Dunn's test, which would need an extra dependency this project
doesn't otherwise use — it is the standard, slightly more conservative
substitute, not a claim of numerical identity with Dunn's.)

### Results

**TROPOMI CH4** (863,385 QC-passed soundings, all 16 regions populated):

| Region | n | Mean | Median | Std | IQR | Min | Max | % Harmattan |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Ahafo | 11,854 | 1918.37 | 1923.30 | 30.80 | 45.62 | 1768.71 | 2012.73 | 98.60 |
| Ashanti | 47,072 | 1917.85 | 1922.74 | 33.27 | 48.16 | 1350.88 | 2025.83 | 97.96 |
| Bono | 42,563 | 1912.87 | 1916.79 | 30.42 | 46.38 | 1580.25 | 2006.92 | 97.03 |
| Bono East | 75,909 | 1913.32 | 1917.80 | 33.96 | 46.51 | 1375.85 | 2009.46 | 95.46 |
| Central | 7,293 | 1929.04 | 1934.70 | 31.48 | 44.65 | 1790.42 | 2003.15 | 94.95 |
| Eastern | 22,591 | 1921.10 | 1927.39 | 33.65 | 44.16 | 1360.48 | 2041.06 | 97.49 |
| Greater Accra | 2,979 | 1939.25 | 1944.23 | 31.30 | 39.25 | 1831.31 | 2024.75 | 92.41 |
| North East | 63,755 | 1910.45 | 1913.65 | 28.54 | 42.37 | 1600.65 | 1991.07 | 90.19 |
| Northern | 149,620 | 1912.71 | 1916.18 | 29.87 | 44.51 | 1629.94 | 2000.58 | 92.18 |
| Oti | 24,908 | 1917.65 | 1922.59 | 32.08 | 42.81 | 1637.14 | 2003.08 | 96.94 |
| Savannah | 186,162 | 1908.98 | 1912.10 | 31.92 | 44.37 | 1223.14 | 2009.30 | 92.61 |
| Upper East | 57,278 | 1907.09 | 1909.52 | 28.53 | 41.81 | 1646.61 | 1986.12 | 88.01 |
| Upper West | 139,632 | 1905.11 | 1908.10 | 29.24 | 42.12 | 1398.37 | 2002.55 | 89.82 |
| Volta | 10,951 | 1922.10 | 1928.35 | 35.21 | 49.23 | 1679.11 | 2041.34 | 96.44 |
| Western | 8,009 | 1930.40 | 1935.73 | 29.15 | 41.54 | 1824.40 | 2015.91 | 97.94 |
| Western North | 12,809 | 1921.29 | 1927.25 | 31.08 | 45.78 | 1797.23 | 2026.41 | 99.13 |

Kruskal-Wallis: H=26,678.00, p≈0, ε²=0.0309. Levene's (median-centered):
W=205.55, p≈0. Post-hoc: 114/120 region pairs significant after FDR.

**OCO-2 CO2** (26,278 QC-passed soundings, all 16 regions populated):

| Region | n | Mean | Median | Std | IQR | Min | Max | % Harmattan |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Ahafo | 85 | 412.11 | 410.73 | 4.00 | 1.01 | 409.69 | 424.25 | 100.00 |
| Ashanti | 808 | 420.31 | 421.14 | 3.07 | 1.31 | 407.81 | 426.21 | 96.16 |
| Bono | 652 | 415.65 | 412.33 | 5.53 | 11.54 | 409.81 | 426.33 | 100.00 |
| Bono East | 2,712 | 419.08 | 420.75 | 4.84 | 7.10 | 405.92 | 428.98 | 91.26 |
| Central | 269 | 414.47 | 414.58 | 4.67 | 7.15 | 406.39 | 424.21 | 35.32 |
| Eastern | 820 | 416.53 | 419.18 | 6.44 | 12.64 | 404.17 | 428.20 | 72.80 |
| Greater Accra | 526 | 417.53 | 419.31 | 4.94 | 7.66 | 407.27 | 427.06 | 53.99 |
| North East | 1,693 | 416.64 | 414.88 | 5.25 | 9.59 | 405.88 | 429.38 | 85.47 |
| Northern | 3,607 | 417.05 | 416.83 | 4.78 | 8.70 | 403.33 | 431.33 | 94.18 |
| Oti | 428 | 416.60 | 418.06 | 3.48 | 5.95 | 409.55 | 425.18 | 83.88 |
| Savannah | 7,292 | 417.59 | 416.81 | 5.38 | 9.27 | 406.21 | 431.05 | 92.10 |
| Upper East | 1,728 | 416.41 | 415.04 | 5.37 | 10.31 | 406.08 | 430.87 | 85.76 |
| Upper West | 5,410 | 416.30 | 415.84 | 5.56 | 10.28 | 402.58 | 430.33 | 87.67 |
| Volta | 184 | 415.83 | 415.70 | 3.98 | 5.58 | 402.53 | 427.42 | 50.54 |
| Western | 14 | 417.11 | 417.42 | 5.20 | 6.81 | 409.36 | 427.49 | 21.43 |
| Western North | 50 | 418.04 | 421.53 | 5.32 | 10.03 | 407.96 | 423.97 | 52.00 |

Kruskal-Wallis: H=1108.46, p≈0, ε²=0.0416. Levene's: W=113.23, p≈0.
Post-hoc: 79/120 pairs significant after FDR.

**OCO-3 CO2** (18,557 QC-passed soundings, all 16 regions populated):

| Region | n | Mean | Median | Std | IQR | Min | Max | % Harmattan |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Ahafo | 139 | 418.87 | 420.30 | 3.63 | 7.20 | 410.82 | 423.52 | 42.45 |
| Ashanti | 374 | 414.73 | 413.14 | 3.84 | 3.30 | 406.32 | 427.80 | 63.37 |
| Bono | 469 | 415.90 | 414.08 | 3.77 | 5.06 | 410.62 | 424.67 | 71.22 |
| Bono East | 585 | 416.66 | 414.78 | 3.69 | 7.31 | 411.31 | 425.10 | 98.12 |
| Central | 260 | 419.50 | 418.95 | 4.57 | 7.30 | 408.81 | 429.08 | 66.92 |
| Eastern | 1,057 | 420.99 | 421.07 | 4.73 | 8.24 | 408.55 | 429.09 | 79.19 |
| Greater Accra | 931 | 422.02 | 423.33 | 4.26 | 4.08 | 405.17 | 431.12 | 62.41 |
| North East | 1,618 | 417.20 | 415.32 | 4.90 | 8.03 | 406.51 | 428.84 | 91.84 |
| Northern | 3,413 | 418.35 | 417.01 | 5.04 | 5.12 | 407.74 | 432.52 | 96.02 |
| Oti | 255 | 417.36 | 418.13 | 4.48 | 6.48 | 399.13 | 426.94 | 52.94 |
| Savannah | 2,930 | 417.76 | 416.88 | 4.40 | 7.02 | 406.26 | 431.58 | 90.20 |
| Upper East | 2,575 | 417.16 | 414.79 | 5.73 | 10.13 | 407.32 | 432.59 | 94.33 |
| Upper West | 3,744 | 418.67 | 419.72 | 5.59 | 10.18 | 406.48 | 431.75 | 71.18 |
| Volta | 99 | 415.34 | 416.46 | 3.30 | 2.55 | 407.69 | 424.69 | 60.61 |
| Western | 84 | 422.02 | 422.61 | 2.10 | 2.05 | 412.01 | 425.03 | 3.57 |
| Western North | 24 | 421.37 | 421.78 | 1.84 | 1.53 | 416.65 | 423.66 | 8.33 |

Kruskal-Wallis: H=1604.73, p≈0, ε²=0.0857. Levene's: W=37.18, p≈0.
Post-hoc: 108/120 pairs significant after FDR.

**GOSAT / GOSAT-2 (descriptive only, no test run):** GOSAT CO2/CH4
soundings land in only 4 of 16 regions (Eastern, Greater Accra, Northern,
Upper West), with n as low as 1. GOSAT-2 reaches 11 of 16 regions but still
has regions with n=1 (Bono) — full tables are in the script output; not
reproduced here since none of it supports a significance claim.

Every region, for every well-powered combination, comes back statistically
significant on both location (Kruskal-Wallis) and dispersion (Levene's) —
but note the **effect sizes are small** (ε² = 0.03–0.09): with n in the
thousands to hundreds of thousands, Kruskal-Wallis will detect even tiny,
practically unimportant location shifts as "significant." The p≈0 values
say the regional differences are real and not due to chance; the ε²
values say they are modest in magnitude relative to within-region spread.

### Figure

![Figure 4: Regional distribution of QC-passed concentrations](figures/fig4_regional_variation.png)

#### Figure 4: Regional Distribution of QC-Passed Concentrations by GADM Level-1 Region

Box + strip plots (regions sorted by median) for the three well-powered
combinations: TROPOMI CH4, OCO-2 CO2, OCO-3 CO2. The strip overlay is
capped at 300 randomly-sampled points per region for legibility — TROPOMI
regions have up to 186,162 soundings, and plotting all of them collapses
the strip into a solid block that hides the boxplot underneath. The
boxplots and all reported statistics use the full, uncapped data; the cap
affects the scatter's visual texture only.

### Notes / Caveats

- **The seasonal-sampling confound is severe for OCO-2/OCO-3, much weaker
  for TROPOMI.** OCO-2's regional %-Harmattan ranges from **21% (Western)
  to 100% (Ahafo, Bono)** — a nearly 80-point spread — and OCO-3's ranges
  from **3.6% (Western) to 98% (Bono East)**. Since Experiment 2 showed
  retention is itself season-dependent, this means each OCO-2/OCO-3
  region's mean CO2 is computed from a very different seasonal mix of
  soundings, and **some (not necessarily all) of the regional CO2
  differences reported above may reflect this rather than real spatial
  atmospheric variation** — this cannot be disentangled without a
  season-stratified or seasonally-deseasonalized regional comparison,
  which this experiment does not attempt. TROPOMI's %-Harmattan, by
  contrast, stays in a much narrower 88–99% band across all 16 regions
  (its daily full-swath coverage samples every region far more evenly
  across the year than OCO-2/3's narrow repeating tracks), so the TROPOMI
  regional result is comparatively less exposed to this particular
  confound — though its very high, roughly uniform Harmattan share means
  the TROPOMI comparison mostly describes the Harmattan-season spatial
  pattern, not an all-season one.
- **Statistical significance ≠ large effect here.** ε² of 0.03–0.09 means
  region explains roughly 3–9% of the rank-variance in concentration;
  most of the spread is within-region, not between-region. Treat the
  Kruskal-Wallis/post-hoc results as "regional differences are real,
  detectable, and reproducible," not as "region is the dominant driver of
  concentration."
- **GOSAT/GOSAT-2 regional descriptives should not be used for anything
  beyond noting where soundings happened to fall.** With most represented
  regions at n<20 and several at n=1, the mean for e.g. GOSAT-2 CO2 in Bono
  (n=1, 415.10 ppm) is a single measurement, not an estimate of a regional
  distribution.
- **Post-hoc method note.** Mann-Whitney U with Benjamini-Hochberg FDR
  correction was used instead of Dunn's test (this project has no
  dependency that provides Dunn's test, and adding one for a single test
  did not seem justified) — conceptually the same goal (pairwise
  comparisons controlled for multiple testing after an omnibus test flags
  a difference), but not numerically identical to Dunn's test's shared-rank
  approach. If this analysis needs to match a specific published method
  exactly, this substitution should be revisited.
- **Region assignment used exact point geometry only.** No buffer was
  applied at region boundaries (unlike `clip_to_ghana`'s optional
  `buffer_deg`), so a sounding whose reported center sits fractionally
  inside one region but whose footprint actually straddles the boundary
  with a neighbor is assigned entirely to the first region. Given every
  sounding matched exactly one region cleanly with no ties, this is not
  currently producing visible ambiguity, but it means regional means near
  a border carry some unquantified footprint-mismatch error, consistent
  with the coastline/border caveat already noted for the national boundary
  in Experiment 1.

---

## Experiment 4: Correcting Pseudoreplication — Aggregated Test + Mixed-Effects Model

**Date:** 2026-09-23
**Code:** [`scripts/experiment4_mixed_effects.py`](scripts/experiment4_mixed_effects.py)

### Method

Experiment 3's Kruskal-Wallis test treated every individual sounding as an
independent sample. It isn't: thousands of soundings from the same
overpass/day/region share retrieval-day calibration, meteorology, and
strong spatial autocorrelation in the atmospheric signal itself. The real
number of independent observations is much closer to "how many
overpass-days sampled that region" than "how many pixels those overpasses
produced" — treating pixel count as n is what drove Experiment 3's H
statistic to the tens of thousands and every p-value to ≈0. This
experiment replaces that test with two fixes, run in parallel, for the
three well-powered product-gas combinations (TROPOMI CH4, OCO-2 CO2,
OCO-3 CO2 — GOSAT/GOSAT-2 are already too sparse at the regional level per
Experiment 3, and aggregating shrinks the usable data further, so they are
not attempted here):

1. **Aggregate to region×month×year cells** (mean `value` per cell) and
   re-run Kruskal-Wallis + Levene's test across the 16 regions on these
   cell means instead of raw soundings. Cells built from fewer than 5
   soundings are dropped before testing (a mean of 1–4 noisy retrievals
   isn't a reliable cell summary). This shrinks n from raw pixel count to
   cell count — TROPOMI goes from 863,385 to 990 usable cells, OCO-2 from
   26,278 to 258, OCO-3 from 18,557 to 158 — which is a legitimate,
   conservative fix: much closer to the true number of independent
   observations, at the cost of discarding within-cell information.

2. **Fit a linear mixed-effects model** on the same cells:

   ```
   value ~ Region + Season + (1|Year) + (1|Month)
   ```

   Region and Season as fixed effects (what we want to interpret); Year
   and Month as **crossed** random intercepts, absorbing year-to-year and
   month-to-month variation not attributable to Region or Season. Fit with
   `statsmodels.MixedLM`, whose primary `groups` argument only supports one
   random-effects grouping natively — crossed random effects need the
   `vc_formula` variance-components mechanism with `groups` collapsed to a
   dummy constant (statsmodels' documented pattern for crossed effects; no
   R/`lme4` dependency was added). Variance components and fixed-effect
   coefficients are reported from a REML fit (correct for variance
   estimation); significance of the Region and Season fixed effects is
   assessed via likelihood-ratio tests between **ML** (not REML) fits with
   and without each term, since REML likelihoods aren't comparable across
   differing fixed-effects specifications. Note that `Season` is a
   deterministic function of `Month` (Harmattan = Nov–Mar) — this is by
   design, not double-counting: the model attributes the coarse two-season
   pattern to the `Season` fixed effect and any residual month-to-month
   wiggle within a season to the `Month` random effect.

New dependency: `statsmodels` (added to `requirements.txt`), for the same
reason `scipy` was added in Experiment 3 — no equivalent existed already.

### Results

| Product-gas | Cells (n≥5 soundings) | Re-run K-W H | Re-run K-W p | Re-run ε² | Levene's p | LRT Region p (df=15) | LRT Season p (df=1) | Converged |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| TROPOMI CH4 | 990 | 35.98 | **0.0018** | 0.0215 | 0.85 | **1.1×10⁻¹¹** | **0.013** | Yes |
| OCO-2 CO2 | 258 | 6.87 | 0.94 | −0.03 | 0.70 | 0.14 | 0.070 | Yes |
| OCO-3 CO2 | 158 | 13.37 | 0.42 | 0.003 | 0.65 | 0.81 | 0.046 | Yes |

Compare to Experiment 3's raw-sounding results (H in the thousands to
tens of thousands, p≈0 for all three, 79–114/120 post-hoc pairs
"significant"): **the picture changes substantially once pseudoreplication
is corrected.**

- **TROPOMI CH4 retains a real, but far more modest and specific, regional
  signal.** The re-run Kruskal-Wallis is still significant (p=0.0018) and
  the mixed model's Region term is strongly significant (LRT p=1.1×10⁻¹¹).
  But in the REML fixed-effect table, only **3 of 15 region contrasts vs.
  the reference region (Ahafo)** are individually significant at p<0.05:
  Greater Accra (+10.1 ppb, p=1.9×10⁻⁶), Western (+6.1 ppb, p=0.0085), and
  Central (+6.0 ppb, p=0.0050) — all southern/coastal regions reading
  higher than the reference. The other 12 regions are statistically
  indistinguishable from Ahafo once year/month random effects and season
  are accounted for. **Levene's test on the aggregated cells is no longer
  significant (p=0.85)** — Experiment 3's "dispersion differs by region"
  finding does not survive the fix at all.
- **OCO-2 and OCO-3's regional CO2 "differences" from Experiment 3 do not
  survive the fix.** Both the re-run Kruskal-Wallis (p=0.94 and p=0.42)
  and the mixed model's Region LRT (p=0.14 and p=0.81) are non-significant.
  Given Experiment 3 already flagged that these two products' regional
  season-mix varies enormously (OCO-2: 21–100% Harmattan share by region;
  OCO-3: 3.6–98%), the most likely explanation is that Experiment 3's
  "significant" OCO-2/OCO-3 regional results were an artifact of
  pseudoreplication compounded by that seasonal-sampling imbalance, not a
  real regional CO2 signal — exactly the outcome that caveat warned was
  possible.
- **Season is a consistent, modest effect for CH4; borderline for CO2.**
  Wet-season CH4 is 13.6 ppb lower than Harmattan, controlling for region
  and year/month random effects (p=0.0068). OCO-3 shows a smaller,
  borderline-significant wet-season CO2 decrease (−2.64 ppm, p=0.032);
  OCO-2's is similar in direction but not significant (−2.18 ppm,
  p=0.062). This is consistent with — but does not on its own distinguish
  between — a real atmospheric seasonal cycle and a residual
  retrieval/sampling bias by season that the region/year/month terms don't
  fully absorb.
- **Year, not residual noise, dominates TROPOMI's unexplained variance.**
  REML variance components: Year=610, Month=72, Residual=108 (all in ppb²).
  Year-to-year variation is more than 5× the within-cell residual variance
  — most of what looks like "noise" at the cell level is actually which
  year is being looked at (consistent with CH4's known rising global
  baseline and interannual variability, e.g. wetland-emission-driven
  anomalies), not unexplained scatter. OCO-2/OCO-3 show the same pattern
  at smaller absolute scale (Year variance roughly 10× Month variance,
  both well above residual).
- All three models **converged without warnings**.

### Figure

![Figure 5: Mixed-model region effects by GADM level-1 region](figures/fig5_regional_variation_aggregated.png)

#### Figure 5: Mixed-Model Region Effects by GADM Level-1 Region

Forest plot of each region's REML fixed effect, expressed as a **deviation
from the unweighted mean of all 16 regions**, with season held at its
average. Error bars are 95% Wald confidence intervals from the fixed-effect
covariance matrix. This removes the dependence on the alphabetical
reference region (Ahafo) used in the coefficient table above.
- **Layout.** Rows run north to south by region centroid and are grouped
  into Experiment 6's North / Middle / South zones. One panel per product,
  with the LRT p-values for Region and Season in each panel header and the
  number of region-month-year cells in the right-hand column.
- **Colour.** Regions whose CI excludes 0 are filled in the sensor colour,
  **but only in panels where the overall Region LRT is significant**
  (TROPOMI only). This avoids over-reading unadjusted single-region CIs.
  Uncoloured regions are grey and hollow.
- **Clipped intervals.** CIs of regions with only 1–2 cells run off the
  axis and are marked with arrows.

Saved as PNG (300 dpi) and SVG in `figures/` (restyled 2026-10-20 to the
CLAUDE.md guidelines). The cell-level data behind the earlier box-plot
version of this figure are unchanged.

**What the deviation view adds (2026-09-25):**
- **TROPOMI.** Relative to the national mean rather than Ahafo, the
  southern/coastal excess is Greater Accra +8.2 ppb [5.6, 10.9], Western
  +4.2 [1.0, 7.3] and Central +4.2 [1.4, 6.9]. Four regions sit
  significantly *below* the mean: Eastern −4.3, Bono −3.6, Upper West −3.5
  and Savannah −3.1 ppb. So the TROPOMI region effect is a coastal high
  against a mixed interior, not just three high regions against a uniform
  background.
- **OCO-2.** Two regions' unadjusted CIs just exclude 0: Upper West −0.49
  and Greater Accra +0.51 ppm. Since the overall Region LRT is
  non-significant (p = 0.14) and these are 2 of 16 unadjusted intervals,
  they are not treated as findings.

### Notes / Caveats

- **This is a fix for pseudoreplication, not a complete resolution of
  every Experiment 3 caveat.** The season-sampling imbalance by region
  (still present in the aggregated cells — aggregation doesn't rebalance
  *which* seasons were sampled, only how many independent observations
  represent each) means the TROPOMI region effect and the CO2 season
  effects should still be read with that confound in mind. A fully
  deconfounded analysis would need to weight or stratify by season
  explicitly rather than relying on the mixed model's fixed effect to
  absorb it — the current model assumes the Region and Season effects are
  additive and separable, which is a simplification.
- **Crossed random effects via `statsmodels` are a less mature code path
  than the equivalent in R's `lme4`.** All three fits converged cleanly
  here with no warnings, which is reassuring, but this was verified by
  inspection each time (see the script's convergence check), not assumed.
  If this analysis is extended (e.g. adding a Region×Season interaction,
  or a third crossed random effect), convergence should be re-verified
  rather than assumed to keep working.
- **Region's reference level is "Ahafo" by alphabetical default** (patsy's
  default for `C(region)`), chosen automatically, not for any substantive
  reason. All region coefficients are contrasts against Ahafo specifically
  — a different reference region would change which contrasts are shown
  but not the overall LRT result for whether Region matters.
- **n≥5-per-cell is a threshold choice, not a validated cutoff.** It
  removes the noisiest cells cheaply but is somewhat arbitrary; the
  results were not tested for sensitivity to this threshold (e.g. n≥10).
- **Mean, not median, was used for cell aggregation**, matching the linear
  mixed model's Gaussian-residual assumption; this is a different choice
  than would suit a rank-based approach and means outlier-sensitive cells
  (small n, one extreme retrieval) pull their cell mean more than a median
  would. The n≥5 filter and per-product low outlier rate limit but don't
  eliminate this.

---

## Experiment 5: Cloud Cover and Wind as Drivers of QC Retention and Retrieved Values

**Date:** 2026-09-24
**Code:** [`scripts/experiment5_weather_drivers.py`](scripts/experiment5_weather_drivers.py)
**Inputs:** ERA5 monthly means reduced to regions by [`scripts/process_era5.py`](scripts/process_era5.py)
(`data/processed/covariates/era5_monthly_ghana.parquet`)

### Method

Experiment 2 showed retention is lower in the wet season, and Experiment 4
found a wet-season shift in values, but "season" bundles cloud together with
dust, smoke, humidity, sun angle and transport. This experiment replaces
Season with measured ERA5 total cloud cover (`tcc`) and 10 m wind (the
monthly resultant wind speed) and asks, per product, how each relates to
(A) QC retention and (B) the retrieved value.

- **Unit:** region×year×month cells (as in Experiment 4). Retention uses
  cells with ≥10 retrieved soundings; values use cells with ≥5 QC-passed
  soundings. Standard errors are cluster-robust by **year-month** (68–92
  clusters), since all regions in a month share overpasses and synoptic
  weather.
- **Seasonal vs anomaly split (within-between decomposition).** Each weather
  variable is split into `_clim` (that region's 2019–2026 mean for that
  calendar month) and `_anom` (this month's departure from it). Both enter
  one model with region and year fixed effects:
  - (A) binomial GLM on pass counts: `logit(p) ~ tcc_clim + tcc_anom + ws_clim + ws_anom + C(region) + C(year)`
  - (B) OLS on cell means: same right-hand side
  The **anomaly** term asks "in the same region and calendar month, does a
  cloudier/windier-than-usual month differ?" — much less exposed to other
  things that ride the seasonal cycle. The **seasonal** term carries the
  whole annual cycle and everything correlated with it.
- Units: odds ratios / value changes per **+10 percentage points** of cloud
  and per **+1 m/s** of wind. Cloud and wind are moderately correlated
  seasonally (r=0.44) but not as anomalies (r=0.01). Typical anomaly SDs
  are 6.4 pp cloud and 0.27 m/s wind, so the per-unit wind effects are
  ~4× larger than a typical anomaly.
- GOSAT-2 (699 soundings) is fitted per sounding with weather terms only,
  clustered by overpass day. GOSAT (100% pass, 2–4 wet-season soundings)
  has no retention signal to model.

### Results

**(A) QC retention — odds ratio per +10 pp cloud / +1 m/s wind (95% CI)**

| Product | Cells | Cloud, seasonal | Cloud, anomaly | Wind, seasonal | Wind, anomaly | Model retention at 30% → 80% cloud |
|---|---:|---|---|---|---|---|
| TROPOMI CH4 | 1,401 | **0.55** [0.51, 0.60] | **0.72** [0.63, 0.83] | 0.90 [0.77, 1.05] | 0.93 [0.78, 1.12] | 63.5% → 9.0% |
| OCO-2 CO2 | 625 | **0.78** [0.65, 0.94] | **0.59** [0.39, 0.88] | 0.89 [0.56, 1.40] | 0.78 [0.34, 1.81] | 16.1% → 5.8% |
| OCO-3 CO2 | 363 | **0.79** [0.66, 0.93] | 1.09 [0.75, 1.57] | 0.92 [0.53, 1.60] | 0.60 [0.22, 1.61] | 26.2% → 10.8% |
| GOSAT-2 (CO2=CH4 flag) | 699 soundings | **0.83** [0.73, 0.95] | 0.87 [0.63, 1.21] | 0.91 [0.65, 1.28] | 1.14 [0.67, 1.93] | — |

- **Cloud cover lowers retention for every product.** TROPOMI is by far the
  most cloud-sensitive (each +10 pp of cloud roughly halves the odds of
  passing QC), then OCO-2/OCO-3, then GOSAT-2.
- **For TROPOMI and OCO-2 the cloud effect holds within the season as
  well**: a cloudier-than-usual month in the same region and calendar month
  loses more soundings. That is direct evidence the seasonal retention
  pattern of Experiment 2 is at least partly caused by cloud itself, not
  just correlated with it. For OCO-3 and GOSAT-2 only the seasonal term is
  significant; the anomaly CIs are wide and can't separate cloud from other
  seasonal factors.
- **Wind has no detectable effect on retention for any product.**

**(B) Retrieved values — change per +10 pp cloud / +1 m/s wind (95% CI)**

| Product | Cells | R² | Cloud, seasonal | Cloud, anomaly | Wind, seasonal | Wind, anomaly |
|---|---:|---:|---|---|---|---|
| TROPOMI CH4 (ppb) | 983 | 0.82 | **−1.65** [−2.65, −0.66] | −1.84 [−4.36, 0.67] | **−9.72** [−12.70, −6.74] | **−4.58** [−7.44, −1.73] |
| OCO-2 CO2 (ppm) | 258 | 0.92 | **−0.81** [−1.06, −0.56] | −0.09 [−0.56, 0.38] | **+0.99** [0.37, 1.61] | +0.13 [−0.41, 0.67] |
| OCO-3 CO2 (ppm) | 158 | 0.91 | **−1.00** [−1.27, −0.74] | +0.26 [−0.25, 0.77] | **+1.07** [0.30, 1.84] | −0.20 [−1.04, 0.64] |

- **TROPOMI XCH4 is lower in windier months, including windier-than-usual
  ones** (−4.6 ppb per +1 m/s anomaly, p=0.002). This is the only weather
  anomaly effect on values that is significant for any product. It's
  consistent with stronger winds ventilating/diluting near-surface CH4
  and/or bringing in cleaner Atlantic monsoon air. This analysis can't
  separate those two explanations.
- **No evidence that cloud contaminates the values that pass QC.** For all
  three products the cloud-anomaly effect on values is non-significant.
  TROPOMI's CI (−4.4 to +0.7 ppb per 10 pp) still allows a modest low bias.
- **CO2's seasonal cloud/wind terms describe the annual cycle, not a weather
  mechanism.** CO2 is ~0.8–1.0 ppm lower per +10 pp of seasonal cloud (wet
  season) for both OCO instruments, but neither anomaly term is anywhere near
  significant. That fits a real seasonal CO2 cycle (growing-season uptake,
  dry-season burning — see Experiment 6C) more than a cloud artifact. The
  opposite-signed seasonal wind term shouldn't be read on its own: seasonal
  cloud and wind are correlated and jointly trace the monsoon cycle.
- The high R² comes mostly from the year fixed effects (the CO2/CH4 growth
  trend), not from weather.

### Figures

![Figure 6: QC retention vs cloud cover by product](figures/fig6_retention_vs_cloud.png)

#### Figure 6: QC Retention vs. Cloud Cover by Product
Region×month cells (marker size ∝ retrieved soundings) with the model's
retention curve as seasonal cloud varies, averaged over regions and years.
GOSAT-2 is shown as sextile bins of its 699 soundings.

![Figure 7: Cloud and wind effects](figures/fig7_weather_effects.png)

#### Figure 7: Cloud and Wind Effects on QC Retention and Retrieved Concentrations
(a) Retention odds ratios for all four products (log scale). (b–d) Value
effects in native units. Seasonal vs anomaly terms are shown for cloud and
wind; 95% CIs are cluster-robust by year-month.

### Notes / Caveats

- **ERA5 is a monthly regional mean; soundings are instantaneous.** A
  month's mean cloud fraction says nothing about cloud at the overpass
  moment, so these effects are attenuated relative to the true pixel-scale
  cloud effect. Sounding-level cloud flags or hourly ERA5 at overpass time
  would give sharper estimates.
- **The wind variable is the monthly resultant vector speed**, which
  understates mean wind speed when direction varies (see `process_era5.py`).
  Adding ERA5 `10m_wind_speed` would test ventilation directly.
- **Aerosol isn't included.** Harmattan dust and dry-season smoke are
  plausible QC drivers that correlate with low cloud; Experiment 6 finds
  indirect evidence they matter in the south.
- Like Experiment 4, retention is measured only among soundings that
  reached the L2 files, so it's a lower bound on true cloud losses.

---

## Experiment 6: Zonal (South / Middle / North) Analysis and MODIS

**Date:** 2026-09-24
**Code:** [`scripts/experiment6_zonal_modis.py`](scripts/experiment6_zonal_modis.py)
**Inputs:** MOD13A2 v061 reduced by [`scripts/process_modis_ndvi.py`](scripts/process_modis_ndvi.py)
(`data/processed/covariates/ndvi_monthly_ghana.parquet`), plus Experiment 5's inputs

### Method

Regions are grouped into three climate/vegetation belts. Soundings, ERA5
(area-weighted) and MODIS (pixel-weighted) are aggregated to zone×year×month
cells.

| Zone | Regions | Character |
|---|---|---|
| South | Western, Western North, Central, Greater Accra, Eastern, Volta, Ashanti, Ahafo | Forest + coastal savanna, two rainy seasons |
| Middle | Bono, Bono East, Oti | Forest–savanna transition |
| North | Northern, Savannah, North East, Upper East, Upper West | Savanna, one rainy season, strongest Harmattan |

- **6A:** Experiment 5's retention model with zone-specific cloud slopes
  (`C(zone) * (tcc_clim + tcc_anom)`), plus a Wald test that the slope is
  equal across zones. **MODIS clear-sky share** (share of pixels with
  reliability 0/1 per 16-day composite) is fitted the same way as a fourth
  "product".
- **6B:** MODIS vs weather: (i) MODIS's *good-quality* share (reliability 0)
  in Harmattan vs wet season, as an aerosol/haze indicator; (ii) the lag
  between the cloud and NDVI seasonal cycles, and an anomaly regression
  `ndvi_anom ~ tcc_anom + tcc_anom(previous month) + ws_anom` (Newey-West
  SEs, 3 lags).
- **6C:** `value ~ ndvi_clim + ndvi_anom + C(year)` per product per zone,
  per +0.1 NDVI.

### Results

**6A. Usable-data share vs cloud — odds ratio per +10 pp cloud (95% CI)**

| Product | Term | South | Middle | North | Equal slopes? |
|---|---|---|---|---|---|
| TROPOMI | seasonal | 0.43 [0.37, 0.50] | 0.55 [0.49, 0.62] | 0.57 [0.53, 0.62] | differ, p=3×10⁻⁵ |
| TROPOMI | anomaly | 0.77 [0.61, 0.98] | 0.76 [0.65, 0.90] | 0.72 [0.62, 0.83] | same, p=0.70 |
| OCO-2 | seasonal | 1.12 [0.85, 1.48] | 0.71 [0.50, 1.02] | 0.77 [0.61, 0.98] | differ, p=0.0009 |
| OCO-2 | anomaly | 0.77 [0.42, 1.42] | 0.64 [0.40, 1.02] | 0.51 [0.31, 0.83] | same, p=0.44 |
| OCO-3 | seasonal | 1.16 [0.83, 1.60] | 1.16 [0.80, 1.68] | 0.71 [0.57, 0.88] | differ, p=0.035 |
| OCO-3 | anomaly | 1.70 [0.74, 3.90] | 2.13 [0.79, 5.69] | 0.92 [0.55, 1.55] | same, p=0.37 |
| MODIS clear-sky | seasonal | 0.43 [0.37, 0.50] | 0.32 [0.25, 0.41] | 0.22 [0.15, 0.30] | differ, p=2×10⁻⁵ |
| MODIS clear-sky | anomaly | 0.74 [0.55, 1.00] | 0.57 [0.43, 0.76] | 0.47 [0.33, 0.66] | differ, p=0.022 |

Model usable share at 30% → 80% seasonal cloud: TROPOMI 75%→4% (S),
63%→8% (M), 70%→13% (N); MODIS clear-sky ~100%→40–45% in all zones.

- **The direct cloud effect (anomaly term) is the same in all three zones
  for every GHG product** (equal-slope p=0.37–0.70). A cloudier-than-usual
  month costs roughly the same share of soundings wherever it happens.
- **What differs by zone is the seasonal pattern, and the south is the odd
  one out.** In the north, retention for all three GHG products falls
  steadily as the season gets cloudier. In the south, OCO-2 and OCO-3
  retention does **not** improve in the less cloudy Harmattan months (seasonal
  OR ≥1), and even TROPOMI's southern Harmattan retention peaks at only
  ~50%, vs ~76% in the north (Figure 9). Something other than cloud is
  limiting southern dry-season retrievals.
- **MODIS shows the same cloud relationship.** Its clear-sky share falls
  steeply with cloud in every zone, including in cloudier-than-usual months,
  so an independent optical sensor confirms the cloud mechanism. But
  16-day compositing buys a lot: MODIS still has 40–45% usable coverage at
  80% cloud, where TROPOMI has 4–13% and OCO-2/3 under 10%.

**6B. MODIS vs weather**

| Zone | MODIS good-quality share, Harmattan vs wet | Clear-sky share, Harmattan vs wet | NDVI lag behind cloud (seasonal) | NDVI per +10 pp cloud anomaly, same / previous month |
|---|---|---|---|---|
| South | **0.33 vs 0.31** | 0.85 vs 0.46 | ~1 month (r=0.85) | +0.012 (p=0.018) / +0.014 (p=0.003) |
| Middle | 0.61 vs 0.44 | 0.95 vs 0.58 | ~1 month (r=0.97) | +0.005 (p=0.22) / +0.015 (p=2×10⁻⁶) |
| North | 0.82 vs 0.59 | 1.00 vs 0.73 | ~1 month (r=0.92) | 0.000 (p=0.99) / +0.007 (p=0.017) |

- **Southern Harmattan skies are cloud-free but not clean.** MODIS's
  good-quality share in the south is as low in the Harmattan (0.33) as in
  the wet season (0.31), even though clear-sky share almost doubles. In the
  north, good quality rises strongly in the Harmattan. The low southern
  dry-season quality is most consistent with aerosol (Harmattan dust
  arriving at the coast plus dry-season biomass-burning smoke), which would
  also explain the southern OCO-2/3 and TROPOMI pattern in 6A. MODIS VI
  quality bits flag aerosol load, so this can be confirmed directly by
  decoding the `VI Quality` layer (not done here).
- **NDVI follows cloud (as a rain proxy) by about one month in every zone.**
  Seasonal correlations peak at a 1-month lag (r=0.85–0.97). A
  cloudier-than-usual month is followed by a greener-than-usual next month
  in all three zones, strongest in the middle belt. Wind anomalies have no
  significant effect on NDVI.

**6C. Retrieved values vs NDVI — change per +0.1 NDVI (95% CI)**

| Product | Zone | n | Seasonal | Anomaly |
|---|---|---:|---|---|
| TROPOMI CH4 (ppb) | South | 84 | **−7.1** [−10.6, −3.6] | −8.2 [−22.2, 5.8] |
| | Middle | 77 | **−3.6** [−6.7, −0.4] | +1.5 [−15.6, 18.5] |
| | North | 85 | −1.1 [−2.9, 0.6] | −2.4 [−14.7, 9.9] |
| OCO-2 CO2 (ppm) | South | 45 | **−1.6** [−2.1, −1.1] | **−3.0** [−4.8, −1.2] |
| | Middle | 32 | **−1.2** [−1.6, −0.7] | −2.1 [−4.7, 0.5] |
| | North | 48 | **−1.4** [−1.6, −1.1] | +1.3 [−1.9, 4.4] |
| OCO-3 CO2 (ppm) | South | 23 | **−2.3** [−3.6, −1.0] | −3.9 [−10.2, 2.5] |
| | Middle | 20 | **−1.5** [−2.3, −0.7] | −2.0 [−6.8, 2.8] |
| | North | 35 | **−1.5** [−1.8, −1.1] | −0.7 [−3.2, 1.7] |

- **CO2 is lower in the green season in every zone, from both OCO
  instruments independently** (−1.2 to −2.3 ppm per +0.1 NDVI). In the
  south, OCO-2 also shows it for anomalies: a greener-than-usual month has
  lower CO2 (−3.0 ppm per +0.1 NDVI, p=0.001). That is the pattern
  expected from vegetation uptake (and from less dry-season burning when
  vegetation is green), and it's the most direct evidence in this archive of
  a biospheric signal in the satellite CO2.
- **TROPOMI CH4 is lower in the green season in the south and middle belt
  but not the north**, and no zone shows an anomaly effect. That is the
  opposite of what a wetland/vegetation CH4 source would produce. It fits
  the Experiment 5 wind result (monsoon inflow of cleaner Atlantic air in the
  green season) and dry-season burning better. It is not evidence of a
  vegetation source.

### Figures

![Figure 8: Usable-data share vs cloud by zone](figures/fig8_zonal_availability_vs_cloud.png)

#### Figure 8: Usable-Data Share vs. Cloud Cover by Zone
Model curves (seasonal cloud varied over each zone's observed range) for
TROPOMI, OCO-2 and OCO-3 QC retention and MODIS clear-sky share; faint
markers are zone×month cells. Products are separated by colour, line style
and marker.

![Figure 9: Seasonal cycles by zone](figures/fig9_zonal_seasonal_cycles.png)

#### Figure 9: Seasonal Cycles by Zone
Monthly climatology per zone, one quantity per row: ERA5 cloud cover;
MODIS NDVI; usable-data share (TROPOMI QC retention vs MODIS clear-sky
share); MODIS good-quality share; and TROPOMI XCH4 minus that zone's
same-year mean (labels give the number of zone-months behind each bar).
Shaded = Harmattan (Nov–Mar). Quantities are split into rows so no panel
needs more than the two validated series colours.

**Colour note (2026-09-24):** all sensor figures (1, 2, per-product
coverage, 6–9) now use a palette validated colourblind-safe across all
sensor pairs (dataviz `validate_palette.js --pairs all`: CVD ΔE 8.0,
normal-vision ΔE 16.3). The previous palette put TROPOMI green and OCO-3
crimson at ΔE 5.0 for deuteranopes. New colours: TROPOMI `#388A12`,
OCO-2 `#1268CE`, OCO-3 `#D5595F`, GOSAT `#884A07`, GOSAT-2 `#A681CB`,
MODIS `#AE9B1F` (below 3:1 contrast, so it is always shown with a legend
entry or direct label and its own marker).

### Notes / Caveats

- **Many tests.** 6A–6C report ~60 coefficients. The conclusions above rest
  on patterns that repeat across products or zones, or have very small
  p-values. Isolated p≈0.02–0.05 results (e.g. the MODIS anomaly-slope
  difference) should be treated as suggestive.
- **Seasonal NDVI coefficients are the annual cycle.** `ndvi_clim` moves in
  lockstep with cloud, wind and burning, so the 6C seasonal terms show
  CO2/CH4 are low when vegetation is green. They don't show that vegetation
  causes it. Only the anomaly terms get closer to that, and only OCO-2 South
  is significant.
- **Wet-season value cells are thin**, especially in the south and middle
  belt (e.g. 1–2 zone-months behind the August TROPOMI bars in Figure 9),
  because retention collapses exactly when NDVI peaks.
- **Zone boundaries follow admin regions, not ecological zones.** Ashanti
  and Ahafo are in the south, and parts of Bono are forest.
- **The aerosol explanation for the southern Harmattan is an inference**
  from MODIS pixel reliability plus the retention pattern. It hasn't been
  tested against an aerosol product (e.g. MODIS/VIIRS AOD or the MOD13 VI
  Quality aerosol bits).

---

## Experiment 7: Persistent CH4 Hotspots from TROPOMI Oversampling

**Date:** 2026-09-24 (run); written up 2026-09-25
**Code:** [`scripts/experiment7_ch4_hotspots.py`](scripts/experiment7_ch4_hotspots.py) (7A),
[`scripts/experiment7b_ch4_plume_screening.py`](scripts/experiment7b_ch4_plume_screening.py) (7B),
[`scripts/experiment7c_ch4_wind_test.py`](scripts/experiment7c_ch4_wind_test.py) (7C)
**Inputs:** per-orbit TROPOMI scenes from [`scripts/extract_tropomi_scenes.py`](scripts/extract_tropomi_scenes.py)
(`data/processed/tropomi_scenes/`, 3,490 files), MODIS MOD13A2 for the water mask

> **Status.** Only **7A** has been run. 7B (single-image plume screening,
> IME/CSF, per-scene detection limits) and 7C (wind-rotated
> downwind-vs-upwind test) both need hourly ERA5 winds at overpass time.
> `data/era5/hourly/` so far holds only `sl_2019`, `sl_2020`, `pl_2019` and
> `pl_2021`, so neither has produced output. The 7A clusters below are
> therefore **candidates, not confirmed sources**: 7C is the test designed
> to tell emissions from surface artefacts.

### Method (7A)

TROPOMI's single-overpass detection limit (~5 t/h at best; Jacob et al.,
2016; Schuit et al., 2023) is far above the largest known Ghanaian point
sources. The Kpone and Kumasi dumpsites were not detected even by GHGSat
(~0.1–0.2 t/h limit; CATF, 2024). Sources that small can only appear as a
*persistent* enhancement after averaging many overpasses, so 7A looks for
multi-year persistent local excess rather than single plumes.

1. **Scenes.** One scene per orbit, with one processing stream per orbit
   and `qa_value > 0.5`. Scenes with fewer than 200 valid pixels are
   dropped. This leaves **1,174 scenes and 2.91 M pixels**.
2. **Local enhancement.** Within each scene, pixels are binned to 0.25°.
   The background is the median of the surrounding 5×5 bins (~140 km),
   requiring at least 8 valid bins. ΔXCH4 = XCH4 − background. This
   removes the seasonal cycle, the latitude gradient and day-to-day
   offsets, and keeps structure below ~100 km. The same anomaly is computed
   for SWIR surface albedo (ΔALB), SWIR aerosol optical thickness (ΔAOT)
   and surface altitude (ΔALT).
3. **Artefact correction.** ΔXCH4 is regressed on ΔALB + ΔAOT + ΔALT across
   all pixels. Schuit et al. (2023) identify albedo and aerosol structure as
   the main causes of false plumes. The corrected enhancement ΔXCH4c
   subtracts the fitted artefact part and is carried alongside the raw
   enhancement.
4. **Oversampling.** Each pixel's value is spread onto every 0.02° grid
   cell whose centre lies inside the pixel's footprint quadrilateral. Each
   scene contributes one mean per cell, so **overpasses, not pixels, are
   the unit of replication**. This avoids the pseudoreplication of
   Experiment 3.
5. **Significance.** For each cell: the mean over scenes, a one-sample t
   test against 0, and Benjamini-Hochberg FDR across all cells inside
   Ghana. A **hotspot** is a connected cluster (8-neighbour) of at least 25
   cells (~1.5 TROPOMI pixels) where each cell has q < 0.01, mean ΔXCH4c
   ≥ 5 ppb and at least 30 scenes.
6. **Artefact flags per cluster.** Three checks are evaluated independently
   for every cluster, and the flag column lists all that are true:
   - "near water": more than 50% of cells are within 0.1° of water (MODIS
     dry-season median NDVI < 0, which covers Lake Volta and the sea).
   - "albedo contrast": |mean ΔALB| > 0.01.
   - "aerosol contrast": |mean ΔAOT| > 0.01.

   An earlier version stopped at the first true check (water, then albedo,
   then aerosol), so no cluster could carry an aerosol flag; that is fixed.

   Nearest-place labels come from a hand-made list of approximate
   locations and are for orientation only, not attribution.

### Results (7A)

**Sampling is very uneven, and thinnest where the hotspots are.** Inside
Ghana the median is 150 scenes per 0.02° cell (5th–95th percentile: 18–391).
It falls from a median of 330 north of 8°N to 117 at 6.5–8°N and only 41
south of 6.5°N (Figure 10d), which mirrors the cloud-driven retention loss
of Experiments 5–6. Because of that retention pattern, the all-scene map
(10a) and the Harmattan-only map (10b) are nearly identical: 7A is
effectively a dry-season map.

**The artefact regression explains a modest share of the local structure.**
The regression has R² = 0.16 (pixel-level SD falls from 12.7 to 11.6 ppb).
Aerosol contrast is the dominant term: ΔXCH4 correlates with ΔAOT at
r = −0.40 and with ΔALB at r = +0.15. At the cell level, correction reduces
the spatial SD of mean enhancement from 4.5 to 3.7 ppb.

**Significance alone is not evidence of a source.** 13,262 of 49,111 cells
inside Ghana have q < 0.01. Only 1,333 of those are ≥ +5 ppb, while
**3,285 are ≤ −5 ppb**. Persistent structure of both signs is widespread.
The strongest negative feature traces the shore of Lake Volta (Figure 10a),
which is a surface-type effect, not a methane sink. With hundreds of
overpasses per cell, a small but fixed retrieval bias becomes highly
"significant". The 5 ppb, cluster-size and artefact-flag criteria are what
separate candidates from noise, not the p-value.

**12 clusters meet the hotspot criteria, and every one carries at least one
artefact flag.** All three checks were applied to every cluster; the Flags
column lists each one that is true. Only cluster 5 (Kumasi) passes the
aerosol check.

| # | Lat, Lon | Area (km²) | Mean ΔXCH4c (ppb) | Peak | Raw ΔXCH4 | Median scenes | Near-water share | Mean ΔALB | Mean ΔAOT | Nearest listed place (km) | Flags |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|---|
| 1 | 5.80, 0.40 | 319 | 9.99 | 18.0 | 11.94 | 44 | 0.63 | +0.026 | −0.003 | Kpone landfill (41) | near water; albedo |
| 2 | 6.70, −0.19 | 328 | 8.78 | 15.8 | 8.88 | 66 | 1.00 | −0.004 | −0.001 | Kpong irrigation (71) | near water |
| 3 | 6.74, 0.04 | 225 | 8.62 | 12.7 | 11.13 | 77 | 1.00 | +0.016 | −0.007 | Ho (50) | near water; albedo |
| 4 | 7.37, 0.33 | 122 | 7.75 | 9.2 | 8.71 | 91 | 1.00 | +0.005 | −0.003 | Ho (87) | near water |
| 5 | 6.68, −1.64 | 563 | 7.45 | 10.6 | 13.36 | 96 | 0.00 | +0.070 | −0.011 | **Kumasi (2.5)** | albedo; aerosol |
| 6 | 5.73, −0.40 | 368 | 7.43 | 10.9 | 8.54 | 41 | 0.00 | +0.050 | +0.004 | Accra (27) | albedo |
| 7 | 5.92, 0.16 | 201 | 7.03 | 9.9 | 8.13 | 36 | 0.00 | +0.043 | +0.003 | Kpong irrigation (24) | albedo |
| 8 | 7.99, 0.18 | 137 | 6.79 | 9.0 | 7.15 | 106 | 0.96 | +0.004 | −0.001 | Ho (158) | near water |
| 9 | 6.12, 0.52 | 127 | 6.68 | 8.9 | 6.97 | 38 | 0.00 | +0.017 | +0.002 | Kpong irrigation (47) | albedo |
| 10 | 7.44, −1.42 | 362 | 6.36 | 8.9 | 10.33 | 181 | 0.00 | +0.057 | −0.006 | Kumasi (86) | albedo |
| 11 | 6.41, −0.84 | 122 | 6.10 | 8.0 | 3.41 | 68 | 0.00 | −0.021 | +0.007 | Lake Bosumtwi (64) | albedo |
| 12 | 8.68, −0.00 | 385 | 6.03 | 7.6 | 8.07 | 230 | 0.00 | +0.024 | −0.004 | Tamale (122) | albedo |

Flag thresholds: near water > 50% of cells within 0.1° of water, albedo
|ΔALB| > 0.01, aerosol |ΔAOT| > 0.01. Five clusters (1–4, 8) are near
water; clusters 2, 4 and 8 have neither albedo nor aerosol contrast, so
water is their only flag.

Full table: `data/processed/covariates/tropomi_ch4_hotspots.csv`.

- **All 12 clusters lie in the southern and eastern half of the country
  (5.7–8.7°N).** None appear in the well-sampled north. Clusters 1–4 and 8
  sit on the Lake Volta / Volta River system, including the Akosombo–Kpong
  reach and the estuary. That is exactly where a water-edge artefact would
  appear, although reservoirs and irrigated land are also plausible real
  CH4 sources. 7A cannot distinguish the two.
- **Kumasi (cluster 5) is the only cluster that coincides with a known
  candidate source**: its centroid is 2.5 km from the city and it is the
  largest cluster (563 km²). It also has the strongest albedo contrast of
  any cluster (ΔALB +0.07), and it is the only cluster that also passes
  the aerosol check (ΔAOT −0.011). Correction removes almost half of its
  raw signal (13.4 → 7.5 ppb). Part of the Kumasi enhancement is therefore
  surface brightness, and possibly aerosol structure. Whether the remaining ~7 ppb is urban/landfill
  methane is what 7C must test.
- **Accra–Tema is not a clean detection.** The nearest clusters (6, 7 and
  1) sit 24–41 km from the listed Accra and Kpone points and have only
  36–44 overpasses each. Together with 9, they form a coastal band of
  positive enhancement visible in Figure 10a. That band follows the
  coastline and the region of lowest sampling, so a coastal
  albedo/aerosol effect cannot be excluded.
- **Cluster 11 (near Lake Bosumtwi) is the only one that grows after
  correction** (3.4 → 6.1 ppb raw → corrected). Its signal is not
  explained by albedo or aerosol, but it is also the weakest raw
  enhancement in the list.

### Figure

![Figure 10: TROPOMI XCH4 local enhancements and hotspot clusters](figures/fig10_ch4_hotspot_maps.png)

#### Figure 10: TROPOMI XCH4 Local Enhancements over Ghana, 2019–2026
Oversampled 0.02°, overpass-level statistics.
- (a) Mean artefact-corrected enhancement, all scenes.
- (b) The same, Harmattan scenes only.
- (c) t statistic, with the 12 clusters circled and numbered as in the
  table.
- (d) QA > 0.5 overpasses per cell.

The grey outline marks water (MODIS NDVI < 0).

### Notes / Caveats

- **No 7A cluster is free of an artefact flag.** The honest summary of 7A
  is "12 persistent positive anomalies, all at water edges or albedo
  boundaries, one co-located with Kumasi". It is not "12 methane sources".
- **Aerosol contrast at cluster level is small.** Only Kumasi passes
  |ΔAOT| > 0.01, although aerosol is the strongest term in the pixel-level
  regression (r = −0.40). Cluster means average out the local contrast,
  so a low cluster-mean ΔAOT does not show that aerosol is unimportant.
- **The flag thresholds are heuristic.** The water share (> 50% within
  0.1°) and |ΔALB| > 0.01 were chosen by hand and have not been tested for
  sensitivity. A flag marks a cluster as needing the wind test; it does not
  make the cluster an artefact.
- **The artefact regression is one global linear fit.** A nonlinear or
  surface-type-specific albedo effect, such as a water/land edge, would
  not be fully removed by it. This is consistent with the water-edge
  clusters surviving correction almost unchanged (e.g. cluster 2: 8.88 →
  8.78 ppb).
- **The t test treats overpasses as independent**, but fixed surface
  features recur on every overpass. For that reason the persistence of a
  signal cannot by itself separate source from artefact, so the
  significance counts overstate the evidence. The large number of
  significant *negative* cells shows this directly.
- **The dry-season weighting is inherited from retention (Experiment 2).**
  Any source that peaks in the wet season, such as rice paddies or
  wetlands, would be under-represented here.
- The 7A console summary was not saved to file. The scene/pixel counts,
  R², sampling and cell counts above were recomputed on 2026-09-25 from the
  saved outputs (`tropomi_ch4_oversampled.npz`,
  `tropomi_ch4_anomalies.parquet`). The individual regression
  coefficients could not be recovered because ΔALT is not stored, so only
  R² and correlations are reported.

---

## Experiment 8: CO2 Hotspots from OCO-2 / OCO-3

**Date:** 2026-10-21
**Code:** [`scripts/experiment8_co2_hotspots.py`](scripts/experiment8_co2_hotspots.py)
**Outputs:** `data/processed/covariates/{oco_xco2_anomaly_grid,oco3_sam_accra}.csv`, `figures/fig13_co2_hotspots.png`

Run after downloading the 52 SAM-day hourly ERA5 files
(`download_era5_hourly_winds.py --sam-only`). Two fixes were needed:
`era5_winds.py` globbed `*.nc` although the downloads are GRIB, and SAM
scenes were keyed by clock hour, which split the 2024-11-27 scene in two
(now a new scene starts after a > 2 min gap).

Design:

- **8A:** daily XCO2 anomalies relative to the same day's Ghana median
  (Hakkarainen et al., 2016, 2019). OCO-3 SAM soundings are excluded.
  Anomalies are gridded at 0.25°, with overpass days as the unit, a t test
  and BH-FDR. 8A does not depend on the hourly winds.
- **8B:** Accra–Tema OCO-3 Snapshot Area Maps (at least 50 QC-passed
  soundings). Each scene is rotated into the ERA5 wind frame, then the
  downwind-minus-upwind contrast is computed along with a cross-sectional
  flux under the three JRC winds.

### Results

- **8A:** 165 overpass days (OCO-2 98, OCO-3 77), 175 cells with ≥ 5 days;
  cell-mean anomaly SD 0.42 ppm; 2 of 175 cells pass FDR q < 0.05, neither
  at Accra–Tema.
- **8B:** 6 Accra–Tema SAM scenes have ≥ 50 QC-passed soundings. Winds were
  from 184–265° (onshore), so the downwind box lies inland of the coastal
  SAM strip and is sparsely sampled: 2 scenes have no usable contrast.
  Across the other 4, the mean downwind-minus-upwind contrast is +0.18 ppm
  (one-sided p = 0.20); no scene is significant (smallest p = 0.059).
  Cross-sectional fluxes run from −25 to +27 Mt CO2/yr (median 10.3), with
  wind-ensemble spreads up to ±19 Mt/yr and a negative value. These are
  noise, not emission estimates: no Accra–Tema enhancement is resolved.

---

## Experiment 9: Same-Gas Cross-Instrument Comparison

**Date:** 2026-09-28
**Code:** [`scripts/experiment9_cross_instrument.py`](scripts/experiment9_cross_instrument.py)
**Outputs:** `data/processed/covariates/cross_instrument_{metrics,pairs,sensitivity}.csv`

### Method

The question is which instrument is the best basis for Ghana XCO2 and which
for Ghana XCH4. Instruments are compared **within a gas only** (CO2: OCO-2,
OCO-3, GOSAT, GOSAT-2; CH4: TROPOMI, GOSAT, GOSAT-2), on QC-passed soundings.
There are four axes:

1. **Sampling.** This covers overpass days with data, median revisit gap,
   the share of months covered (Jan 2019–Jun 2026), the wet-season share of
   overpass days (Experiment 2's Apr–Oct definition; a season-neutral
   sampler would sit at 7/12 = 58%), and the number of the 16 GADM regions
   with at least 3 overpass days (Experiment 3's point-in-polygon
   assignment).
2. **Reported precision.** This is the median 1σ retrieval uncertainty
   from each product's own uncertainty field.
3. **Agreement.** Each instrument is collocated against the densest
   instrument of its gas (OCO-2 for CO2, TROPOMI for CH4), and every other
   instrument pair is collocated too, so the verdict does not hinge on one
   reference.
   - Target soundings are averaged into (day, 0.25°) units. Each unit is
     compared with the mean of all reference soundings within ±3 days /
     300 km (CO2) or the same day / 50 km (CH4).
   - Differences are then averaged to **one value per target overpass
     day**. The 95% CIs resample days (2,000 resamples), for the same
     pseudoreplication reason as Experiments 2 and 4.
   - Drift is the OLS slope of the daily difference against time.
   - A sensitivity grid of alternative windows is saved alongside.
4. **Trend.** Daily means are fitted with a linear trend plus annual and
   semi-annual harmonics. The harmonics stop the uneven dry/wet sampling mix
   from aliasing into the slope. CIs come from a day bootstrap. The fitted
   rate is compared with NOAA GML's global-mean annual increase for
   2019–2025 (`co2_gr_gl.txt` / `ch4_gr_gl.txt`, fetched 2026-09-28):
   - CO2: mean 2.57 ppm/yr, range 2.06–3.76 ppm/yr
   - CH4: mean 10.93 ppb/yr, range 5.14–17.70 ppb/yr

### Results

**Sampling and precision**

| Gas | Product | QC soundings | Overpass days | Median gap (d) | Months covered | Wet-season share of days | Regions (≥3 d) | Median 1σ |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| CO2 | OCO-2 | 26,278 | 181 | 7 | 82% | 48% | 16 | 0.60 ppm |
| CO2 | OCO-3 | 18,557 | 142 | 8 | 60% | 43% | 16 | 0.63 ppm |
| CO2 | GOSAT | 123 | 65 | 5.5 | 24% | 3% | 3 | 0.98 ppm |
| CO2 | GOSAT-2 | 282 | 133 | 6 | 53% | 26% | 10 | 0.50 ppm |
| CH4 | TROPOMI | 863,385 | 1,459 | 1 | 99% | 37% | 16 | 1.56 ppb |
| CH4 | GOSAT | 103 | 53 | 8.5 | 23% | 4% | 2 | 6.16 ppb |
| CH4 | GOSAT-2 | 282 | 133 | 6 | 53% | 26% | 10 | 2.13 ppb |

**Agreement and trend**

| Gas | Product | vs reference (95% CI) | Collocated days | SD of daily diff | Drift vs reference (/yr) | Fitted growth (/yr) |
|---|---|---:|---:|---:|---:|---:|
| CO2 | OCO-2 | reference | — | — | — | 2.54 [2.44, 2.62] |
| CO2 | OCO-3 | +0.39 [+0.06, +0.74] ppm | 63 | 1.37 | +0.03 [−0.14, +0.22] | 2.52 [2.42, 2.62] |
| CO2 | GOSAT | −1.64 [−2.37, −0.95] ppm | 34 | 2.17 | +0.15 [−0.20, +0.54] | 2.45 [2.25, 2.62] |
| CO2 | GOSAT-2 | **+5.24 [+4.53, +5.93] ppm** | 60 | 2.83 | **+0.51 [+0.19, +0.83]** | **3.12 [2.92, 3.30]** |
| CH4 | TROPOMI | reference | — | — | — | 10.16 [9.81, 10.51] |
| CH4 | GOSAT | +8.55 [+5.52, +11.76] ppb | 39 | 10.6 | +0.68 [−0.67, +1.98] | 10.70 [9.16, 12.07] |
| CH4 | GOSAT-2 | +4.98 [+1.43, +8.59] ppb | 83 | 16.8 | **+3.54 [+1.96, +5.17]** | **14.66 [13.61, 15.63]** |

- **GOSAT-2 XCO2 is the outlier regardless of reference.** In the pairwise
  matrix (Figure 14d), OCO-2, OCO-3 and GOSAT all agree within 1.6 ppm of
  each other. GOSAT-2 sits +5.2, +5.7 and +6.8 ppm above them. The offset
  is 5.1–5.6 ppm in every collocation window tried, from same day / 100 km
  to ±7 days / 500 km. Its fitted growth rate (3.1 ppm/yr) is outside both
  OCO instruments' CIs and above NOAA's 2019–25 mean. OCO-2, OCO-3 and
  GOSAT all land at 2.45–2.54 ppm/yr, bracketing NOAA's 2.57.
- **GOSAT-2 XCH4 drifts upward by ~3.5 ppb/yr against TROPOMI.** It starts
  below TROPOMI in 2019–21 and ends well above it in 2025–26 (Figure 15c).
  The +5 ppb mean offset is therefore an average over a moving bias, not a
  constant. The result is a growth rate of 14.7 ppb/yr against 10.2
  (TROPOMI), 10.7 (GOSAT) and 10.9 (NOAA).
- **The GOSAT-2 bias grows across its processing batches.** Splitting the
  paired differences by the file-name input-data tag:

  | Tag (period) | CO2 vs OCO-2 | CH4 vs TROPOMI |
  |---|---:|---:|
  | 0023 (2019–21) | +4.5 ppm (24 d) | −3.9 ppb (31 d) |
  | 0024 (2022–Mar 2025) | +5.2 ppm (30 d) | +8.4 ppb (40 d) |
  | 0026 (Jun 2025–Feb 2026) | +8.1 ppm (6 d) | +16.5 ppb (12 d) |

  The CH4 bias also rises *within* the 0024 batch (+2.0 ppb in 2022 to
  +9.4 ppb in 2024). The drift is therefore probably partly, but not
  entirely, a processing-version effect.
- **GOSAT agrees in trend but not in level, and only samples the dry
  season.** It sits −1.6 ppm (CO2) and +8.6 ppb (CH4) off the reference,
  with a stable offset (drift CIs include 0). However, only 3–4% of its
  overpass days fall in the wet season, and it reaches just 2–3 regions.
- **OCO-3 is effectively interchangeable with OCO-2.** The +0.39 ppm
  offset is not robust: it ranges from −0.05 to +0.39 ppm across windows,
  and most of those windows' CIs include 0. Drift is zero and the growth
  rates are identical. OCO-2 edges ahead on months covered (82% vs 60%)
  and wet-season share (48% vs 43%).
- **Reported uncertainty ranks GOSAT-2 as the most precise CO2 instrument,
  which the collocations contradict.** Its daily paired-difference SD
  (2.8 ppm) is twice OCO-3's (1.4 ppm) against the same reference.
  Reported 1σ values are algorithm-specific and understate real scatter,
  so they should not be used to rank instruments.

### Verdict

- **XCO2: OCO-2**, with **OCO-3 as a compatible supplement**. The two agree
  to within ~0.4 ppm with no drift, and combining them adds overpass
  times and months. GOSAT is usable only as a dry-season cross-check after
  removing a ~1.6 ppm offset. **GOSAT-2 should not be used for absolute
  XCO2 or trends in its current form**, because it has a +5 ppm offset
  that grows over time.
- **XCH4: TROPOMI**, by a wide margin. It has 11× GOSAT-2's overpass days,
  a daily revisit, all 16 regions, 99% of months, and a growth rate
  consistent with NOAA. GOSAT is trend-consistent but offset by ~+9 ppb
  and dry-season-only. GOSAT-2 XCH4 drifts, so it should not be used for
  trends.

### Figures

![Figure 14: Cross-instrument comparison of XCO2](figures/fig14_cross_instrument_co2.png)

#### Figure 14: Cross-Instrument Comparison of XCO₂ over Ghana
- (a) Monthly means of daily means; gaps break the line.
- (b) Collocated paired differences against OCO-2. There is one dot per
  target overpass day, and the outlined marker is the mean with its 95%
  day-bootstrap CI.
- (c) The same differences through time, with OLS drift lines.
- (d) Mean paired difference for every instrument pair (row − column),
  labelled with collocated days. The diverging scale uses Experiment 2's
  validated pole pair through a neutral grey.
- (e) Fitted growth rate with 95% CI. The dashed line is NOAA's global
  2019–25 mean and the shading is its year-to-year range.

![Figure 15: Cross-instrument comparison of XCH4](figures/fig15_cross_instrument_ch4.png)

#### Figure 15: Cross-Instrument Comparison of XCH₄ over Ghana
Same layout as Figure 14, with TROPOMI as the reference (same day,
≤ 50 km), except panel (e). Panel (e) shows the **DLM trend** (local linear
trend + 12-month harmonic seasonal, fitted by maximum likelihood to monthly
means) with a 95% CI of ±1.96 SE, matching Section 3.3. The values are
TROPOMI 9.74 [5.32, 14.16], GOSAT 9.61 [3.82, 15.40] and GOSAT-2
14.93 [11.48, 18.38] ppb/yr. The "Fitted growth" column in the table above
(harmonic regression on daily means, day-bootstrap CI) is a different
estimator and gives a much narrower interval for TROPOMI (10.16 [9.81, 10.51]),
because it treats days as independent.
In Figure 14, panel (e) keeps the harmonic-regression estimate
(`TREND_ESTIMATOR` in the script).

![Figure 16: Instrument scorecard](figures/fig16_instrument_scorecard.png)

#### Figure 16: Instrument Scorecard
One row per gas and one column per metric. The "better" direction is
printed under each title. The dashed lines mark the season-neutral 58%
wet-season share and the 16-region maximum. The bias column shows the
magnitude of the offset against the densest instrument, with its 95% CI
and the signed value as a label. All colours and markers are the
project's validated sensor palette.

### Notes / Caveats

- **Agreement is not accuracy.** There is no TCCON site in Ghana, so the
  reference instruments are not truth. For CO2 the pairwise matrix makes
  the GOSAT-2 finding reference-independent. For CH4 there are only three
  instruments, and GOSAT vs GOSAT-2 collocate on just 12 days. The GOSAT
  +8.6 ppb offset could equally be a TROPOMI low bias. The absolute CH4
  level is therefore not settled by this experiment; only the drift is.
- **GOSAT's CH4 offset is window-sensitive.** It is +8.8 ppb at same
  day / 25 km but +4.2 ppb at ±3 days / 300 km, so its size should not be
  quoted to better than "roughly +4 to +9 ppb".
- **The GOSAT-2 tag split is thin at the end.** Tag 0026 has only 6 CO2
  and 12 CH4 collocated days. The version attribution is a lead to check
  against NIES's release notes for SWFP V02.30, not a conclusion.
- **Ghana's growth rate is not required to equal the global mean.**
  Regional growth can differ, and fitted rates here rest on uneven
  sampling. The NOAA band is a plausibility check, and the stronger
  evidence is that three independent CO2 instruments agree at
  2.45–2.54 ppm/yr while GOSAT-2 does not.
- **GOSAT-2 CO2 and CH4 share the same 282 soundings** (Experiment 1).
  Their sampling metrics are identical by construction, and their drifts
  are two gases from one instrument, not independent evidence of
  instrument-wide drift.
- **Wet-season shares are below 58% for every instrument.** This is
  Experiment 2's retention effect. TROPOMI's 37% still means ~530 wet-
  season days, more than any other product has in total.
- **TROPOMI's residual SD of daily means around the trend fit (15 ppb)
  exceeds GOSAT's (11 ppb).** This reflects partial-swath days sampling
  different parts of Ghana. It is not a precision measure and is not used
  in the ranking.
