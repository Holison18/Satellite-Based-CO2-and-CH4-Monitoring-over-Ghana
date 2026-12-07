2.2. Data Acquisition and Description

Five satellite column products spanning January 2019 to September 2026 and one
administrative boundary dataset were obtained. Table 1 summarizes the version,
native spatial resolution, sampling characteristics, and access portal of each
dataset.

Table 1: Satellite and ancillary datasets used in this study.

| Product / sensor | Data record & version | Native spatial resolution | Temporal sampling | Period used | Access portal |
|---|---|---|---|---|---|
| Sentinel-5P TROPOMI | L2__CH4___; RPRO/OFFL/NRTI streams; processor v02.02.00–v02.09.01 (non-uniform — see §2.2.1) | 7 × 7 km² (nadir) through 5 Aug 2019; 5.5 × 7 km² from 6 Aug 2019 | Daily; ~13:30 LT | Jan 2019 – Sep 2026 | dataspace.copernicus.eu |
| OCO-2 | OCO2_L2_Lite_FP; build B11210Ar (Dec 2018–Mar 2024) → B11211Ar (Apr 2024–Mar 2026) | 1.29 × 2.25 km² | 16-day repeat; ~13:36 LT | Jan 2019 – Mar 2026 | disc.gsfc.nasa.gov |
| OCO-3 (ISS) | OCO3_L2_Lite_FP; build B11072Ar (Aug 2019–Apr 2025) → B11077Ar (Feb 2025–Apr 2026) → B11080Ar (May–Jun 2026) | ~1.6 × 2.2 km² | Precessing ISS orbit; variable LT | Aug 2019 – Jun 2026 | disc.gsfc.nasa.gov |
| GOSAT TANSO-FTS | NIES SWIR L2 XCO₂/XCH₄; V03.05 (uniform across record) | 10.5 km (diameter) | 3-day repeat; ~13:00 LT | Feb 2019 – Jun 2026 | data2.gosat.nies.go.jp |
| GOSAT-2 TANSO-FTS-2 | NIES SWFP L2 XCO₂/XCH₄; product V02.30, algorithm V01.00 (uniform); internal input-data tag advanced 0023→0028 across four release batches | 9.7 km (diameter) | 6-day repeat cycle (pointing-driven ~3-day revisit); LTDN ~13:00 ± 0.15 h | Mar 2019 – Jun 2026 | data2.gosat.nies.go.jp |
| GADM v4.1 | gadm41_GHA, level 0 used for clipping (levels 1–2 available) | Vector polygon (level 0: 35,250 vertices, 17 rings) | Static | — | gadm.org/download_country.html |

2.2.1. Sentinel-5P TROPOMI Methane

Column-averaged dry-air mole fractions of methane (XCH₄) were acquired from the
TROPOspheric Monitoring Instrument (TROPOMI) aboard the Sentinel-5 Precursor
platform. The Level 2 methane product retrieves XCH₄ from the 2.3 µm
shortwave-infrared band and delivers near-daily global coverage from a
sun-synchronous orbit with an overpass near 13:30 local time. Sha et al. (2021)
established the operational maturity of this retrieval by validating
Sentinel-5P methane and carbon monoxide products against TCCON and NDACC
stations. The bias-corrected field methane_mixing_ratio_bias_corrected was
extracted alongside its reported precision, the continuous quality descriptor
qa_value, and per-scanline acquisition timestamps.

Processor continuity across the record bears directly on trend interpretation,
because revisions to spectroscopy and bias correction between processor
versions can introduce step changes that a linear trend estimator would
absorb. Granule filenames across the full 3,545-file archive were parsed for
data stream and processor version to test this directly. The record is
non-uniform: it comprises three data streams (reprocessed RPRO, offline OFFL,
and near-real-time NRTI) and seven distinct processor versions. The 2019–2022
period is dominated by a single reprocessed baseline (RPRO, v02.04.00; 1,599
files, Jan 2019–Jul 2022), after which the operational OFFL stream advances
through v02.02.00, v02.04.00, v02.05.00, v02.06.00, v02.07.01, v02.08.00, and
v02.09.01 in sequence through September 2026, interspersed with small
reprocessing (RPRO) batches that revisit earlier dates under a newer version.
The final 58 granules (16 Aug–17 Sep 2026) are NRTI stream, a provisional
near-real-time product not yet superseded by offline reprocessing and
carrying its own latency/quality caveats. Separately, the TROPOMI CH4 ground
pixel size was reduced from 7 × 7 km² to 5.5 × 7 km² on 6 August 2019,
meaning the first ~7 months of the record (Jan–Aug 2019) were acquired at
coarser native resolution than the remainder. Given this dual
processor-version and pixel-size heterogeneity, trend estimates were tested
with and without the pre-transition segments (see Section 3.4).

2.2.2. OCO-2 and OCO-3 Carbon Dioxide

Column-averaged dry-air mole fractions of carbon dioxide (XCO₂) were acquired
from the Orbiting Carbon Observatory 2 (OCO-2) and Orbiting Carbon Observatory
3 (OCO-3) Level 2 Lite full-physics products. Both missions apply the
Atmospheric CO₂ Observations from Space (ACOS) retrieval, which O'Dell et al.
(2011) described and validated against synthetic observations, and which
exploits the oxygen A-band together with weak and strong CO₂ absorption
bands. OCO-2 operates in a sun-synchronous orbit with a 16-day repeat cycle
and a narrow swath, while OCO-3 is mounted on the International Space Station
and samples a precessing orbit, which yields variable overpass times and an
irregular revisit interval. OCO-3 additionally supports a Snapshot Area Map
(SAM) observing mode that acquires dense contiguous rasters over designated
targets, so the operation_mode field was retained to isolate these
acquisitions.

Both records span more than one processing build: OCO-2 transitions from
B11210Ar to B11211Ar on 1 April 2024, and OCO-3 advances from B11072Ar to
B11077Ar (1 Feb 2025) and again to B11080Ar (1 May 2026). Unlike the TROPOMI
transitions, these are sequential, non-overlapping build upgrades with no
out-of-order reprocessing of earlier dates, and were not found to warrant a
segmented trend test on that basis alone.

2.2.3. GOSAT TANSO-FTS Carbon Dioxide and Methane

XCO₂ and XCH₄ were obtained from the Thermal and Near-infrared Sensor for
Carbon Observation Fourier Transform Spectrometer (TANSO-FTS) aboard the
Greenhouse Gases Observing SATellite (GOSAT), using the National Institute for
Environmental Studies (NIES) shortwave-infrared Level 2 product, version
V03.05, uniform across the full archive. Yoshida (2013) documented successive
revisions of this retrieval and their validation against TCCON.
Bias-corrected mixing ratios, their reported uncertainties, and the total
post-screening result flag were extracted, with products distributed as
monthly archives of daily Hierarchical Data Format files. Archive coverage is
intermittent by design (66 monthly CO₂ archives and 60 monthly CH₄ archives
between February 2019 and June 2026), consistent with GOSAT's sparse global
sampling density.

2.2.4. GOSAT-2 TANSO-FTS-2 Carbon Dioxide and Methane

XCO₂ and XCH₄ were additionally obtained from the second-generation Thermal
and Near-infrared Sensor for Carbon Observation Fourier Transform
Spectrometer (TANSO-FTS-2) aboard GOSAT-2, using the NIES SWIR Full-Physics
(SWFP) Level 2 product. Suto et al. (2021) characterized the instrument's
performance during its first year in orbit. Unlike GOSAT, GOSAT-2 reports
both gases in a single per-day file, from which xco2 and xch4 and their
respective quality flags were extracted separately alongside the shared
sounding geometry. The instrument has a 9.7 km ground footprint at nadir from
a 613 km sun-synchronous orbit (repeat cycle 6 days, pointing-driven revisit
approximately every 3 days, local descending-node crossing ~13:00 ± 0.15 h).
The product-level algorithm version (V02.30, base algorithm V01.00) is
uniform across the full March 2019–June 2026 archive; only an internal
input-data revision tag advances across four release batches, which does not
constitute an algorithm-level discontinuity of the kind assessed for TROPOMI
in Section 2.2.1.

2.2.5. Administrative Boundaries

National and regional boundaries were obtained from the Global Administrative
Areas database, version 4.1 (`gadm41_GHA`, shapefile format), which provides
country level 0, regional level 1, and district level 2 layers. Soundings
were clipped to Ghana using the level-0 (country) layer — a single polygon
of 35,250 vertices across 17 rings (the national outline plus enclosed
features such as Lake Volta) — via an exact point-in-polygon test. The
boundaries are distributed in the World Geodetic System 1984 geographic
coordinate reference system, which matches the geolocation convention of all
five satellite products, so no reprojection was required. Levels 1 and 2 are
available in the same archive for regional-scale breakdowns but were not
used in the country-wide clip.

*Correction note:* an earlier draft of this pipeline used a simplified,
23-vertex placeholder boundary of unverified provenance while the official
GADM shapefiles were being sourced. All sounding counts in this paper are
based on the GADM v4.1 level-0 layer described above, not that placeholder
(see `experiments.md`, Experiment 1, for the before/after reprocessing
record).
