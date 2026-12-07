"""WP1b: sensitivity of the national TROPOMI XCH4 trend (read-only on data/).

Method = scripts/experiment9_cross_instrument.py::dlm_growth, which its docstring/experiments.md identify as the
Section 3.3 estimator (the manuscript itself is not in the repository): local-linear-trend + 12-month seasonal
(2 harmonics) unobserved-components model, ML fit, applied to monthly means of QC-passed (qa_value > 0.5) soundings;
growth = time-averaged smoothed slope x 12; SE = time-averaged smoothed slope SE x 12; 95% interval = +/-1.96 SE.
Only the input selection differs between fits (and, for fit 4, step regressors are added).
"""
import os, warnings
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import statsmodels.api as sm

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
PQ = os.path.join(ROOT, "data", "processed", "TROPOMI_CH4_ghana.parquet")
MAN = os.path.join(ROOT, "revision", "results", "WP1_manifest.csv")
MET = os.path.join(ROOT, "data", "processed", "covariates", "cross_instrument_metrics.csv")
RES = os.path.join(ROOT, "revision", "results")
log = []
def p(s=""):
    print(s); log.append(str(s))

def show(path, nrows=None, cols=None, dtypes=None):
    p(f"INPUT {os.path.relpath(path, ROOT)}  rows={nrows:,}")
    for c, t in dtypes: p(f"    {c:<20}{t}" + ("" if cols is None or c in cols else "   (not used)"))

pf = pq.ParquetFile(PQ)
show(PQ, pf.metadata.num_rows, {"time", "value", "quality_pass", "source_file"}, [(f.name, str(f.type)) for f in pf.schema_arrow])
man = pd.read_csv(MAN, parse_dates=["start", "end", "processing_time"])
show(MAN, len(man), {"file", "location", "stream", "start", "processor_version", "kept_by_rule"}, [(c, str(t)) for c, t in man.dtypes.items()])
met = pd.read_csv(MET)
p(f"INPUT {os.path.relpath(MET, ROOT)} rows={len(met)} (only used for the replication check: dlm_growth, dlm_se of TROPOMI)")

df = pd.read_parquet(PQ, columns=["time", "value", "quality_pass", "source_file"])
df["time"] = pd.to_datetime(df["time"])
man_a = man[man["location"] == "S5P_CH4_HiR"].copy()
man_a["kept_by_rule"] = man_a["kept_by_rule"].astype(bool)
df = df.merge(man_a[["file", "stream", "processor_version", "kept_by_rule"]], left_on="source_file", right_on="file", how="left", validate="m:1")
assert df["stream"].notna().all(), "sounding rows whose source_file is not in manifest"
qp = df[df["quality_pass"]].copy()
p(f"\nQC-passed (qa_value>0.5) soundings: {len(qp):,}")

WIN_END = pd.Timestamp("2026-09-01")
def monthly(d):
    mon = d.groupby(d["time"].dt.to_period("M"))["value"].mean()
    return mon.reindex(pd.period_range(mon.index.min(), mon.index.max(), freq="M"))

def fit(mon, exog=None):
    m = sm.tsa.UnobservedComponents(mon.to_numpy("float64"), level="local linear trend",
                                    freq_seasonal=[{"period": 12, "harmonics": 2}], exog=exog)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = m.fit(disp=False, maxiter=500)
    slope = r.smoothed_state[1] * 12.0
    with np.errstate(invalid="ignore"):
        se = np.sqrt(r.smoothed_state_cov[1, 1]) * 12.0
    return r, float(np.mean(slope)), float(np.mean(se))

# ---- replication check: exact dlm_growth() inputs (all QC-passed rows, no dedup, no window)
r0, g0, s0 = fit(monthly(qp))
ref = met[(met["gas"] == "CH4") & (met["product"] == "TROPOMI")].iloc[0]
p(f"\nREPLICATION of Section 3.3 number (all QC-passed rows, no dedup, no window cut):")
p(f"   this script: {g0:.3f} +/- {s0:.3f} -> [{g0 - 1.96 * s0:.2f}, {g0 + 1.96 * s0:.2f}] ppb/yr")
p(f"   stored in cross_instrument_metrics.csv: {ref['dlm_growth']:.3f} +/- {ref['dlm_se']:.3f} -> [{ref['dlm_lo']:.2f}, {ref['dlm_hi']:.2f}]")
daily_first = qp.assign(day=qp["time"].dt.normalize()).groupby("day")["value"].mean()
mon_d = daily_first.groupby(daily_first.index.to_period("M")).mean()
mon_d = mon_d.reindex(pd.period_range(mon_d.index.min(), mon_d.index.max(), freq="M"))
rd, gd, sd = fit(mon_d)
p(f"   variant 'monthly mean of DAILY means' (docstring wording): {gd:.3f} +/- {sd:.3f}")
repl = pd.DataFrame([dict(version="as run (soundings->month)", growth=g0, se=s0, lo=g0 - 1.96 * s0, hi=g0 + 1.96 * s0),
                     dict(version="daily means first", growth=gd, se=sd, lo=gd - 1.96 * sd, hi=gd + 1.96 * sd),
                     dict(version="stored metrics csv", growth=ref["dlm_growth"], se=ref["dlm_se"], lo=ref["dlm_lo"], hi=ref["dlm_hi"])])
repl.to_csv(os.path.join(RES, "WP1_trend_replication.csv"), index=False)

# ---- analysis populations
base = qp[qp["kept_by_rule"] & (qp["time"] < WIN_END)]
p(f"\nBaseline population: QC-passed, after duplicate rule, Jan 2019-Aug 2026: {len(base):,} soundings "
  f"(dropped by duplicate rule {int((~qp['kept_by_rule']).sum())}, after Aug 2026 {int((qp['time'] >= WIN_END).sum())} incl. overlap)")

def row(name, d, exog_cols=None, exog=None, note=""):
    mon = monthly(d)
    r, g, s = fit(mon, exog)
    out = dict(fit=name, n_soundings=len(d), first_month=str(mon.index.min()), last_month=str(mon.index.max()),
               n_months_observed=int(mon.notna().sum()), n_months_span=len(mon),
               trend_ppb_per_yr=g, se_ppb_per_yr=s, ci95_lo=g - 1.96 * s, ci95_hi=g + 1.96 * s, note=note)
    if exog_cols:
        for c, nm in enumerate(exog_cols):
            out[f"step_{nm}_ppb"] = float(r.params[-len(exog_cols) + c]) if False else float(r.params[r.param_names.index(f"beta.x{c + 1}")])
            out[f"step_{nm}_se"] = float(r.bse[r.param_names.index(f"beta.x{c + 1}")])
    return out

rows = []
rows.append(row("1_baseline", base, note="QC-passed, duplicate rule, Jan 2019-Aug 2026"))
rows.append(row("2_excl_to_5Aug2019", base[base["time"] >= pd.Timestamp("2019-08-06")], note="drops 1 Jan-5 Aug 2019"))
rpro = base[base["stream"] == "RPRO"]
rows.append(row("3_RPRO_only", rpro, note="all RPRO files incl. 34 scattered RPRO files of versions 02.06.00/02.08.00/02.09.01 after Jul 2022"))
rows.append(row("3b_RPRO_0204_campaign", rpro[rpro["processor_version"] == "02.04.00"],
                note="RPRO 02.04.00 only = contiguous reprocessing, 2019-01-01 to 2022-07-25"))

# step dates from the manifest
def first_start(ver, operational):
    m = man_a[(man_a["processor_version"] == ver) & man_a["kept_by_rule"]]
    if operational: m = m[m["stream"].isin(["OFFL", "NRTI"])]
    return m["start"].min()
VERS = ["02.06.00", "02.07.01", "02.08.00"]
op_dates = {v: first_start(v, True) for v in VERS}
any_dates = {v: first_start(v, False) for v in VERS}
p("\nStep dates (manifest, first granule start): operational OFFL: " + ", ".join(f"{v} {d:%Y-%m-%d}" for v, d in op_dates.items()))
p("                                              any stream     : " + ", ".join(f"{v} {d:%Y-%m-%d}" for v, d in any_dates.items()))

def step_matrix(index, dates):
    """Fraction of each month's days on/after the step date (0 before, 1 after, fractional in the switch month)."""
    cols = []
    for v in VERS:
        d0 = dates[v]
        col = []
        for per in index:
            s, e = per.start_time, per.end_time.normalize() + pd.Timedelta(days=1)
            col.append(float(np.clip((e - max(s, d0)).days / (e - s).days, 0, 1)) if e > d0 else 0.0)
        cols.append(col)
    return np.array(cols).T

idx = monthly(base).index
names = [v.replace(".", "") for v in VERS]
rows.append(row("4_baseline_plus_steps", base, names, step_matrix(idx, op_dates),
                note="steps at first OFFL date of each version: " + "; ".join(f"{v}={d:%Y-%m-%d}" for v, d in op_dates.items())))
rows.append(row("4b_steps_first_any_stream", base, names, step_matrix(idx, any_dates),
                note="steps at first date in ANY stream: " + "; ".join(f"{v}={d:%Y-%m-%d}" for v, d in any_dates.items())))

out = pd.DataFrame(rows)
out.to_csv(os.path.join(RES, "WP1_trend_sensitivity.csv"), index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 40)
p("\n" + out.drop(columns=["note"]).round(3).to_string(index=False))
p("\nnotes:")
for r_ in rows: p(f"  {r_['fit']}: {r_['note']}")
with open(os.path.join(RES, "WP1b_printout.txt"), "w", encoding="utf-8") as fh:
    fh.write("\n".join(log) + "\n")
