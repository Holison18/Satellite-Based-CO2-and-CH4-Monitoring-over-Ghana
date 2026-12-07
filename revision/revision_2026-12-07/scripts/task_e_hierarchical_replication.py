"""Task E: replicate the Section 3.3 hierarchical climatology (monthly sounding means within each
year with >= 10 TROPOMI or >= 5 OCO QC-passed soundings, then averaged across years with equal
weight per year), both raw and after subtracting the WP2 trend b*(t - 2019) from each monthly mean.

Note: a full repository search confirmed that no script in scripts/, sam_reconciliation/, scratch/
or the project root implements this Section 3.3 hierarchical climatology (consistent with WP7's
finding that the Section 3.3 pooled OCO code is not in the repository). This script implements the
exact specification directly from data/processed/*_ghana.parquet (read-only).

Saves revision/results/E_hierarchical_replication.csv.
"""
import os
import calendar
import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
PROC = os.path.join(ROOT, "data", "processed")
RES = os.path.join(ROOT, "revision", "results")

wp2_amp = pd.read_csv(os.path.join(RES, "WP2_amplitudes.csv"))
wp2_nat = wp2_amp[wp2_amp["zone"] == "National"].set_index(["product", "gas"])
man = pd.read_csv(os.path.join(RES, "WP1_manifest.csv"))
kept_trop = set(man.loc[(man["location"] == "S5P_CH4_HiR") & (man["kept_by_rule"].astype(str) == "True"), "file"])

trop = pd.read_parquet(os.path.join(PROC, "TROPOMI_CH4_ghana.parquet"),
                       columns=["time", "value", "quality_pass", "source_file"])
o2 = pd.read_parquet(os.path.join(PROC, "OCO-2_CO2_ghana.parquet"),
                     columns=["time", "value", "quality_pass"])
o3 = pd.read_parquet(os.path.join(PROC, "OCO-3_CO2_ghana.parquet"),
                     columns=["time", "value", "quality_pass"])

for d in (trop, o2, o3):
    d["time"] = pd.to_datetime(d["time"])

trop_pass = trop[trop["quality_pass"]].copy()
trop_win_dedup = trop_pass[(trop_pass["time"] >= "2019-01-01") & (trop_pass["time"] < "2026-09-01") &
                           (trop_pass["source_file"].isin(kept_trop))].copy()
trop_pre_aug26 = trop_pass[(trop_pass["time"] >= "2019-01-01") & (trop_pass["time"] < "2026-08-01")].copy()

o2_pass = o2[o2["quality_pass"]].copy()
o3_pass = o3[o3["quality_pass"]].copy()
oco_pool = pd.concat([o2_pass, o3_pass], ignore_index=True)

SPECS = [
    ("TROPOMI", "CH4", "ppb", "all_rows (Jan 2019-Sep 2026)", trop_pass, 10, 41.6, ("TROPOMI", "CH4")),
    ("TROPOMI", "CH4", "ppb", "Jan 2019-Aug 2026 (dedup)", trop_win_dedup, 10, 41.6, ("TROPOMI", "CH4")),
    ("TROPOMI", "CH4", "ppb", "pre-Aug 2026 (<2026-08-01)", trop_pre_aug26, 10, 41.6, ("TROPOMI", "CH4")),
    ("OCO pooled", "CO2", "ppm", "all_rows (Jan 2019-Jun 2026)", oco_pool, 5, 10.2, ("OCO pooled", "CO2")),
    ("OCO-2", "CO2", "ppm", "all_rows (Jan 2019-Mar 2026)", o2_pass, 5, 8.1, ("OCO-2", "CO2")),
    ("OCO-3", "CO2", "ppm", "all_rows (Aug 2019-Jun 2026)", o3_pass, 5, 16.7, ("OCO-3", "CO2")),
]

rows = []
for name, gas, unit, window, df, min_n, pub_amp, wp2_key in SPECS:
    d = df.copy()
    d["year"] = d["time"].dt.year
    d["month"] = d["time"].dt.month
    ym = d.groupby(["year", "month"])["value"].agg(mean="mean", n="size").reset_index()
    ym = ym[ym["n"] >= min_n].copy()
    ym["t"] = ym["year"] + (ym["month"] - 0.5) / 12.0

    b = float(wp2_nat.loc[wp2_key, "trend_b_per_yr"])
    a1_wp2 = float(wp2_nat.loc[wp2_key, "A1_new"])
    ym["mean_detrended"] = ym["mean"] - b * (ym["t"] - 2019.0)

    cl_raw = ym.groupby("month")["mean"].mean().reindex(range(1, 13))
    cl_det = ym.groupby("month")["mean_detrended"].mean().reindex(range(1, 13))

    raw_amp = float(cl_raw.max() - cl_raw.min())
    det_amp = float(cl_det.max() - cl_det.min())
    raw_mmax, raw_mmin = int(cl_raw.idxmax()), int(cl_raw.idxmin())
    det_mmax, det_mmin = int(cl_det.idxmax()), int(cl_det.idxmin())

    rows.append(dict(
        series=name,
        gas=gas,
        unit=unit,
        window=window,
        min_soundings_per_ym=min_n,
        n_year_months=len(ym),
        cal_months_present=int(cl_raw.notna().sum()),
        published_amp=pub_amp,
        raw_amp=round(raw_amp, 4),
        raw_max_val=round(float(cl_raw.max()), 4),
        raw_min_val=round(float(cl_raw.min()), 4),
        raw_month_max=raw_mmax,
        raw_month_min=raw_mmin,
        wp2_trend_b_per_yr=round(b, 6),
        detrended_amp=round(det_amp, 4),
        detrended_max_val=round(float(cl_det.max()), 4),
        detrended_min_val=round(float(cl_det.min()), 4),
        detrended_month_max=det_mmax,
        detrended_month_min=det_mmin,
        diff_detrended_minus_raw=round(det_amp - raw_amp, 4),
        wp2_A1_new_ref=round(a1_wp2, 4),
    ))

    # Print diagnostics for OCO-3 peak/trough months (why raw is 16.7 and drops drastically!)
    if name in ("OCO-3", "OCO pooled", "OCO-2") or window == "all_rows (Jan 2019-Sep 2026)":
        print(f"\n--- {name} ({window}) [b={b:+.4f} {unit}/yr] ---")
        print(f"  Raw:       amp={raw_amp:.2f} {unit} (max {calendar.month_abbr[raw_mmax]}={cl_raw[raw_mmax]:.2f}, "
              f"min {calendar.month_abbr[raw_mmin]}={cl_raw[raw_mmin]:.2f})  | published={pub_amp}")
        print(f"  Detrended: amp={det_amp:.2f} {unit} (max {calendar.month_abbr[det_mmax]}={cl_det[det_mmax]:.2f}, "
              f"min {calendar.month_abbr[det_mmin]}={cl_det[det_mmin]:.2f})  | WP2 A1_new={a1_wp2:.2f}")
        if name == "OCO-3":
            for mm in (raw_mmax, raw_mmin):
                sub_m = ym[ym["month"] == mm][["year", "n", "mean", "mean_detrended"]]
                print(f"    OCO-3 month {calendar.month_abbr[mm]} years: " +
                      ", ".join(f"{int(r.year)} (n={int(r.n)}, raw={r['mean']:.2f}, det={r.mean_detrended:.2f})"
                                for _, r in sub_m.iterrows()))

out = pd.DataFrame(rows)
out_path = os.path.join(RES, "E_hierarchical_replication.csv")
out.to_csv(out_path, index=False)

pd.set_option("display.width", 260)
pd.set_option("display.max_columns", 30)
print("\n=== E_hierarchical_replication.csv ===")
print(out[["series", "window", "n_year_months", "published_amp", "raw_amp", "raw_month_max", "raw_month_min",
           "wp2_trend_b_per_yr", "detrended_amp", "detrended_month_max", "detrended_month_min", "wp2_A1_new_ref"]].to_string(index=False))
print(f"\nSaved: {out_path}")
