"""Task D: for national TROPOMI XCH4, compute the calendar-month climatology two ways on the
WP2 monthly table built from overpass-day means:
  (1) equal weight per year
  (2) pooled, weighting each year-month by its number of overpass days
Both with and without detrending (WP2 linear + 2-harmonic OLS trend b*(t - 2019)).
Also reports amplitudes (max - min) and the share of August overpass days from the largest single year.
Saves revision/results/D_pooled_vs_equal.csv. Read-only on data/.
"""
import os
import calendar
import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
RES = os.path.join(ROOT, "revision", "results")

mt = pd.read_csv(os.path.join(RES, "WP2_monthly_tables.csv"))
df = mt[(mt["product"] == "TROPOMI") & (mt["gas"] == "CH4") & (mt["zone"] == "National")].copy()
df = df.sort_values(["year", "month"]).reset_index(drop=True)
print(f"INPUT WP2_monthly_tables.csv (TROPOMI CH4 National): {len(df)} year-months, "
      f"{df['n_overpass_days'].sum():,} total overpass days, {df['n_soundings'].sum():,} soundings")

# WP2 OLS detrending: value = a + b*(t - 2019) + sin/cos(2 pi t) + sin/cos(4 pi t)
t = df["t"].to_numpy()
w = 2.0 * np.pi * t
X = np.column_stack([np.ones_like(t), t - 2019.0, np.sin(w), np.cos(w), np.sin(2 * w), np.cos(2 * w)])
v = df["value"].to_numpy()
days = df["n_overpass_days"].to_numpy(dtype=float)

beta_ols = np.linalg.lstsq(X, v, rcond=None)[0]
b_ols = float(beta_ols[1])
df["value_detrended"] = v - b_ols * (t - 2019.0)

# Also compute WLS trend (weighted by n_overpass_days) as a sensitivity check
sw = np.sqrt(days)
beta_wls = np.linalg.lstsq(X * sw[:, None], v * sw, rcond=None)[0]
b_wls = float(beta_wls[1])
df["value_detrended_wls"] = v - b_wls * (t - 2019.0)

print(f"WP2 OLS trend b = {b_ols:+.4f} ppb/yr  (for reference: day-weighted WLS b = {b_wls:+.4f} ppb/yr)")

# Inspect August breakdown by year
aug = df[df["month"] == 8][["year", "value", "value_detrended", "n_overpass_days", "n_soundings"]].copy()
aug["share_of_aug_days"] = aug["n_overpass_days"] / aug["n_overpass_days"].sum()
print("\n=== August year-by-year breakdown ===")
print(aug.to_string(index=False))

rows = []
for m in range(1, 13):
    g = df[df["month"] == m]
    tot_days = int(g["n_overpass_days"].sum())
    idx_max = g["n_overpass_days"].idxmax()
    top_yr = int(g.loc[idx_max, "year"])
    top_days = int(g.loc[idx_max, "n_overpass_days"])
    top_share = top_days / tot_days

    eq_raw = float(g["value"].mean())
    po_raw = float(np.average(g["value"], weights=g["n_overpass_days"]))
    eq_det = float(g["value_detrended"].mean())
    po_det = float(np.average(g["value_detrended"], weights=g["n_overpass_days"]))
    po_det_wls = float(np.average(g["value_detrended_wls"], weights=g["n_overpass_days"]))

    rows.append(dict(
        row_type="month",
        month=m,
        label=calendar.month_abbr[m],
        n_years=int(g["year"].nunique()),
        total_overpass_days=tot_days,
        largest_year=top_yr,
        largest_year_days=top_days,
        largest_year_share=round(top_share, 6),
        equal_raw=eq_raw,
        pooled_raw=po_raw,
        equal_detrended=eq_det,
        pooled_detrended=po_det,
        pooled_detrended_wls=po_det_wls,
    ))

res = pd.DataFrame(rows)

# Cross-check equal_detrended against WP2_climatologies.csv
wp2_clim = pd.read_csv(os.path.join(RES, "WP2_climatologies.csv"))
wp2_nat = wp2_clim[(wp2_clim["product"] == "TROPOMI") & (wp2_clim["gas"] == "CH4") & (wp2_clim["zone"] == "National")].sort_values("month")
max_diff = float(np.abs(res["equal_detrended"].to_numpy() - wp2_nat["clim_detrended"].to_numpy()).max())
print(f"\nCross-check equal_detrended vs WP2_climatologies.csv: max |diff| = {max_diff:.2e} ppb")
assert max_diff < 1e-10, "Mismatch against WP2_climatologies.csv!"

# Summary rows
cols = ["equal_raw", "pooled_raw", "equal_detrended", "pooled_detrended", "pooled_detrended_wls"]
amp_row = dict(row_type="summary", month=np.nan, label="amplitude_max_min",
               n_years=np.nan, total_overpass_days=int(res["total_overpass_days"].sum()),
               largest_year=np.nan, largest_year_days=np.nan, largest_year_share=np.nan)
max_row = dict(row_type="summary", month=np.nan, label="month_max",
               n_years=np.nan, total_overpass_days=np.nan,
               largest_year=np.nan, largest_year_days=np.nan, largest_year_share=np.nan)
min_row = dict(row_type="summary", month=np.nan, label="month_min",
               n_years=np.nan, total_overpass_days=np.nan,
               largest_year=np.nan, largest_year_days=np.nan, largest_year_share=np.nan)

for c in cols:
    amp_row[c] = float(res[c].max() - res[c].min())
    max_row[c] = int(res.loc[res[c].idxmax(), "month"])
    min_row[c] = int(res.loc[res[c].idxmin(), "month"])

out = pd.concat([res, pd.DataFrame([amp_row, max_row, min_row])], ignore_index=True)

# Keep integer-like columns clean in CSV
for ic in ["month", "n_years", "total_overpass_days", "largest_year", "largest_year_days"]:
    out[ic] = out[ic].astype("Int64")

out_path = os.path.join(RES, "D_pooled_vs_equal.csv")
out.to_csv(out_path, index=False)

pd.set_option("display.width", 220)
pd.set_option("display.max_columns", 20)
print("\n=== D_pooled_vs_equal.csv ===")
print(out.to_string(index=False))
print("\n=== Amplitudes (max - min, ppb) ===")
for c in cols:
    m_hi = int(max_row[c])
    m_lo = int(min_row[c])
    print(f"  {c:22s}: {amp_row[c]:6.2f} ppb  (max {calendar.month_abbr[m_hi]} = {res.loc[m_hi-1, c]:.2f}, "
          f"min {calendar.month_abbr[m_lo]} = {res.loc[m_lo-1, c]:.2f})")

aug_row = res[res["month"] == 8].iloc[0]
print(f"\nAugust largest single year: {int(aug_row['largest_year'])} with "
      f"{int(aug_row['largest_year_days'])}/{int(aug_row['total_overpass_days'])} overpass days "
      f"({aug_row['largest_year_share']*100:.2f}%)")
print(f"Saved: {out_path}")
