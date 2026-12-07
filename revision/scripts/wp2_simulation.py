"""WP2 follow-up: which amplitude estimator (old same-year-deviation A1, new detrended A1, harmonic A2) recovers a known truth?

Truth per series = the seasonal harmonics + trend fitted to the real monthly table (WP2_monthly_tables.csv).
True A1 = max-min of the true seasonal cycle at the 12 mid-month times; true A2 = 2*sqrt(c^2+s^2).
Simulated data are placed on exactly the year-months (and overpass-day counts) that the real series has, so the real sampling gaps are kept.
Noise scenarios: none (pure sampling + trend effect), iid (sd = real residual sd), year (half the variance is a per-year offset),
days (iid noise with variance proportional to 1/overpass days, same mean variance).
Read-only on data/. Output: revision/results/WP2_simulation.csv
"""
import os
import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
RES = os.path.join(ROOT, "revision", "results")
M = pd.read_csv(os.path.join(RES, "WP2_monthly_tables.csv"))
print("INPUT WP2_monthly_tables.csv", M.shape, list(M.columns), "(derived from data/processed/*_ghana.parquet in WP2)")
N_SIM = 1000

def design(t):
    w = 2 * np.pi * t
    return np.column_stack([np.ones_like(t), t - 2019.0, np.sin(w), np.cos(w), np.sin(2 * w), np.cos(2 * w)])

def clim(month, v):
    cnt = np.bincount(month, minlength=13)[1:]
    s = np.bincount(month, weights=v, minlength=13)[1:]
    out = np.full(12, np.nan); out[cnt > 0] = s[cnt > 0] / cnt[cnt > 0]
    return out

def estimators(t, month, year, v):
    X = design(t)
    beta = np.linalg.lstsq(X, v, rcond=None)[0]
    cn = clim(month, v - beta[1] * (t - 2019.0))
    co = clim(month, v - pd.Series(v).groupby(year).transform("mean").to_numpy())
    return (np.ptp(cn), np.ptp(co), 2 * np.hypot(beta[2], beta[3]), beta[1])

rng = np.random.default_rng(0)
rows = []
for (prod, gas, zone), d in M.groupby(["product", "gas", "zone"], sort=False):
    if prod == "GOSAT":
        continue
    d = d.sort_values(["year", "month"])
    t, month, year, v = d["t"].to_numpy(), d["month"].to_numpy(), d["year"].to_numpy(), d["value"].to_numpy()
    nd = d["n_overpass_days"].to_numpy().astype(float)
    X = design(t)
    beta = np.linalg.lstsq(X, v, rcond=None)[0]
    resid_sd = np.std(v - X @ beta, ddof=6)
    seasonal = lambda tt: design(tt)[:, 2:] @ beta[2:]
    tm = 2019.0 + (np.arange(12) + 0.5) / 12.0   # 12 mid-month times (seasonal terms are periodic)
    sc = seasonal(tm)
    A1_true, A2_true, b_true = np.ptp(sc), 2 * np.hypot(beta[2], beta[3]), beta[1]
    truth = X @ beta
    w = 1.0 / nd; w = w / w.mean()
    scen = {"none": lambda: np.zeros(len(t)),
            "iid": lambda: rng.normal(0, resid_sd, len(t)),
            "year": lambda: (pd.Series(rng.normal(0, resid_sd * np.sqrt(.5), len(np.unique(year))), index=np.unique(year)).reindex(year).to_numpy()
                             + rng.normal(0, resid_sd * np.sqrt(.5), len(t))),
            "days": lambda: rng.normal(0, resid_sd * np.sqrt(w))}
    for name, noise in scen.items():
        n_sim = 1 if name == "none" else N_SIM
        est = np.array([estimators(t, month, year, truth + noise()) for _ in range(n_sim)])
        e = est.mean(0)
        rows.append(dict(product=prod, gas=gas, zone=zone, noise=name, n_months=len(t), resid_sd=resid_sd,
                         A1_true=A1_true, A2_true=A2_true, trend_true=b_true,
                         A1_new_mean=e[0], A1_old_mean=e[1], A2_mean=e[2], trend_mean=e[3],
                         A1_new_bias=e[0] - A1_true, A1_old_bias=e[1] - A1_true, A2_bias=e[2] - A2_true,
                         A1_new_rmse=np.sqrt(np.mean((est[:, 0] - A1_true) ** 2)), A1_old_rmse=np.sqrt(np.mean((est[:, 1] - A1_true) ** 2)),
                         A2_rmse=np.sqrt(np.mean((est[:, 2] - A2_true) ** 2)), n_sim=n_sim))
out = pd.DataFrame(rows)
out.to_csv(os.path.join(RES, "WP2_simulation.csv"), index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30)
print(out[["product", "gas", "zone", "noise", "A1_true", "A1_new_bias", "A1_old_bias", "A2_bias", "A1_new_rmse", "A1_old_rmse", "A2_rmse"]].round(2).to_string(index=False))
