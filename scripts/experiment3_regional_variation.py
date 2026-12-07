"""
experiment3_regional_variation.py

Experiment 3: does mean/dispersion of QC-passed concentration values differ
across Ghana's 16 GADM level-1 (admin-1) regions -- the administrative unit
policy actually operates at -- and is that difference statistically real?

Method:
  1. Assign every QC-passed sounding to one of 16 admin-1 regions via exact
     point-in-polygon test against data/gadm41_GHA_shp/gadm41_GHA_1.shp
     (vectorized with shapely.vectorized.contains for speed on TROPOMI's
     ~860k points).
  2. Per product-gas combination (NOT pooled across instruments -- see
     experiments.md for why), compute per-region n, mean, median, std, IQR.
  3. Test for a regional difference in location with Kruskal-Wallis
     (non-parametric one-way test across the 16 regions) and in dispersion
     with Levene's test (center='median', i.e. Brown-Forsythe), for the
     three well-powered product-gas combinations only (TROPOMI CH4,
     OCO-2 CO2, OCO-3 CO2). GOSAT and GOSAT-2 get descriptive stats only --
     with ~123-282 soundings spread over 16 regions, most regions have
     single-digit or zero counts and a formal test there would be noise
     dressed up as a result.
  4. Where Kruskal-Wallis is significant, run pairwise Mann-Whitney U across
     all region pairs with Benjamini-Hochberg FDR correction (a standard,
     more conservative-in-practice substitute for Dunn's test -- no
     additional dependency required), and report only the significant pairs.
  5. Report each region's Harmattan/wet-season sounding mix alongside the
     main result, because Experiment 2 already showed retention covaries
     with season, and Ghana's regions run roughly north-south along the
     same climate gradient -- a regional difference here could be real
     spatial atmospheric variation, or it could be which season a region
     happened to be sampled in more. Both are reported so this confound
     isn't hidden.

Outputs:
  - Printed per-region descriptive tables
  - Printed test results (Kruskal-Wallis, Levene's, significant post-hoc pairs)
  - figures/fig4_regional_variation.png + .svg (box + strip plots)
"""

import os
import sys
import glob
import itertools
import pandas as pd
import numpy as np
import shapefile
from shapely.geometry import shape
import shapely
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.dirname(HERE)
DATA_DIR = os.path.join(ROOT_DIR, "data", "processed")
REGIONS_SHP = os.path.join(ROOT_DIR, "data", "gadm41_GHA_shp", "gadm41_GHA_1.shp")

sys.path.insert(0, ROOT_DIR)
from figstyle import apply_style, save_figure  # noqa: E402

from experiment2_seasonal_retention import season_of  # noqa: E402  (shares season definition with Experiment 2)

WELL_POWERED = {("TROPOMI", "CH4"), ("OCO-2", "CO2"), ("OCO-3", "CO2")}
MIN_N_FOR_TEST = 5  # per-region minimum to include a region in the formal tests
FDR_ALPHA = 0.05


def load_ghana_regions():
    """Read the 16 GADM v4.1 level-1 (admin-1) region polygons."""
    sf = shapefile.Reader(REGIONS_SHP)
    regions = []
    for sr in sf.shapeRecords():
        name = sr.record.as_dict()["NAME_1"]
        geom = shape(sr.shape.__geo_interface__)
        regions.append((name, geom))
    return regions


def assign_region(df: pd.DataFrame, regions) -> pd.DataFrame:
    """Tag every row with its admin-1 region via exact point-in-polygon test.
    Reports (does not silently drop) points matching zero or >1 regions."""
    df = df.copy()
    lon = df["lon"].to_numpy(dtype="float64")
    lat = df["lat"].to_numpy(dtype="float64")
    match_matrix = np.zeros((len(df), len(regions)), dtype=bool)
    for i, (name, geom) in enumerate(regions):
        match_matrix[:, i] = shapely.contains_xy(geom, lon, lat)

    n_matches = match_matrix.sum(axis=1)
    n_zero = int((n_matches == 0).sum())
    n_multi = int((n_matches > 1).sum())
    if n_zero:
        print(f"  [WARN] {n_zero} soundings matched 0 regions (likely exactly on a "
              f"shared border vertex) -- left unassigned.")
    if n_multi:
        print(f"  [WARN] {n_multi} soundings matched >1 region (polygon edge overlap) "
              f"-- assigned to the first match found.")

    region_names = np.array([name for name, _ in regions] + [None])
    first_match_idx = np.where(n_matches > 0, match_matrix.argmax(axis=1), len(regions))
    df["region"] = region_names[first_match_idx]
    return df


def descriptive_table(df_pass: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for region, g in df_pass.groupby("region", observed=True):
        v = g["value"].to_numpy()
        season_frac_harmattan = (g["season"] == "Harmattan").mean()
        rows.append({
            "region": region,
            "n": len(v),
            "mean": np.mean(v),
            "median": np.median(v),
            "std": np.std(v, ddof=1) if len(v) > 1 else np.nan,
            "iqr": np.subtract(*np.percentile(v, [75, 25])),
            "min": np.min(v),
            "max": np.max(v),
            "pct_harmattan": season_frac_harmattan * 100.0,
        })
    return pd.DataFrame(rows).sort_values("region").reset_index(drop=True)


def run_tests(df_pass: pd.DataFrame, min_n=MIN_N_FOR_TEST):
    groups = {r: g["value"].to_numpy() for r, g in df_pass.groupby("region", observed=True)}
    usable = {r: v for r, v in groups.items() if len(v) >= min_n}
    dropped = sorted(set(groups) - set(usable))
    if dropped:
        print(f"  Excluded from testing (n < {min_n}): {dropped}")
    if len(usable) < 2:
        print("  Not enough regions with sufficient n to test.")
        return None

    names = sorted(usable)
    arrays = [usable[n] for n in names]
    h_stat, p_kw = stats.kruskal(*arrays)
    k = len(arrays)
    n_total = sum(len(a) for a in arrays)
    epsilon_sq = (h_stat - k + 1) / (n_total - k) if n_total > k else np.nan

    lev_stat, p_lev = stats.levene(*arrays, center="median")

    print(f"\n  Kruskal-Wallis across {k} regions (n={n_total}): "
          f"H={h_stat:.2f}, p={p_kw:.4g}, epsilon^2={epsilon_sq:.4f}")
    print(f"  Levene's test (dispersion, median-centered): "
          f"W={lev_stat:.2f}, p={p_lev:.4g}")

    posthoc_pairs = []
    if p_kw < FDR_ALPHA:
        pair_pvals = []
        for a, b in itertools.combinations(names, 2):
            _, p = stats.mannwhitneyu(usable[a], usable[b], alternative="two-sided")
            pair_pvals.append((a, b, p))
        # Benjamini-Hochberg FDR correction
        m = len(pair_pvals)
        order = sorted(range(m), key=lambda i: pair_pvals[i][2])
        sorted_p = [pair_pvals[i][2] for i in order]
        bh_thresh = [(i + 1) / m * FDR_ALPHA for i in range(m)]
        below = [i for i in range(m) if sorted_p[i] <= bh_thresh[i]]
        cutoff_rank = max(below) if below else -1
        for rank, i in enumerate(order):
            a, b, p = pair_pvals[i]
            significant = rank <= cutoff_rank
            if significant:
                posthoc_pairs.append((a, b, p))
        posthoc_pairs.sort(key=lambda x: x[2])
        print(f"  Post-hoc (Mann-Whitney U, BH-FDR q<{FDR_ALPHA}): "
              f"{len(posthoc_pairs)}/{m} region pairs significant")
        for a, b, p in posthoc_pairs[:15]:
            print(f"    {a} vs {b}: p={p:.4g}")
        if len(posthoc_pairs) > 15:
            print(f"    ... and {len(posthoc_pairs) - 15} more")

    return {
        "h_stat": h_stat, "p_kw": p_kw, "epsilon_sq": epsilon_sq,
        "lev_stat": lev_stat, "p_lev": p_lev,
        "posthoc_pairs": posthoc_pairs, "n_regions_tested": k,
    }


def plot_regional(df_pass: pd.DataFrame, product: str, gas: str, unit: str, ax):
    order = (
        df_pass.groupby("region", observed=True)["value"]
        .median().sort_values().index.tolist()
    )
    data = [df_pass[df_pass["region"] == r]["value"].to_numpy() for r in order]
    counts = [len(d) for d in data]

    bp = ax.boxplot(data, orientation="horizontal", positions=range(len(order)), widths=0.6,
                     showfliers=False, patch_artist=True,
                     boxprops=dict(facecolor="#D6E4F0", edgecolor="#1B4F72", linewidth=0.8),
                     medianprops=dict(color="#C0392B", linewidth=1.4),
                     whiskerprops=dict(color="#1B4F72", linewidth=0.8),
                     capprops=dict(color="#1B4F72", linewidth=0.8))
    # Strip overlay is a visual aid, not the statistical evidence (which uses
    # the full arrays via descriptive_table/run_tests) -- cap points drawn per
    # region so dense regions (tens of thousands of soundings) don't collapse
    # into a solid block that hides the boxplot underneath.
    rng = np.random.default_rng(0)
    max_points = 300
    for i, d in enumerate(data):
        if len(d) == 0:
            continue
        d_display = d if len(d) <= max_points else rng.choice(d, size=max_points, replace=False)
        jitter = rng.uniform(-0.18, 0.18, size=len(d_display))
        ax.scatter(d_display, np.full(len(d_display), i) + jitter, s=4, color="#2E5395", alpha=0.35, zorder=3)

    labels = [f"{r} (n={c})" for r, c in zip(order, counts)]
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels(labels, fontsize=8.5)
    ax.set_xlabel(f"{gas} ({unit})", fontsize=10)
    ax.set_title(f"{product} {gas}", loc="left", fontsize=10.5, fontweight="bold", pad=6)
    ax.grid(axis="x")


if __name__ == "__main__":
    apply_style()

    regions = load_ghana_regions()
    print(f"Loaded {len(regions)} admin-1 regions from {REGIONS_SHP}")

    combos = [
        ("TROPOMI", "CH4", "ppb"), ("OCO-2", "CO2", "ppm"), ("OCO-3", "CO2", "ppm"),
        ("GOSAT", "CO2", "ppm"), ("GOSAT", "CH4", "ppb"),
        ("GOSAT-2", "CO2", "ppm"), ("GOSAT-2", "CH4", "ppb"),
    ]
    all_results = {}
    all_desc = {}
    well_powered_frames = {}

    for product, gas, unit in combos:
        fpath = os.path.join(DATA_DIR, f"{product}_{gas}_ghana.parquet")
        if not os.path.exists(fpath):
            continue
        print(f"\n=== {product} {gas} ===")
        df = pd.read_parquet(fpath)
        df_pass = df[df["quality_pass"]].copy()
        df_pass = assign_region(df_pass, regions)
        df_pass["season"] = pd.to_datetime(df_pass["time"]).dt.month.map(season_of)
        df_pass = df_pass.dropna(subset=["region"])

        desc = descriptive_table(df_pass)
        all_desc[(product, gas)] = desc
        print(desc.to_string(index=False, float_format=lambda x: f"{x:.2f}"))

        if (product, gas) in WELL_POWERED:
            all_results[(product, gas)] = run_tests(df_pass)
            well_powered_frames[(product, gas)] = (df_pass, unit)
        else:
            print(f"  (descriptive only -- {product} {gas} is too sparse for formal "
                  f"regional significance testing; see caveats)")

    # Figure: box/strip plots for the three well-powered combinations
    fig, axes = plt.subplots(1, 3, figsize=(16, 6.5), dpi=300)
    for ax, key in zip(axes, [("TROPOMI", "CH4"), ("OCO-2", "CO2"), ("OCO-3", "CO2")]):
        df_pass, unit = well_powered_frames[key]
        plot_regional(df_pass, key[0], key[1], unit, ax)

    fig.tight_layout()
    save_figure(fig, "fig4_regional_variation")
