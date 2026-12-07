"""WP1a: TROPOMI CH4 processing manifest (read-only on data/).
Inputs: file names in data/S5P_CH4_HiR (+ _superseded), data/processed/TROPOMI_CH4_ghana.parquet (source_file, quality_pass, time).
Outputs: revision/results/WP1_manifest.csv, WP1_duplicates.csv, WP1_history_table.csv, WP1_printout.txt
"""
import os, re, glob
import pandas as pd
import pyarrow.parquet as pq

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
RAW = os.path.join(ROOT, "data", "S5P_CH4_HiR")
PQ = os.path.join(ROOT, "data", "processed", "TROPOMI_CH4_ghana.parquet")
RES = os.path.join(ROOT, "revision", "results")
os.makedirs(RES, exist_ok=True)
log = []
def p(s=""):
    print(s); log.append(str(s))

PAT = re.compile(r"^S5P_(?P<stream>[A-Z]{4})_L2__CH4____(?P<start>\d{8}T\d{6})_(?P<end>\d{8}T\d{6})_"
                 r"(?P<orbit>\d{5})_(?P<collection>\d{2})_(?P<proc>\d{6})_(?P<ptime>\d{8}T\d{6})\.nc$")
PRIO = {"RPRO": 0, "OFFL": 1, "NRTI": 2}

# ---- inputs (rule 3)
top = sorted(os.path.basename(f) for f in glob.glob(os.path.join(RAW, "*.nc")))
sup = sorted(os.path.basename(f) for f in glob.glob(os.path.join(RAW, "_superseded", "*.nc")))
p(f"INPUT data/S5P_CH4_HiR/*.nc (file names): {len(top):,} files;  data/S5P_CH4_HiR/_superseded/*.nc: {len(sup):,} files")
p("   (ghg_pipeline.process_folder globs '*.nc' non-recursively, so _superseded is NOT part of the analysis)")
pf = pq.ParquetFile(PQ)
p(f"INPUT {os.path.relpath(PQ, ROOT)} rows={pf.metadata.num_rows:,}")
for f in pf.schema_arrow: p(f"    {f.name:<16}{f.type}" + ("" if f.name in ("source_file", "quality_pass", "time") else "   (not used)"))
pqd = pd.read_parquet(PQ, columns=["source_file", "quality_pass", "time"])

# ---- parse
def parse(names, where):
    rows, bad = [], []
    for n in names:
        m = PAT.match(n)
        if not m: bad.append(n); continue
        d = m.groupdict()
        rows.append(dict(file=n, location=where, stream=d["stream"],
                         start=pd.to_datetime(d["start"], format="%Y%m%dT%H%M%S"),
                         end=pd.to_datetime(d["end"], format="%Y%m%dT%H%M%S"),
                         orbit=int(d["orbit"]), collection=d["collection"], processor_raw=d["proc"],
                         processor_version=".".join(d["proc"][i:i + 2] for i in (0, 2, 4)),
                         processing_time=pd.to_datetime(d["ptime"], format="%Y%m%dT%H%M%S")))
    return pd.DataFrame(rows), bad
M, bad1 = parse(top, "S5P_CH4_HiR")
S, bad2 = parse(sup, "_superseded")
p(f"Unparseable names: top-level {len(bad1)}, superseded {len(bad2)}  {bad1[:3]} {bad2[:3]}")

# ---- link to parquet
g = pqd.groupby("source_file")["quality_pass"].agg(n_retrieved_ghana="size", n_retained_ghana="sum")
inpq = set(g.index)
M = M.merge(g, left_on="file", right_index=True, how="left")
M[["n_retrieved_ghana", "n_retained_ghana"]] = M[["n_retrieved_ghana", "n_retained_ghana"]].fillna(0).astype(int)
M["in_parquet"] = M["file"].isin(inpq)
p(f"\nFiles in parquet source_file: {len(inpq):,}; of those on disk top-level: {len(inpq & set(top)):,}; "
  f"only in _superseded: {len(inpq & set(sup)):,}; on neither: {len(inpq - set(top) - set(sup)):,}")
p(f"Top-level files with 0 Ghana soundings (not in parquet): {int((~M['in_parquet']).sum()):,}")
p(f"Rows in parquet: {int(g['n_retrieved_ghana'].sum()):,}, retained: {int(g['n_retained_ghana'].sum()):,}")

# ---- step 1 summary
p("\n== 1. Manifest ==")
p(f"granule files used (top-level): {len(M):,}  (Table 1 says 3,545)")
p(M.groupby("stream").size().rename("files").to_string())
p(M.groupby(["stream", "processor_version"]).size().rename("files").to_string())
p(f"start date range: {M['start'].min()} .. {M['start'].max()}")

# ---- step 2 duplicates
ns = M.groupby("orbit")["stream"].nunique()
dup_orbits = ns[ns > 1].index.sort_values()
p(f"\n== 2. Orbits with >1 stream ==\norbits total: {M['orbit'].nunique():,};  in >1 stream: {len(dup_orbits)}")
p("combinations: " + M[M['orbit'].isin(dup_orbits)].groupby("orbit")["stream"].apply(lambda s: "+".join(sorted(set(s)))).value_counts().to_string().replace("\n", " | "))
# same orbit+stream with more than one version/processing time (true re-delivery) ?
same = M.groupby(["orbit", "stream"]).agg(nv=("processor_raw", "nunique"), npt=("processing_time", lambda s: s.dt.floor("D").nunique()))
p(f"orbit+stream cells with >1 processor version: {int((same['nv'] > 1).sum())}")
# same granule (same orbit & start time) present twice?
p(f"same (orbit,start) appearing more than once in top-level: {int(M.duplicated(['orbit', 'start']).sum())}")

M["priority"] = M["stream"].map(PRIO)
best = M.groupby("orbit")["priority"].transform("min")
M["kept_by_rule"] = M["priority"] == best
D = M[M["orbit"].isin(dup_orbits)].copy()
D = D.sort_values(["orbit", "priority", "start"])
dup_long = (D.groupby(["orbit", "stream"]).agg(
    n_files=("file", "size"), versions=("processor_version", lambda s: ";".join(sorted(set(s)))),
    first_start=("start", "min"), last_end=("end", "max"), processing_time_first=("processing_time", "min"),
    n_retrieved_ghana=("n_retrieved_ghana", "sum"), n_retained_ghana=("n_retained_ghana", "sum"),
    kept_by_rule=("kept_by_rule", "first"), files=("file", lambda s: " | ".join(s))).reset_index())
dup_long["rank"] = dup_long["stream"].map(PRIO)
dup_long = dup_long.sort_values(["orbit", "rank"]).drop(columns="rank")
dup_long.to_csv(os.path.join(RES, "WP1_duplicates.csv"), index=False)
p("\nFirst 20 duplicated orbits:")
for o in dup_orbits[:20]:
    sub = dup_long[dup_long["orbit"] == o]
    p(f"  orbit {o}: " + " ; ".join(f"{r.stream} v{r.versions} {r.first_start:%Y-%m-%d %H:%M} ({r.n_files} file(s), {r.n_retained_ghana} retained)"
                                     for r in sub.itertuples()))

# ---- step 3 rule
rem = M[~M["kept_by_rule"]]
p("\n== 3. Rule: keep best stream per orbit (RPRO>OFFL>NRTI) ==")
p(f"files removed: {len(rem):,}   files kept: {int(M['kept_by_rule'].sum()):,}  (all granules of the winning stream are kept, as extract_tropomi_scenes.py does)")
p(f"removed by stream: {rem.groupby('stream').size().to_dict()}")
p(f"removed files that have Ghana soundings in the parquet: {int(rem['in_parquet'].sum())}")
p(f"retrieved soundings in removed files: {int(rem['n_retrieved_ghana'].sum()):,}; retained (QC-passed): {int(rem['n_retained_ghana'].sum()):,}")
tot_ret = int(M["n_retained_ghana"].sum())
p(f"Table 1 retained = {tot_ret:,} (all files incl. removed ones) -> retained after rule = {tot_ret - int(rem['n_retained_ghana'].sum()):,}")
strict = M.sort_values(["orbit", "priority", "processing_time", "start"]).groupby("orbit").head(1)
p(f"[for reference] literal 'one FILE per orbit' would keep only {len(strict):,} files for {M['orbit'].nunique():,} orbits "
  f"(orbits normally hold several granules, so the rule is applied per orbit-stream)")
# overlap check: are removed files' time spans overlapping kept files' (true double counting)?
kept = M[M["kept_by_rule"]]
ov = 0
for r in rem.itertuples():
    k = kept[(kept["orbit"] == r.orbit)]
    if ((k["start"] < r.end) & (k["end"] > r.start)).any(): ov += 1
p(f"removed files whose time span overlaps a kept file of the same orbit: {ov} of {len(rem)}")

# ---- save manifest
cols = ["file", "location", "stream", "start", "end", "orbit", "collection", "processor_raw", "processor_version",
        "processing_time", "in_parquet", "n_retrieved_ghana", "n_retained_ghana", "kept_by_rule"]
man = pd.concat([M[cols], S.assign(in_parquet=S["file"].isin(inpq), n_retrieved_ghana=0, n_retained_ghana=0, kept_by_rule=pd.NA)[cols]],
                ignore_index=True)
man.to_csv(os.path.join(RES, "WP1_manifest.csv"), index=False)
p(f"\nWP1_manifest.csv: {len(man):,} rows ({len(M):,} analysis files + {len(S):,} _superseded files, flagged by `location`)")

# ---- step 4 history
M["quarter"] = M["start"].dt.to_period("Q").astype(str)
M["ret_kept"] = M["n_retained_ghana"].where(M["kept_by_rule"], 0)
M["file_kept"] = M["kept_by_rule"].astype(int)
H = (M.groupby(["quarter", "stream", "processor_version"])
     .agg(files=("file", "size"), retained_soundings=("n_retained_ghana", "sum"),
          retrieved_soundings=("n_retrieved_ghana", "sum"),
          files_kept_by_rule=("file_kept", "sum"), retained_kept_by_rule=("ret_kept", "sum")).reset_index())
H.to_csv(os.path.join(RES, "WP1_history_table.csv"), index=False)
p(f"\n== 4. Quarter x stream x version == ({len(H)} rows; period = quarter of granule start time, UTC)")
pd.set_option("display.width", 220); pd.set_option("display.max_rows", 500)
p(H.to_string(index=False))
p(f"\nchecks: files {H['files'].sum():,}; retained {H['retained_soundings'].sum():,}")
with open(os.path.join(RES, "WP1_printout.txt"), "w", encoding="utf-8") as fh:
    fh.write("\n".join(log) + "\n")
