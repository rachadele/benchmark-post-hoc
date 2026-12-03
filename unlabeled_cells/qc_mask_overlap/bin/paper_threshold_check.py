#!/usr/bin/env python
"""Which of each paper's own QC thresholds do author-unlabeled cells fail, compared with labeled cells?

Run: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python bin/paper_threshold_check.py --organism <org> [--workers 16]
Thresholds: assets/paper_qc_thresholds.tsv (bin/curate_paper_thresholds.py; PDF page + quote per row). Rows with
computable == yes are evaluated on the raw Gemma mex matrices: genes = nonzero features, umi = total counts,
mito = 100 * counts of every chrM gene in the pipeline's assets/mito_genes_{hs,mm}.tsv present in the sample (by
Ensembl ID) / umi (NA for zero-count barcodes, which then pass the mito rule). Relative rules (mean +/- k SD,
IQR k, top %) use all barcodes of the sample. "any" = fails at least one computable paper threshold.
Doublets: no paper's own doublet calls are in Gemma, and the Gemma h5ads carry no doublet columns. Where
results/<org>/qc_counts/<study>_cell_flags.tsv.gz exists, the sc-annotation pipeline's Scrublet call
(predicted_doublet) is reported as "pipeline_scrublet" for context; it is not the authors' method and not in "any".
Labeled = (sample, barcode) in the author CTA with a non-empty, non-unknown label (label_coverage.py rule).
Samples with an empty matrix or no author labels are skipped (as in threshold_sweep.py).
Per sample: fraction of unlabeled and of labeled barcodes failing each threshold. Per study: mean (and median, min,
max) over samples that have cells of that kind. Cells are never pooled across samples or studies.
Verdict per study: the threshold with the largest gap (mean unlabeled fail - mean labeled fail); if no gap reaches
GAP_MIN, "none explain it".
Writes results/<org>/paper_thresholds/: fail_per_sample.tsv, fail_by_study.tsv, verdict.tsv, uncomputable.tsv,
manifest.json (sha256 of inputs and outputs, data_version, ingest timestamps).
"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2] / "lib"))
import paths  # noqa: E402  path roots: config/paths.env
import argparse, glob, os, json, hashlib, datetime, subprocess
from multiprocessing import Pool
import numpy as np, pandas as pd, scipy.io
from studies import ORGANISMS

GAP_MIN = 0.10
UNANNOT = {"", "na", "nan", "none", "unknown", "unassigned", "unlabeled", "unlabelled", "not annotated"}
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PIPE = paths.SC_PIPELINE_DIR
ap = argparse.ArgumentParser()
ap.add_argument("--organism", required=True, choices=sorted(ORGANISMS))
ap.add_argument("--thresholds", default=f"{ROOT}/assets/paper_qc_thresholds.tsv")
ap.add_argument("--workers", type=int, default=16)
ap.add_argument("--outdir")
args = ap.parse_args()
G = ORGANISMS[args.organism]["gemma_dir"]
OUT = args.outdir or f"{ROOT}/results/{args.organism}/paper_thresholds"
os.makedirs(OUT, exist_ok=True)
MITO = f"{PIPE}/assets/mito_genes_{'hs' if args.organism == 'homo_sapiens' else 'mm'}.tsv"
MITO_IDS = set(pd.read_csv(MITO, sep="\t", dtype=str)["ensembl_id"])


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()


mtime = lambda p: datetime.datetime.fromtimestamp(os.path.getmtime(p)).isoformat(timespec="seconds")
T = pd.read_csv(args.thresholds, sep="\t", dtype=str, keep_default_na=False)
T = T[T["organism"] == args.organism].reset_index(drop=True)
T["tid"] = T["metric"] + ":" + T["op"] + ":" + T["value"]
comp = T[T["computable"] == "yes"]
STUDIES = sorted(set(comp["study"]) | {s for s in T["study"] if os.path.exists(f"{ROOT}/results/{args.organism}/qc_counts/{s}_cell_flags.tsv.gz")})


def fails(op, v, x):
    v = float(v) if v != "" else None
    with np.errstate(invalid="ignore"):
        if op == "lt": return x < v
        if op == "le": return x <= v
        if op == "gt": return x > v
        if op == "ge": return x >= v
        if op == "lt_mean_minus_k_sd": return x < np.nanmean(x) - v * np.nanstd(x)
        if op == "gt_mean_plus_k_sd": return x > np.nanmean(x) + v * np.nanstd(x)
        if op == "iqr_outlier":
            q1, q3 = np.nanpercentile(x, [25, 75]); return (x < q1 - v * (q3 - q1)) | (x > q3 + v * (q3 - q1))
        if op == "gt_top_pct": return x > np.nanpercentile(x, 100 - v)
    raise ValueError(op)


def one_sample(job):
    s, d, labset, rules, dbl = job
    sid = os.path.basename(d.rstrip("/")).split("_")[0]
    files = {f: d + f for f in ("matrix.mtx.gz", "barcodes.tsv.gz", "features.tsv.gz")}
    X = scipy.io.mmread(files["matrix.mtx.gz"]).tocsc()
    if X.nnz == 0: return {"skip": f"{s}/{sid}: empty matrix"}
    bc = pd.read_csv(files["barcodes.tsv.gz"], header=None)[0].astype(str)
    lab = bc.isin(labset).values
    if not lab.any(): return {"skip": f"{s}/{sid}: no author labels"}
    fid = pd.read_csv(files["features.tsv.gz"], header=None, sep="\t")[1].astype(str)
    mt = fid.isin(MITO_IDS).values
    umi = np.asarray(X.sum(0)).ravel().astype(float); genes = np.diff(X.indptr).astype(float)
    with np.errstate(invalid="ignore", divide="ignore"):
        mito = np.where(umi > 0, 100 * np.asarray(X[mt].sum(0)).ravel() / umi, np.nan) if mt.any() else np.full(len(bc), np.nan)
    vals = {"genes": genes, "umi": umi, "mito": mito}
    flags = {}
    for tid, met, op, v in rules:
        f = fails(op, v, vals[met]); flags[tid] = np.nan_to_num(f, nan=0).astype(bool)
    if rules: flags["any"] = np.any(np.vstack(list(flags.values())), axis=0)
    if dbl is not None:
        flags["pipeline_scrublet"] = bc.map(dbl).fillna(False).astype(bool).values
    rows = []
    nl, nu = int(lab.sum()), int((~lab).sum())
    for tid, f in flags.items():
        rows.append({"study": s, "sample_id": sid, "threshold": tid, "n_labeled": nl, "n_unlabeled": nu,
                     "labeled_fail": int((f & lab).sum()), "unlabeled_fail": int((f & ~lab).sum()),
                     "frac_labeled_fail": (f & lab).sum() / nl, "frac_unlabeled_fail": (f & ~lab).sum() / nu if nu else np.nan})
    return {"rows": rows, "files": {p: sha(p) for p in files.values()}, "mtimes": [mtime(p) for p in files.values()],
            "mito_genes": int(mt.sum())}


inputs = {args.thresholds: sha(args.thresholds), MITO: sha(MITO)}
jobs, ingest = [], {}
for s in STUDIES:
    cta = f"{G}/cell_type_assignments/{s}.celltypes.tsv"; inputs[cta] = sha(cta)
    a = pd.read_csv(cta, sep="\t", dtype=str, keep_default_na=False, usecols=["sample_id", "cell_id", "cell_type"])
    a = a[~a["cell_type"].str.strip().str.lower().isin(UNANNOT)]
    labs = a.groupby("sample_id")["cell_id"].apply(set).to_dict()
    r = comp[comp["study"] == s]
    rules = list(zip(r["tid"], r["metric"], r["op"], r["value"]))
    qf = f"{ROOT}/results/{args.organism}/qc_counts/{s}_cell_flags.tsv.gz"
    dbl = None
    if os.path.exists(qf):
        inputs[qf] = sha(qf)
        q = pd.read_csv(qf, sep="\t", dtype={"sample_id": str, "cell_id": str}, usecols=["sample_id", "cell_id", "predicted_doublet"])
        q = q.drop_duplicates(["sample_id", "cell_id"])
        dbl = {k: dict(zip(g["cell_id"], g["predicted_doublet"].astype(bool))) for k, g in q.groupby("sample_id")}
    ingest[s] = {"cta_mtime": mtime(cta)}
    for d in sorted(glob.glob(f"{G}/mex/{s}/*/")):
        sid = os.path.basename(d.rstrip("/")).split("_")[0]
        jobs.append((s, d, labs.get(sid, set()), rules, None if dbl is None else dbl.get(sid, {})))
    print(s, "queued", flush=True)

rows, skipped, mito_n = [], [], {}
with Pool(args.workers) as pool:
    for res, job in zip(pool.imap(one_sample, jobs), jobs):
        if "skip" in res: skipped.append(res["skip"]); continue
        rows += res["rows"]; inputs.update(res["files"])
        s = job[0]
        ingest[s]["mex_mtime_min"] = min([ingest[s].get("mex_mtime_min", "9999")] + res["mtimes"])
        ingest[s]["mex_mtime_max"] = max([ingest[s].get("mex_mtime_max", "0000")] + res["mtimes"])
        mito_n.setdefault(s, set()).add(res["mito_genes"])
ps = pd.DataFrame(rows)
f1 = f"{OUT}/fail_per_sample.tsv"; ps.to_csv(f1, sep="\t", index=False)
agg = {}
for k in ("frac_unlabeled_fail", "frac_labeled_fail"):
    for fn in ("mean", "median", "min", "max"): agg[f"{k}_{fn}"] = (k, fn)
st = ps.groupby(["study", "threshold"], sort=False).agg(samples=("sample_id", "size"),
        samples_with_unlabeled=("n_unlabeled", lambda x: int((x > 0).sum())), **agg).reset_index()
st["gap_mean"] = st["frac_unlabeled_fail_mean"] - st["frac_labeled_fail_mean"]
f2 = f"{OUT}/fail_by_study.tsv"; st.to_csv(f2, sep="\t", index=False)

pct = lambda x: f"{100 * x:.0f}%"
ver = []
for s in STUDIES:
    t = st[(st["study"] == s) & (st["threshold"] != "any")]
    paper_t = t[t["threshold"] != "pipeline_scrublet"]
    a = st[(st["study"] == s) & (st["threshold"] == "any")]
    if t["frac_unlabeled_fail_mean"].isna().all():
        line = "no unlabeled cells on disk"
    elif paper_t.empty:
        line = "no computable paper threshold"
    else:
        b = paper_t.sort_values("gap_mean", ascending=False).iloc[0]
        txt = f"{b['threshold']} (unlabeled {pct(b['frac_unlabeled_fail_mean'])} vs labeled {pct(b['frac_labeled_fail_mean'])})"
        line = txt if b["gap_mean"] >= GAP_MIN else f"none explain it (largest gap: {txt})"
        if not a.empty:
            line += f"; any paper threshold: unlabeled {pct(a['frac_unlabeled_fail_mean'].iloc[0])} vs labeled {pct(a['frac_labeled_fail_mean'].iloc[0])}"
    sc = t[t["threshold"] == "pipeline_scrublet"]
    if not sc.empty and not np.isnan(sc["frac_unlabeled_fail_mean"].iloc[0]):
        line += f"; pipeline Scrublet (not the authors' method): unlabeled {pct(sc['frac_unlabeled_fail_mean'].iloc[0])} vs labeled {pct(sc['frac_labeled_fail_mean'].iloc[0])}"
    ver.append({"study": s, "verdict": line})
f3 = f"{OUT}/verdict.tsv"; pd.DataFrame(ver).to_csv(f3, sep="\t", index=False)
unc = T[T["computable"] != "yes"][["study", "metric", "page", "quote", "computable", "note"]]
f4 = f"{OUT}/uncomputable.tsv"; unc.to_csv(f4, sep="\t", index=False)
git = lambda *a: subprocess.run(["git", "-C", ROOT, *a], capture_output=True, text=True).stdout.strip()
json.dump({"timestamp": datetime.datetime.now().isoformat(timespec="seconds"), "script": os.path.abspath(__file__),
           "git_commit": git("rev-parse", "HEAD"),
           "script_uncommitted_changes": bool(git("status", "--porcelain", "--", os.path.abspath(__file__))),
           "data_version": os.path.basename(G), "gap_min": GAP_MIN, "skipped_samples": skipped,
           "mito_genes_present_per_sample_by_study": {k: sorted(v) for k, v in mito_n.items()},
           "ingest_timestamps": ingest, "inputs": inputs,
           "outputs": {f: sha(f) for f in (f1, f2, f3, f4)}},
          open(f"{OUT}/manifest.json", "w"), indent=1)
print(pd.DataFrame(ver).to_string(index=False))
