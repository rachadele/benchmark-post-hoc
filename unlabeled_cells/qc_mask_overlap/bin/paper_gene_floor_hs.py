#!/usr/bin/env python
"""Human paper gene-floor check: what fraction of author-unlabeled (and labeled) barcodes fall below each paper's
own minimum-gene QC threshold? Human counterpart of the gene_floor rule in threshold_sweep.py, evaluated at the
paper's floor instead of a grid.

Run: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python bin/paper_gene_floor_hs.py
Floors come from assets/paper_reported_counts_hs.tsv (gene_floor_rule: lt = genes < floor, le = genes <= floor,
mean_minus_1sd = genes < per-sample mean - 1 SD of detected genes over all barcodes on disk, the Garza 2023 rule).
Studies with no stated floor, or only a relative IQR rule (Mathys-2023), are skipped.
Genes per barcode = nonzero features in the Gemma matrix, as in threshold_sweep.py. Labeled = (sample, barcode) in
the author CTA with a non-empty, non-unknown label (label_coverage.py rule). Empty matrices are skipped.
Per sample, then per study: mean, median, min and max of the per-sample fractions over samples that have cells
of that kind. Cells are never pooled across studies.
Writes results/homo_sapiens/threshold_sweep/paper_gene_floor_per_sample.tsv, paper_gene_floor_by_study.tsv and
paper_gene_floor_manifest.json (new names; the existing threshold_sweep outputs are left untouched).
"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2] / "lib"))
import paths  # noqa: E402  path roots: config/paths.env
import argparse, glob, os, json, hashlib, datetime, subprocess
import numpy as np, pandas as pd, scipy.io

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
G = f"{paths.WORKSPACE}/get_gemma_data.nf/all_homo_sapiens_samples"
UNANNOT = {"", "na", "nan", "none", "unknown", "unassigned", "unlabeled", "unlabelled", "not annotated"}
ap = argparse.ArgumentParser()
ap.add_argument("--outdir", default=f"{ROOT}/results/homo_sapiens/threshold_sweep")
ap.add_argument("--paper", default=f"{ROOT}/assets/paper_reported_counts_hs.tsv")
args = ap.parse_args()
os.makedirs(args.outdir, exist_ok=True)

def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()

mtime = lambda p: datetime.datetime.fromtimestamp(os.path.getmtime(p)).isoformat(timespec="seconds")
paper = pd.read_csv(args.paper, sep="\t", dtype=str, keep_default_na=False)
paper = paper[paper["gene_floor_rule"].isin(["lt", "le", "mean_minus_1sd"])]
inputs, ingest, skipped, rows = {args.paper: sha(args.paper)}, {}, [], []
for _, p in paper.iterrows():
    s, rule = p["study"], p["gene_floor_rule"]
    cta = f"{G}/cell_type_assignments/{s}.celltypes.tsv"; inputs[cta] = sha(cta)
    a = pd.read_csv(cta, sep="\t", dtype=str, keep_default_na=False, usecols=["sample_id", "cell_id", "cell_type"])
    a = a[~a["cell_type"].str.strip().str.lower().isin(UNANNOT)]
    lab_ids = a.groupby("sample_id")["cell_id"].apply(set).to_dict()
    mt = []
    for d in sorted(glob.glob(f"{G}/mex/{s}/*/")):
        sid = os.path.basename(d.rstrip("/")).split("_")[0]
        mp, bp = f"{d}matrix.mtx.gz", f"{d}barcodes.tsv.gz"
        X = scipy.io.mmread(mp).tocsc()
        if X.nnz == 0:
            skipped.append(f"{s}/{sid}: empty matrix"); continue
        for f in (mp, bp): inputs[f] = sha(f); mt.append(mtime(f))
        bc = pd.read_csv(bp, header=None)[0].astype(str)
        lab = bc.isin(lab_ids.get(sid, set())).values
        genes = np.diff(X.indptr)
        if rule == "lt": floor = float(p["min_genes"]); below = genes < floor
        elif rule == "le": floor = float(p["min_genes"]); below = genes <= floor
        else: floor = genes.mean() - genes.std(); below = genes < floor
        nl, nu = int(lab.sum()), int((~lab).sum())
        rows.append({"study": s, "sample_id": sid, "rule": rule, "floor": round(floor, 1), "n_barcodes": len(bc),
                     "n_labeled": nl, "n_unlabeled": nu, "unlabeled_below": int((below & ~lab).sum()),
                     "labeled_below": int((below & lab).sum()),
                     "frac_unlabeled_below": (below & ~lab).sum() / nu if nu else np.nan,
                     "frac_labeled_below": (below & lab).sum() / nl if nl else np.nan,
                     "median_genes_unlabeled": float(np.median(genes[~lab])) if nu else np.nan,
                     "median_genes_labeled": float(np.median(genes[lab])) if nl else np.nan})
    ingest[s] = {"cta_mtime": mtime(cta), "mex_mtime_min": min(mt), "mex_mtime_max": max(mt)}
    print(s, "done", flush=True)

ps = pd.DataFrame(rows)
f1 = f"{args.outdir}/paper_gene_floor_per_sample.tsv"; ps.to_csv(f1, sep="\t", index=False)
agg = {}
for k in ("frac_unlabeled_below", "frac_labeled_below"):
    agg.update({f"{k}_mean": (k, "mean"), f"{k}_median": (k, "median"), f"{k}_min": (k, "min"), f"{k}_max": (k, "max")})
st = ps.groupby(["study", "rule"], sort=False).agg(
    floor=("floor", lambda x: x.iloc[0] if x.nunique() == 1 else f"{x.min()}-{x.max()} (per sample)"),
    samples=("sample_id", "size"), samples_with_unlabeled=("n_unlabeled", lambda x: int((x > 0).sum())),
    n_labeled=("n_labeled", "sum"), n_unlabeled=("n_unlabeled", "sum"), **agg).reset_index()
f2 = f"{args.outdir}/paper_gene_floor_by_study.tsv"; st.to_csv(f2, sep="\t", index=False)
git = lambda *a: subprocess.run(["git", "-C", ROOT, *a], capture_output=True, text=True).stdout.strip()
json.dump({"timestamp": datetime.datetime.now().isoformat(timespec="seconds"), "script": os.path.abspath(__file__),
           "git_commit": git("rev-parse", "HEAD"),
           "script_uncommitted_changes": bool(git("status", "--porcelain", "--", os.path.abspath(__file__))),
           "data_version": os.path.basename(G), "skipped_samples": skipped, "ingest_timestamps": ingest,
           "inputs": inputs, "outputs": {f1: sha(f1), f2: sha(f2)}},
          open(f"{args.outdir}/paper_gene_floor_manifest.json", "w"), indent=1)
print(st.round(4).to_string(index=False))
