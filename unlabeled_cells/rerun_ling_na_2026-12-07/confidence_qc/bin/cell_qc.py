#!/usr/bin/env python
"""Per-cell QC metrics and per-sample MAD distances for every cell that the classifiers scored (bin/sources.py).

Run: PYTHONNOUSERSITE=1 /home/rschwartz/anaconda3/envs/scanpyenv/bin/python bin/cell_qc.py --organism <org> [--workers 16]
Same rules as qc_mask_overlap/bin/mad_sweep.py (Supplementary Methods, author-unlabeled cells), applied to the raw counts of
each query sample's h5ad instead of the mex matrices: cells with zero counts are dropped; log1p total counts, log1p detected
genes and percent mitochondrial counts, with mitochondrial genes the chrM genes of the sc-annotation pipeline's
assets/mito_genes_{hs,mm}.tsv matched by Ensembl ID (var_names, version suffix removed; NaN when a sample has none). MAD
distances are computed over every cell of the sample (unscaled SciPy median_abs_deviation): |x - median| / MAD for the
log counts and log genes, (x - median) / MAD for percent mito (upper side only), and the pipeline's genes-vs-counts residual
(qc_utils.get_lm: log1p genes fit on log1p counts with np.polyfit, M = scaled MAD of the residuals, d_resid =
(|res| - median(res)) / M, so d_resid > 5 is the pipeline's counts_outlier band; as qc_mask_overlap/bin/mad_sweep.py);
combined = cutoff-normalized max, max(d_umi / 5, d_genes / 5, d_mito / 20, d_resid / 5) over the available distances
(Rachel 2026-12-09; d_combined > 1 is the pipeline's MAD mask at defaults; mito enters only where chrM genes exist).
For studies with author-unlabeled cells the h5ad holds every cell of the sample (native-ratio queries), so the distances
match Note 5; for the others every cell has an author label. Only cells present in a prediction table are written.
Writes results/<organism>/cell_qc/cell_qc.tsv.gz (study, sample_id, cell_id, author_unlabeled, total_counts, n_genes,
log1p_total_counts, log1p_n_genes, pct_mito, d_umi, d_genes, d_mito, d_resid, d_combined) and manifest.json.
"""
import argparse, datetime, hashlib, json, os, subprocess, sys
from concurrent.futures import ProcessPoolExecutor
import numpy as np, pandas as pd
from scipy.stats import median_abs_deviation

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sources import ORG, METHODS, MITO_FILES, pred_files, h5ad_dir  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ap = argparse.ArgumentParser()
ap.add_argument("--organism", required=True, choices=sorted(ORG))
ap.add_argument("--workers", type=int, default=16)
ap.add_argument("--outdir")
a = ap.parse_args()
OUT = a.outdir or f"{ROOT}/results/{a.organism}/cell_qc"
os.makedirs(OUT, exist_ok=True)
_mt = pd.concat([pd.read_csv(f, sep="\t", dtype=str) for f in MITO_FILES])
MITO_IDS = set(_mt["ensembl_id"])
CUT = {"d_umi": 5, "d_genes": 5, "d_mito": 20, "d_resid": 5}  # pipeline nmads; d_combined = max(d / cutoff)


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()


def mad_dist(v, upper_only=False):  # as qc_mask_overlap/bin/mad_sweep.py
    med, mad = np.median(v), median_abs_deviation(v)
    dev = v - med if upper_only else np.abs(v - med)
    if mad == 0:
        return np.where(dev > 0, np.inf, 0.0)
    return dev / mad


def resid_dist(x, y):  # as qc_mask_overlap/bin/mad_sweep.py resid_dist (pipeline get_lm, scale="normal")
    slope, intercept = np.polyfit(x, y, 1)
    res = y - (intercept + slope * x)
    med, M = np.median(res), median_abs_deviation(res, scale="normal")
    if M == 0:
        return np.where(np.abs(res) > med, np.inf, 0.0)
    return (np.abs(res) - med) / M


def one(job):
    study, p = job
    import anndata as ad
    x = ad.read_h5ad(p)
    X = x.X.tocsr()
    mt = pd.Series(x.var_names.astype(str)).str.replace(r"\.\d+$", "", regex=True).isin(MITO_IDS).values
    umi = np.asarray(X.sum(axis=1)).ravel(); genes = np.asarray((X > 0).sum(axis=1)).ravel()
    keep = umi > 0
    obs = x.obs.loc[keep]
    pm = 100 * np.asarray(X[:, mt].sum(axis=1)).ravel()[keep] / umi[keep] if mt.any() else np.full(keep.sum(), np.nan)
    unl = obs["author_unlabeled"].astype(str).values == "True" if "author_unlabeled" in obs else np.zeros(len(obs), bool)
    d = pd.DataFrame({"study": study, "sample_id": obs["sample_id"].astype(str).values, "cell_id": obs["cell_id"].astype(str).values,
                      "author_unlabeled": unl, "total_counts": umi[keep], "n_genes": genes[keep],
                      "log1p_total_counts": np.log1p(umi[keep]), "log1p_n_genes": np.log1p(genes[keep]), "pct_mito": pm})
    d["d_umi"], d["d_genes"] = mad_dist(d.log1p_total_counts.values), mad_dist(d.log1p_n_genes.values)
    d["d_mito"] = mad_dist(pm, upper_only=True) if mt.any() else np.nan
    d["d_resid"] = resid_dist(d.log1p_total_counts.values, d.log1p_n_genes.values)
    # 2026-12-09 (Rachel): cutoff-normalized max of the available distances (pipeline cutoffs 5, 5, 20, 5); mito enters
    # only for samples with chrM genes (CMC, GSE144136, GSE180928.1, Mathys-2023, Ling-2024 have none in Gemma).
    d["d_combined"] = pd.concat([d[k] / v for k, v in CUT.items()], axis=1).max(axis=1)
    return d, sha(p), sorted(x.var.loc[mt, "feature_name"].astype(str)), int((~keep).sum())


# queries (= h5ad basenames) and cells scored by any classifier in either run
need, queries, pred_inputs = set(), set(), []
o = ORG[a.organism]
for run, studies in (("deployed", o["studies"]), ("unlabeled", o["unlabeled_studies"])):
    for m in METHODS:
        for s in studies:
            for f in pred_files(a.organism, run, m, s):
                q = f.split("/")[-3]
                queries.add((s, q))
                t = pd.read_csv(f, sep="\t", usecols=["sample_id", "cell_id"], dtype=str)
                need |= set(zip(t.sample_id, t.cell_id))
jobs = sorted((s, f"{h5ad_dir(a.organism, s)}/{q}.h5ad") for s, q in queries)
missing = [p for _, p in jobs if not os.path.exists(p)]
jobs = [j for j in jobs if os.path.exists(j[1])]
print(f"{len(jobs)} h5ads, {len(missing)} missing, {len(need)} scored cells", flush=True)
frames, man_in, genes_by_study, zero = [], {}, {}, 0
with ProcessPoolExecutor(a.workers) as ex:
    for i, ((s, p), (d, h, g, z)) in enumerate(zip(jobs, ex.map(one, jobs))):
        frames.append(d[[(si, ci) in need for si, ci in zip(d.sample_id, d.cell_id)]])
        man_in[p] = h; zero += z
        genes_by_study.setdefault(s, set()).update(g)
        if i % 50 == 0: print(i, s, flush=True)
c = pd.concat(frames, ignore_index=True)
c.to_csv(f"{OUT}/cell_qc.tsv.gz", sep="\t", index=False, float_format="%.6g", compression="gzip")
found = set(zip(c.sample_id, c.cell_id))
git = lambda *x: subprocess.run(["git", "-C", ROOT, *x], capture_output=True, text=True).stdout.strip()
json.dump({"timestamp": datetime.datetime.now().isoformat(timespec="seconds"), "git_commit": git("rev-parse", "HEAD"),
           "script_uncommitted_changes": bool(git("status", "--porcelain", "--", os.path.abspath(__file__))),
           "data_version": {"organism": a.organism, "deployed": o["deployed"], "unlabeled": o["unlabeled"],
                            "h5ad_native": o["h5ad_native"], "h5ad_query": o["h5ad_query"]},
           "mito_rule": "Ensembl ID, every chrM gene of assets/mito_genes_{hs,mm}.tsv present in the sample",
           "mito_genes_found_by_study": {k: sorted(v) for k, v in genes_by_study.items()},
           "n_h5ad": len(jobs), "missing_h5ad": missing, "zero_count_cells_dropped": zero,
           "scored_cells": len(need), "scored_cells_without_qc": len(need - found),
           "output_sha256": {"cell_qc.tsv.gz": sha(f"{OUT}/cell_qc.tsv.gz")},
           "inputs": {**{f: sha(f) for f in MITO_FILES}, **man_in}}, open(f"{OUT}/manifest.json", "w"), indent=1)
print(f"wrote {len(c)} cells; {len(need - found)} scored cells without QC", flush=True)
