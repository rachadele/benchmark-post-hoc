#!/usr/bin/env python
"""Per-cell QC of author-unlabeled vs labeled cells in the native-ratio query h5ads (every cell Gemma has per sample).

Run: part of main.nf; standalone: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python bin/qc_distribution.py
  --organism <org> --h5ad <dir of <study>/<query>.h5ad> --studies <studies with unlabeled cells>
For each cell: total UMI counts, detected genes (counts > 0) and percent of counts from mitochondrially encoded genes.
Gemma names these without the MT- prefix (COX1, ND4), so they are picked by Ensembl ID (var_names): every chrM gene in the
sc-annotation pipeline's assets/mito_genes_{hs,mm}.tsv (SC_PIPELINE_DIR; PR #57 branch until it merges) present in the file.
Gemma carries the 13 protein-coding genes for most studies but only mt-Rnr1/2 for GSE247339.1/.2; the genes found per study
are in the manifest, and pooling % mito across studies mixes these gene sets. Files with no listed gene get NaN. Writes qc_per_cell.tsv.gz (study, query, cell_id, author_unlabeled, total_counts,
n_genes, pct_mito), qc_distribution_summary.tsv (per study and pooled: cells and the 10th, 25th, 50th, 75th and 90th
percentiles of each measure per group) and manifest.json to --outdir.
"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2] / "lib"))
import paths  # noqa: E402  path roots: config/paths.env
import argparse, datetime, glob, hashlib, json, os, subprocess
from concurrent.futures import ProcessPoolExecutor
import numpy as np, pandas as pd

PIPE = paths.SC_PIPELINE_DIR
MITO_FILES = [f"{PIPE}/assets/mito_genes_{o}.tsv" for o in ("hs", "mm")]
_mt = pd.concat([pd.read_csv(f, sep="\t", dtype=str) for f in MITO_FILES])
MITO_IDS = set(_mt["ensembl_id"])
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--organism", required=True)
ap.add_argument("--h5ad", required=True)
ap.add_argument("--studies", nargs="+", required=True)
ap.add_argument("--workers", type=int, default=8)
ap.add_argument("--outdir", default=None)
a = ap.parse_args()
a.outdir = a.outdir or f"{ROOT}/results/{a.organism}/qc_distribution"
os.makedirs(a.outdir, exist_ok=True)


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()


def one(p):
    import anndata as ad
    x = ad.read_h5ad(p)
    X = x.X.tocsr() if hasattr(x.X, "tocsr") else x.X
    mt = pd.Series(x.var_names.astype(str)).str.replace(r"\.\d+$", "", regex=True).isin(MITO_IDS).values
    tot = np.asarray(X.sum(axis=1)).ravel()
    ng = np.asarray((X > 0).sum(axis=1)).ravel()
    mito = np.asarray(X[:, mt].sum(axis=1)).ravel()
    d = pd.DataFrame({"study": p.split("/")[-2], "query": os.path.basename(p)[:-5], "cell_id": x.obs["cell_id"].astype(str).values,
                      "author_unlabeled": x.obs["author_unlabeled"].astype(str).values == "True",
                      "total_counts": tot, "n_genes": ng, "pct_mito": np.where((tot > 0) & (mt.sum() > 0), 100 * mito / np.maximum(tot, 1), np.nan)})
    return d, int(mt.sum()), sha(p), sorted(x.var.loc[mt, "feature_name"].astype(str))


files = sorted(f for s in a.studies for f in glob.glob(f"{a.h5ad}/{s}/*.h5ad"))
with ProcessPoolExecutor(a.workers) as ex:
    res = list(ex.map(one, files))
cells = pd.concat([r[0] for r in res], ignore_index=True)
no_mt = [f for f, r in zip(files, res) if r[1] == 0]  # pct_mito is NaN for these files
cells.to_csv(f"{a.outdir}/qc_per_cell.tsv.gz", sep="\t", index=False, compression="gzip")

rows = []
for study, d in list(cells.groupby("study")) + [("all", cells)]:
    for grp, g in d.groupby("author_unlabeled"):
        r = {"study": study, "group": "author_unlabeled" if grp else "labeled", "cells": len(g)}
        for c in ("total_counts", "n_genes", "pct_mito"):
            for q in (10, 25, 50, 75, 90):
                r[f"{c}_p{q}"] = np.nanpercentile(g[c], q)
        rows.append(r)
pd.DataFrame(rows).to_csv(f"{a.outdir}/qc_distribution_summary.tsv", sep="\t", index=False)

git = lambda *x: subprocess.run(["git", "-C", ROOT, *x], capture_output=True, text=True).stdout.strip()
json.dump({"timestamp": datetime.datetime.now().isoformat(timespec="seconds"), "git_commit": git("rev-parse", "HEAD"),
           "script_uncommitted_changes": bool(git("status", "--porcelain", "--", os.path.abspath(__file__))),
           "data_version": {"organism": a.organism, "h5ad_dir": a.h5ad, "studies": a.studies},
           "n_files": len(files), "files_without_mito_genes": no_mt,
           "mito_rule": "Ensembl ID, every listed chrM gene present", "mito_gene_files": {f: sha(f) for f in MITO_FILES},
           "mito_genes_found_by_study": {st: sorted({g for f, r in zip(files, res) if f.split("/")[-2] == st for g in r[3]}) for st in a.studies},
           "mito_genes_found": sorted({g for r in res for g in r[3]}), "inputs": {f: r[2] for f, r in zip(files, res)}}, open(f"{a.outdir}/manifest.json", "w"), indent=1)
print(pd.DataFrame(rows)[["study", "group", "cells", "total_counts_p50", "n_genes_p50", "pct_mito_p50"]].to_string())
