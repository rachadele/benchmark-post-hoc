#!/usr/bin/env python
"""Old (symbol prefix MT/mt/Mt) vs new (Ensembl ID) mito rule: % mito of labeled vs unlabeled cells and QC mask flags per study.

Run: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python bin/compare_mito_fix.py --organism <org> [--old-commit 01283f5]
Old results are read from git at --old-commit (the last commit before the fix); new results from disk:
  results/<organism>/qc_labeled_vs_unlabeled/qc_labeled_vs_unlabeled_by_study.tsv  (median over samples of per-sample median % mito)
  results/<organism>/qc_counts/<study>_cell_flags.tsv.gz                           (per-cell QC flags and mask)
Writes results/<organism>/mito_fix_delta/pct_mito_old_vs_new.tsv, mask_change_by_study.tsv and manifest.json.
"""
import argparse, io, os, subprocess, json, hashlib, datetime
import pandas as pd
from studies import add_organism_args, resolve

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
REPO = os.path.dirname(ROOT)
ap = argparse.ArgumentParser()
ap.add_argument("--old-commit", default="01283f5")
ap.add_argument("--outdir")
add_organism_args(ap)
args = ap.parse_args()
G, STUDIES = resolve(args)
OUT = args.outdir or f"{ROOT}/results/{args.organism}/mito_fix_delta"
os.makedirs(OUT, exist_ok=True)
git = lambda *a, text=True: subprocess.run(["git", "-C", REPO, *a], capture_output=True, text=text, check=True).stdout
rel = lambda p: os.path.relpath(p, REPO)


def old(path, **kw):
    raw = git("show", f"{args.old_commit}:{rel(path)}", text=False)
    return pd.read_csv(io.BytesIO(raw), sep="\t", compression="gzip" if path.endswith(".gz") else None, **kw)


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()


inputs = {}
p = f"{ROOT}/results/{args.organism}/qc_labeled_vs_unlabeled/qc_labeled_vs_unlabeled_by_study.tsv"; inputs[p] = sha(p)
cols = ["study", "pct_mito_median_labeled", "pct_mito_median_unlabeled"]
m = old(p)[cols].merge(pd.read_csv(p, sep="\t")[cols], on="study", suffixes=("_old", "_new"))
m.to_csv(f"{OUT}/pct_mito_old_vs_new.tsv", sep="\t", index=False)
print(m.round(2).to_string(index=False))

rows = []
key = ["sample_id", "cell_id"]
for s in STUDIES:
    p = f"{ROOT}/results/{args.organism}/qc_counts/{s}_cell_flags.tsv.gz"; inputs[p] = sha(p)
    o = old(p, dtype={"sample_id": str, "cell_id": str}).drop_duplicates(key)
    n = pd.read_csv(p, sep="\t", dtype={"sample_id": str, "cell_id": str}).drop_duplicates(key)
    j = o.merge(n, on=key, suffixes=("_old", "_new"))
    rows.append({"study": s, "cells": len(j), "cells_unmatched": len(o) + len(n) - 2 * len(j),
                 "mito_outlier_old": int(j.mito_outlier_old.sum()), "mito_outlier_new": int(j.mito_outlier_new.sum()),
                 "mito_outlier_changed": int((j.mito_outlier_old != j.mito_outlier_new).sum()),
                 "masked_old": int(j.masked_old.sum()), "masked_new": int(j.masked_new.sum()),
                 "masked_gained": int((~j.masked_old & j.masked_new).sum()), "masked_lost": int((j.masked_old & ~j.masked_new).sum()),
                 "other_flags_changed": int(sum((j[f"{f}_old"] != j[f"{f}_new"]).sum()
                                                for f in ("counts_outlier", "umi_outlier", "genes_outlier", "predicted_doublet")))})
r = pd.DataFrame(rows)
r.to_csv(f"{OUT}/mask_change_by_study.tsv", sep="\t", index=False)
print(r.to_string(index=False))
json.dump({"timestamp": datetime.datetime.now().isoformat(timespec="seconds"), "old_commit": args.old_commit,
           "git_commit": git("rev-parse", "HEAD").strip(),
           "script_uncommitted_changes": bool(git("status", "--porcelain", "--", os.path.abspath(__file__)).strip()),
           "data_version": os.path.basename(G), "inputs_new": inputs}, open(f"{OUT}/manifest.json", "w"), indent=1)
