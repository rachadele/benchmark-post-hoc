#!/usr/bin/env python
"""Median % mito per study and group in qc_distribution_summary.tsv, before vs after the protein-coding-only mito rule.

Run: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python bin/compare_qc_distribution_mito.py [--old-commit 01283f5]
Old: mouse chrM Ensembl range ENSMUSG00000064336-64372 (13 genes found, including mt-Rnr1/2 and missing mt-Nd4l), human
13 protein-coding + 2 rRNA NCBI IDs. New: the 13 protein-coding chrM genes by Ensembl ID. Writes
results/qc_distribution_mito_old_vs_new.tsv and its .manifest.json.
"""
import argparse, io, os, subprocess, json, datetime
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
REPO = os.path.dirname(ROOT)
ap = argparse.ArgumentParser(); ap.add_argument("--old-commit", default="01283f5"); a = ap.parse_args()
git = lambda *x: subprocess.run(["git", "-C", REPO, *x], capture_output=True, text=True, check=True).stdout
out = []
for o in ("homo_sapiens", "mus_musculus"):
    p = f"cutoff_eval/results/{o}/qc_distribution/qc_distribution_summary.tsv"
    old = pd.read_csv(io.StringIO(git("show", f"{a.old_commit}:{p}")), sep="\t")
    new = pd.read_csv(f"{REPO}/{p}", sep="\t")
    m = old[["study", "group", "pct_mito_p50"]].merge(new[["study", "group", "pct_mito_p50"]], on=["study", "group"], suffixes=("_old", "_new"))
    m.insert(0, "organism", o); out.append(m)
r = pd.concat(out)
r.to_csv(f"{ROOT}/results/qc_distribution_mito_old_vs_new.tsv", sep="\t", index=False)
json.dump({"timestamp": datetime.datetime.now().isoformat(timespec="seconds"), "old_commit": a.old_commit,
           "git_commit": git("rev-parse", "HEAD").strip(),
           "script_uncommitted_changes": bool(git("status", "--porcelain", "--", os.path.abspath(__file__)).strip())},
          open(f"{ROOT}/results/qc_distribution_mito_old_vs_new.tsv.manifest.json", "w"), indent=1)
print(r.round(2).to_string(index=False))
