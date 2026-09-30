#!/usr/bin/env python
"""Check that every GSE199460.2 author label maps through the eval pipeline's relabel and aggregation steps.

Run (one-off, not part of main.nf): /home/rschwartz/anaconda3/envs/scanpyenv/bin/python oneoff/gse199460/3_test_label_mapping.py
Uses the eval pipeline's own bin/utils.py relabel() and aggregate_labels() (census-map-fixes worktree), the
query relabel table that params.mm.json points at (primary checkout meta/relabel_mus_musculus/), and each
census map (relabel_r) in turn. Mirrors process_query.py: relabel on cell_type -> subclass, fail on NaN
subclass, aggregate to class/family/global. Also checks that every mapped value exists in the census map
column for its level, so reference-side labels line up. Writes results/gse199460/label_mapping_test.tsv
(per census map x sample x level: cells, unmapped, values not in census map) and label_mapping_manifest.json.
Exits non-zero if any check fails.
"""
import argparse, os, sys, glob, json, hashlib, datetime, subprocess
import pandas as pd
import anndata as ad

NEP = "/space/grp/rschwartz/rschwartz/nextflow_eval_pipeline"
WT = "/space/grp/rschwartz/rschwartz/nextflow_eval_pipeline-worktrees/census-map-fixes"
H5 = "/space/grp/rschwartz/rschwartz/get_gemma_data.nf/study_names_mouse.txt_author_true_process_samples_true/h5ad/GSE199460.2"
RELABEL_Q = f"{NEP}/meta/relabel_mus_musculus/GSE199460.2_relabel.tsv"  # params.mm.json relabel_q (both branches)
CENSUS_MAPS = {"census-map-fixes": f"{WT}/meta/census_map_mouse_author.tsv", "primary": f"{NEP}/meta/census_map_mouse_author.tsv"}
REF_KEYS = ["subclass", "class", "family", "global"]
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
ap = argparse.ArgumentParser()
ap.add_argument("--outdir", default=f"{ROOT}/results/gse199460", help="tables + manifest")
args = ap.parse_args()
OUT = args.outdir
os.makedirs(OUT, exist_ok=True)
sys.path.insert(0, f"{WT}/bin")
from utils import relabel, aggregate_labels  # noqa: E402

def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()

inputs = {RELABEL_Q: sha(RELABEL_Q), **{p: sha(p) for p in CENSUS_MAPS.values()}}
rows, ok = [], True
for f in sorted(glob.glob(f"{H5}/*.h5ad")):
    inputs[f] = sha(f)
    q = ad.read_h5ad(f, backed="r").to_memory()
    q.obs = q.obs.reset_index(drop=True)
    q = relabel(q, RELABEL_Q, join_key="cell_type")
    for name, cm in CENSUS_MAPS.items():
        mapping = pd.read_csv(cm, sep="\t")
        obs = aggregate_labels(q.obs.copy(), mapping, REF_KEYS)
        for lvl in REF_KEYS:
            unmapped = int(obs[lvl].isna().sum())
            vals = set(obs[lvl].dropna().unique())
            missing = sorted(vals - set(mapping[lvl].dropna().unique()))
            ok &= unmapped == 0 and not missing
            rows.append({"census_map": name, "h5ad": os.path.basename(f), "level": lvl, "cells": len(obs),
                         "unmapped": unmapped, "values": ";".join(sorted(vals)), "not_in_census_map": ";".join(missing)})

df = pd.DataFrame(rows)
df.to_csv(f"{OUT}/label_mapping_test.tsv", sep="\t", index=False)
git = lambda *a: subprocess.run(["git", "-C", ROOT, *a], capture_output=True, text=True).stdout.strip()
json.dump({"timestamp": datetime.datetime.now().isoformat(timespec="seconds"), "inputs": inputs, "passed": bool(ok),
           "utils_from": f"{WT}/bin/utils.py", "utils_sha256": sha(f"{WT}/bin/utils.py"),
           "git_commit": git("rev-parse", "HEAD"),
           "script_uncommitted_changes": bool(git("status", "--porcelain", "--", os.path.abspath(__file__)))},
          open(f"{OUT}/label_mapping_manifest.json", "w"), indent=1)
print(df.groupby(["census_map", "level"]).agg(cells=("cells", "sum"), unmapped=("unmapped", "sum"),
      values=("values", "first"), not_in_census_map=("not_in_census_map", lambda x: ";".join(sorted({v for s in x for v in s.split(";") if v})))).to_string())
print("PASSED" if ok else "FAILED")
sys.exit(0 if ok else 1)
