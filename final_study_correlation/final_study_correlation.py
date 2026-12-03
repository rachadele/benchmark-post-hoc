#!/usr/bin/env python3
"""Correlation of benchmark results between the final nine human query studies (one PsychENCODE cohort, CMC).

Same two measures as ../psychencode_cohort_correlation:
  1. per-label F1 (cutoff 0, subclass), averaged over references and subsample sizes, correlated between studies;
  2. setting deviation profiles: mean per-sample subclass macro F1 under each setting
     (method x reference x subsample size x cutoff), minus each setting's mean across the nine studies.

Usage: final_study_correlation.py [results_dir] [out_dir]
"""
import sys as _sys, pathlib as _pl; _sys.path.insert(0, str(_pl.Path(__file__).resolve().parents[1] / "lib"))
from bph_paths import WORKSPACE  # noqa: E402  (config/paths.env)
import glob
import hashlib
import itertools
import json
import os
import sys
from datetime import datetime, timezone

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

plt.rcParams.update({"font.size": 16, "axes.titlesize": 18, "xtick.labelsize": 13, "ytick.labelsize": 13})

RES = sys.argv[1] if len(sys.argv) > 1 else (
    f"{WORKSPACE}/evaluation_summary.nf/2024-07-01/"
    "homo_sapiens_three_classifier_cmc_only/100/dataset_id/SCT/gap_false/params_added")
OUT = sys.argv[2] if len(sys.argv) > 2 else os.path.dirname(os.path.abspath(__file__))

S = ["CMC", "GSE144136", "GSE157827", "GSE174332", "GSE180928.1", "GSE211870", "GSE237718",
     "Ling-2024", "Mathys-2023"]
METHODS = ["scvi_rf", "scvi_knn", "seurat"]
SETTING = ["method", "reference", "subsample_ref", "cutoff"]
COLS = ["study", "query", "label", "f1_score", "support", "macro_f1", "key"] + SETTING

files = sorted(glob.glob(os.path.join(RES, "ref_*_cutoff_*_f1_results.tsv.gz")))
df = pd.concat(pd.read_csv(f, sep="\t", usecols=COLS) for f in files)
df = df[(df.key == "subclass") & df.study.isin(S)]
assert sorted(df.study.unique()) == sorted(S), sorted(df.study.unique())


def pairwise(T, min_shared):
    M = pd.DataFrame(np.nan, S, S)
    for a, b in itertools.combinations(S, 2):
        shared = T.loc[[a, b]].dropna(axis=1)
        if shared.shape[1] >= min_shared:
            M.loc[a, b] = M.loc[b, a] = spearmanr(shared.loc[a], shared.loc[b])[0]
    return M


mats = {}
c0 = df[(df.cutoff == 0) & (df.support > 0)]
for m in METHODS:
    T = (c0[c0.method == m].groupby(["study", "query", "label"]).f1_score.mean()
         .groupby(["study", "label"]).mean().unstack())
    mats[f"Per-label F1, {m}"] = pairwise(T, 5)

per_sample = df.drop_duplicates(["query"] + SETTING)
P = per_sample.groupby(["study"] + SETTING).macro_f1.mean().unstack(SETTING)
mats["Setting deviation profiles"] = pairwise(P - P.mean(axis=0), 50)

rows = []
for name, M in mats.items():
    for a, b in itertools.combinations(S, 2):
        if not np.isnan(M.loc[a, b]):
            rows.append({"measure": name, "study_a": a, "study_b": b, "spearman_r": M.loc[a, b]})
stats = pd.DataFrame(rows)
stats.to_csv(os.path.join(OUT, "final_study_spearman.tsv"), sep="\t", index=False)

fig, axes = plt.subplots(1, 4, figsize=(34, 8.5), gridspec_kw={"wspace": 0.45})
cmap = plt.get_cmap("RdBu_r").copy()
cmap.set_bad("white")
for ax, (name, M) in zip(axes, mats.items()):
    im = ax.imshow(np.ma.masked_where(np.triu(np.ones_like(M.values, dtype=bool)) | np.isnan(M.values), M.values), vmin=-1, vmax=1, cmap=cmap)
    ax.set_xticks(range(len(S)), S, rotation=90)
    ax.set_yticks(range(len(S)), S)
    med = stats[stats.measure == name].spearman_r.median()
    ax.set_title(f"{name}\nmedian r = {med:.2f}")
fig.colorbar(im, ax=axes, shrink=0.8, label="Spearman r")
png = os.path.join(OUT, "final_study_correlation.png")
fig.savefig(png, dpi=200, facecolor="white", bbox_inches="tight")

json.dump({"inputs": {f: hashlib.sha256(open(f, "rb").read()).hexdigest() for f in files},
           "data_version": "evaluation_summary.nf/2024-07-01/homo_sapiens_three_classifier_cmc_only",
           "studies": S, "run_at": datetime.now(timezone.utc).isoformat()},
          open(os.path.join(OUT, "manifest.json"), "w"), indent=1)
print(stats.groupby("measure").spearman_r.describe()[["count", "min", "50%", "max"]].round(2))
print(png)
