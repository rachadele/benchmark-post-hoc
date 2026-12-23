#!/usr/bin/env python3
"""Do the eight PsychENCODE cohorts (Emani et al. 2024) score more alike than other human query studies?

Reads sample-level F1 from the human three-classifier evaluation_summary.nf run (cutoff 0, subclass),
averages per label over references and subsample sizes, correlates per-label F1 between studies,
and writes stats plus one figure.

Usage: psychencode_correlation.py [results_dir] [out_dir]
"""
import sys as _sys, pathlib as _pl; _sys.path.insert(0, str(_pl.Path(__file__).resolve().parents[2] / "lib"))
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

RES = sys.argv[1] if len(sys.argv) > 1 else (
    f"{WORKSPACE}/evaluation_summary.nf/2024-07-01/"
    "homo_sapiens_three_classifier/100/dataset_id/SCT/gap_false/params_added")
OUT = sys.argv[2] if len(sys.argv) > 2 else os.path.dirname(os.path.abspath(__file__))

PE = ["CMC", "DevBrain", "MultiomeBrain", "PTSDBrainomics", "SZBDMulti-Seq", "UCLA-ASD",
      "Velmeshev-2019.1", "Velmeshev-2019.2"]
OT = ["GSE144136", "GSE157827", "GSE174332", "GSE180928.1", "GSE211870", "GSE237718",
      "Ling-2024", "Mathys-2023"]
S = PE + OT
METHODS = ["scvi_rf", "scvi_knn", "seurat"]
COLS = ["study", "query", "label", "f1_score", "support", "macro_f1", "method", "reference",
        "subsample_ref", "key"]
N_PERM = 2000
rng = np.random.default_rng(0)

files = sorted(glob.glob(os.path.join(RES, "ref_*_cutoff_0_f1_results.tsv.gz")))
df = pd.concat(pd.read_csv(f, sep="\t", usecols=COLS) for f in files)
df = df[(df.key == "subclass") & df.study.isin(S)]


def pair_group(a, b):
    if a in PE and b in PE:
        return "PE-PE"
    if a not in PE and b not in PE:
        return "OT-OT"
    return "PE-OT"


def median_diff(M, pe):
    within, mixed = [], []
    for a, b in itertools.combinations(S, 2):
        v = M.loc[a, b]
        if np.isnan(v):
            continue
        if a in pe and b in pe:
            within.append(v)
        elif (a in pe) != (b in pe):
            mixed.append(v)
    return np.median(within) - np.median(mixed)


def permutation_p(M):
    obs = median_diff(M, set(PE))
    null = np.array([median_diff(M, set(rng.choice(S, len(PE), replace=False))) for _ in range(N_PERM)])
    return obs, (np.sum(null >= obs) + 1) / (N_PERM + 1)


rows, mats = [], {}
for m in METHODS:
    d = df[(df.method == m) & (df.support > 0)]
    # mean over references and subsample sizes per sample and label, then over samples per study
    T = d.groupby(["study", "query", "label"]).f1_score.mean().groupby(["study", "label"]).mean().unstack()
    M = pd.DataFrame(np.nan, S, S)
    for a, b in itertools.combinations(S, 2):
        shared = T.loc[[a, b]].dropna(axis=1)
        if shared.shape[1] >= 5:
            M.loc[a, b] = M.loc[b, a] = spearmanr(shared.loc[a], shared.loc[b])[0]
    mats[m] = M
    obs, p = permutation_p(M)
    for a, b in itertools.combinations(S, 2):
        if not np.isnan(M.loc[a, b]):
            rows.append({"method": m, "study_a": a, "study_b": b, "group": pair_group(a, b),
                         "spearman_r": M.loc[a, b]})
    rows.append({"method": m, "study_a": "ALL", "study_b": "ALL", "group": "PE-PE minus PE-OT median",
                 "spearman_r": obs, "perm_p": p})

stats = pd.DataFrame(rows)
stats.to_csv(os.path.join(OUT, "pairwise_spearman.tsv"), sep="\t", index=False)

fig, axes = plt.subplots(2, 3, figsize=(22, 11), gridspec_kw={"height_ratios": [3, 1.3]})
for i, m in enumerate(METHODS):
    ax = axes[0, i]
    cmap = plt.get_cmap("RdBu_r").copy()
    cmap.set_bad("white")
    im = ax.imshow(np.ma.masked_where(np.triu(np.ones_like(mats[m].values, dtype=bool)) | np.isnan(mats[m].values), mats[m].values), vmin=-1, vmax=1, cmap=cmap)
    ax.set_xticks(range(len(S)), S, rotation=90, fontsize=7)
    ax.set_yticks(range(len(S)), S, fontsize=7)
    ax.add_patch(plt.Rectangle((-0.5, -0.5), len(PE), len(PE), fill=False, lw=2, ec="black"))
    ax.set_title(m)
    pairs = stats[(stats.method == m) & (stats.study_a != "ALL")]
    groups = ["PE-PE", "PE-OT", "OT-OT"]
    bx = axes[1, i]
    bx.boxplot([pairs[pairs.group == g].spearman_r for g in groups], tick_labels=["Both PsychENCODE", "PsychENCODE vs. other", "Both other"])
    for j, g in enumerate(groups):
        y = pairs[pairs.group == g].spearman_r
        bx.scatter(np.full(len(y), j + 1) + rng.uniform(-0.12, 0.12, len(y)), y, s=8, alpha=0.6)
    p = stats[(stats.method == m) & (stats.study_a == "ALL")].perm_p.iloc[0]
    bx.set_ylabel("Spearman r between two studies")
    bx.set_title(f"permutation p = {p:.3f}", fontsize=9)
fig.colorbar(im, ax=axes[0, :], shrink=0.6, label="Spearman r of per-label F1")
png = os.path.join(OUT, "psychencode_correlation.png")
fig.savefig(png, dpi=200, facecolor="white", bbox_inches="tight")

manifest = {
    "inputs": {f: hashlib.sha256(open(f, "rb").read()).hexdigest() for f in files},
    "data_version": "evaluation_summary.nf/2024-07-01/homo_sapiens_three_classifier",
    "run_at": datetime.now(timezone.utc).isoformat(),
    "settings": {"cutoff": 0, "level": "subclass", "min_shared_labels": 5, "n_perm": N_PERM, "seed": 0},
}
json.dump(manifest, open(os.path.join(OUT, "manifest.json"), "w"), indent=1)
print(stats[stats.study_a == "ALL"].to_string(index=False))
print(png)
