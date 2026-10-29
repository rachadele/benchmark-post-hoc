#!/usr/bin/env python3
"""Correlation between cell types of their F1 across the nine final human query studies, per classifier.

Reads celltype_by_study_f1.tsv (from celltype_by_study.py). For each pair of cell types, Spearman
correlation of F1 over the studies that label both (at least three).

Usage: celltype_correlation.py [out_dir]
"""
import itertools
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

plt.rcParams.update({"font.size": 16, "axes.titlesize": 18, "xtick.labelsize": 12, "ytick.labelsize": 12})

OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.dirname(os.path.abspath(__file__))
MIN_STUDIES = 3  # fewest points for a non-trivial correlation; two always give r = +-1
F = pd.read_csv(os.path.join(OUT, "celltype_by_study_f1.tsv"), sep="\t", index_col=[0, 1])
METHODS = ["scvi_rf", "scvi_knn", "seurat"]

mats, rows = {}, []
for m in METHODS:
    T = F.loc[m]
    T = T[T.notna().sum(axis=1) >= MIN_STUDIES]  # cell types labelled in enough studies
    M = pd.DataFrame(np.nan, T.index, T.index)
    for a, b in itertools.combinations(T.index, 2):
        shared = T.loc[[a, b]].dropna(axis=1)
        if shared.shape[1] >= MIN_STUDIES and shared.loc[a].nunique() > 1 and shared.loc[b].nunique() > 1:
            r = spearmanr(shared.loc[a], shared.loc[b])[0]
            M.loc[a, b] = M.loc[b, a] = r
            rows.append({"method": m, "celltype_a": a, "celltype_b": b, "n_studies": shared.shape[1],
                         "spearman_r": r})
    mats[m] = M
pd.DataFrame(rows).to_csv(os.path.join(OUT, "celltype_correlation.tsv"), sep="\t", index=False)

fig, axes = plt.subplots(1, 3, figsize=(36, 13), gridspec_kw={"wspace": 0.4})
cmap = plt.get_cmap("RdBu_r").copy()
cmap.set_bad("lightgrey")
for ax, m in zip(axes, METHODS):
    M = mats[m]
    im = ax.imshow(np.ma.masked_invalid(M.values), vmin=-1, vmax=1, cmap=cmap)
    ax.set_xticks(range(len(M)), M.index, rotation=90)
    ax.set_yticks(range(len(M)), M.index)
    ax.set_title(m)
fig.colorbar(im, ax=axes, shrink=0.7, label="Spearman r of F1 across studies")
png = os.path.join(OUT, "celltype_correlation.png")
fig.savefig(png, dpi=200, facecolor="white", bbox_inches="tight")
print(png)
