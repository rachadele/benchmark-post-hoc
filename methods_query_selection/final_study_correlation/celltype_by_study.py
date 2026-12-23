#!/usr/bin/env python3
"""Per-cell-type F1 in each of the nine final human query studies, one heatmap per classifier.

Cutoff 0, subclass level, labels with support > 0, mean over references and subsample sizes,
then over samples per study.

Usage: celltype_by_study.py [results_dir] [out_dir] [comma-separated studies] [output prefix]
"""
import sys as _sys, pathlib as _pl; _sys.path.insert(0, str(_pl.Path(__file__).resolve().parents[2] / "lib"))
from bph_paths import WORKSPACE  # noqa: E402  (config/paths.env)
import glob
import hashlib
import json
import os
import sys
from datetime import datetime, timezone

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

plt.rcParams.update({"font.size": 16, "axes.titlesize": 18, "xtick.labelsize": 13, "ytick.labelsize": 13})

RES = sys.argv[1] if len(sys.argv) > 1 else (
    f"{WORKSPACE}/evaluation_summary.nf/2024-07-01/"
    "homo_sapiens_three_classifier_cmc_only/100/dataset_id/SCT/gap_false/params_added")
OUT = sys.argv[2] if len(sys.argv) > 2 else os.path.dirname(os.path.abspath(__file__))

S = sys.argv[3].split(",") if len(sys.argv) > 3 else [
    "CMC", "GSE144136", "GSE157827", "GSE174332", "GSE180928.1", "GSE211870", "GSE237718",
    "Ling-2024", "Mathys-2023"]
PREFIX = sys.argv[4] if len(sys.argv) > 4 else "celltype_by_study"
METHODS = ["scvi_rf", "scvi_knn", "seurat"]
COLS = ["study", "query", "label", "f1_score", "support", "method", "key"]

files = sorted(glob.glob(os.path.join(RES, "ref_*_cutoff_0_f1_results.tsv.gz")))
df = pd.concat(pd.read_csv(f, sep="\t", usecols=COLS) for f in files)
df = df[(df.key == "subclass") & df.study.isin(S) & (df.support > 0)]

tabs = {m: (df[df.method == m].groupby(["study", "query", "label"]).f1_score.mean()
            .groupby(["label", "study"]).mean().unstack().reindex(columns=S)) for m in METHODS}
# order cell types by mean F1 across methods and studies
order = pd.concat(tabs.values()).groupby(level=0).mean().mean(axis=1).sort_values(ascending=False).index
long = pd.concat({m: t.reindex(order) for m, t in tabs.items()}, names=["method"])
long.to_csv(os.path.join(OUT, f"{PREFIX}_f1.tsv"), sep="\t")

fig, axes = plt.subplots(1, 3, figsize=(30, 0.45 * len(order) + 4), gridspec_kw={"wspace": 0.05})
cmap = plt.get_cmap("viridis").copy()
cmap.set_bad("white")
for i, (ax, m) in enumerate(zip(axes, METHODS)):
    T = tabs[m].reindex(order)
    im = ax.imshow(np.ma.masked_invalid(T.values), vmin=0, vmax=1, cmap=cmap, aspect="auto")
    ax.set_xticks(range(len(S)), S, rotation=90)
    ax.set_yticks(range(len(order)), order if i == 0 else [])
    ax.set_title(m)
fig.colorbar(im, ax=axes, shrink=0.6, label="F1 (cutoff 0)")
png = os.path.join(OUT, f"{PREFIX}.png")
fig.savefig(png, dpi=200, facecolor="white", bbox_inches="tight")

json.dump({"inputs": {f: hashlib.sha256(open(f, "rb").read()).hexdigest() for f in files},
           "data_version": RES,
           "studies": S, "run_at": datetime.now(timezone.utc).isoformat()},
          open(os.path.join(OUT, f"manifest_{PREFIX}.json"), "w"), indent=1)
print(len(order), "cell types;", png)
