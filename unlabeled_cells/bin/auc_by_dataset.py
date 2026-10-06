#!/usr/bin/env python
"""Does the confidence gap between author-unlabeled and labeled cells depend on the dataset? Human and mouse side by side.

Run: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python bin/auc_by_dataset.py
Post hoc: reads the confidence_distribution.tsv that bin/confidence_distribution.py wrote for each organism
(results/<organism>/confidence_distribution/), so it changes no pipeline code. auc_unlabeled_lower is the chance that a random
unlabeled cell has lower top-class probability than a random labeled cell (0.5 = a cutoff cannot tell them apart).
Writes results/cross_organism/auc_by_dataset.{tsv,png}: one row per organism, study and method with the AUC and cell counts.
"""
import os
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
out = f"{ROOT}/results/cross_organism"
os.makedirs(out, exist_ok=True)
frames = []
for org in ["homo_sapiens", "mus_musculus"]:
    p = f"{ROOT}/results/{org}/confidence_distribution/confidence_distribution.tsv"
    if os.path.exists(p):
        frames.append(pd.read_csv(p, sep="\t").assign(organism=org))
df = pd.concat(frames, ignore_index=True)
df = df[df.study != "all"]
df.to_csv(f"{out}/auc_by_dataset.tsv", sep="\t", index=False)

order = (df.groupby(["organism", "study"]).auc_unlabeled_lower.mean().reset_index().sort_values(["organism", "auc_unlabeled_lower"]))
ab = {'homo_sapiens': 'hs', 'mus_musculus': 'mm'}
labels = [f'{ab[o]}  {s}' for o, s in zip(order.organism, order.study)]
y = {(o, s): i for i, (o, s) in enumerate(zip(order.organism, order.study))}
colors = {"scvi_knn": "#16a34a", "scvi_rf": "#2563eb", "seurat": "#d97706"}
fig, ax = plt.subplots(figsize=(7.5, 0.34 * len(order) + 2.4))
ax.axvline(0.5, color="gray", ls="--", lw=1)
for m, c in colors.items():
    g = df[df.method == m]
    ax.scatter(g.auc_unlabeled_lower, [y[(o, s)] for o, s in zip(g.organism, g.study)], color=c, label=m, s=28, zorder=3)
ax.set_yticks(range(len(order))); ax.set_yticklabels(labels, fontsize=8)
ax.set_xlim(0.4, 1.0); ax.set_xlabel("AUC: unlabeled cells have lower top probability than labeled cells")
ax.legend(frameon=False, fontsize=8, loc="lower right")
ax.set_title("Can a probability cutoff find author-unlabeled cells? By dataset", fontsize=10)
cap = ("What: per dataset and method, the AUC of top-class probability for unlabeled vs labeled cells, pooled over that dataset's queries and references (hs = human, mm = mouse).\n"
       "Read: 0.5 (dashed) means a cutoff cannot separate them; closer to 1 means unlabeled cells sit lower and a cutoff can catch them.\n"
       "Shows: how far the separation varies between datasets and organisms; a single cutoff would not work equally well everywhere.")
fig.text(0.01, 0.01, cap, fontsize=6, va="bottom", ha="left")
fig.tight_layout(rect=(0, 0.11, 1, 1))
fig.savefig(f"{out}/auc_by_dataset.png", dpi=200, facecolor="white")
print(df.groupby(["organism", "method"]).auc_unlabeled_lower.agg(["count", "min", "median", "max"]).round(2))
