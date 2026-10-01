#!/usr/bin/env python
"""Cutoff trade-off per cell type: F1 of each subclass and its unknown rates as the probability cutoff rises.

Run: standalone: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python bin/cutoff_tradeoff_by_celltype.py
Reads rebuilt_per_label.tsv from the eval-pipeline's scripts/rebuild_cutoff_metrics.py (subclass counts per query and
cutoff, rebuilt from the mouse cutoff 0 run). Counts are pooled over all queries of a method, then per subclass:
F1 = 2 tp / (n_true + n_pred), the share of its labeled cells called unknown, and the share of author-unlabeled
cells whose top prediction is that subclass that are called unknown. Subclasses with fewer than --min-cells labeled
cells are left out of the grid figure. Writes cutoff_tradeoff_by_celltype.tsv, cutoff_tradeoff_by_celltype.png and manifest.json
(input sha256s, git commit, data version), plus cutoff_tradeoff_all_celltypes.png (every subclass in one figure) and one figure per subclass that has labeled cells,
figures/cutoff_tradeoff_by_celltype/<subclass>.png, in the style of cutoff_tradeoff.png (one panel per method). Tables and manifest go to results/cutoff_tradeoff_by_celltype/, the figure to figures/.
"""
import argparse, os, json, hashlib, datetime, subprocess
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

REBUILT = "/cosmos/data/nextflow-eval-pipeline/results/census-map-fixes_with_unlabeled_test/mus_musculus/ratio_native/ref_500/cutoff_0/rebuilt_cutoffs"
EVAL_REPO = "/space/grp/rschwartz/rschwartz/nextflow_eval_pipeline-worktrees/census-map-fixes"
MAP = f"{EVAL_REPO}/meta/census_map_mouse_author.tsv"
METHODS = ["scvi_knn", "scvi_rf", "seurat"]
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ap = argparse.ArgumentParser()
ap.add_argument("--rebuilt", default=REBUILT)
ap.add_argument("--min-cells", type=int, default=500, help="smallest labeled count (all queries pooled) to plot a subclass")
ap.add_argument("--outdir", default=f"{ROOT}/results/cutoff_tradeoff_by_celltype")
ap.add_argument("--figdir", default=f"{ROOT}/figures")
args = ap.parse_args()
os.makedirs(args.outdir, exist_ok=True)
os.makedirs(args.figdir, exist_ok=True)


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()


pp = f"{args.rebuilt}/rebuilt_per_label.tsv"
d = pd.read_csv(pp, sep="\t")
n_at0 = d[(d["cutoff"] == 0) & (d["method"] == METHODS[0])].groupby("label")["n_true"].sum()
keep = n_at0[n_at0 >= args.min_cells].index
has_labeled = n_at0[n_at0 > 0].index
t = d.groupby(["method", "label", "cutoff"], as_index=False)[
    ["n_true", "n_pred", "tp", "n_true_unknown", "n_unlabeled_pred", "n_unlabeled_pred_unknown"]].sum()
t["f1"] = 2 * t["tp"] / (t["n_true"] + t["n_pred"]).replace(0, np.nan)
t["frac_labeled_unknown"] = t["n_true_unknown"] / t["n_true"].replace(0, np.nan)
t["frac_unlabeled_unknown"] = t["n_unlabeled_pred_unknown"] / t["n_unlabeled_pred"].replace(0, np.nan)
t.to_csv(f"{args.outdir}/cutoff_tradeoff_by_celltype.tsv", sep="\t", index=False)
tall, t = t, t[t["label"].isin(keep)]

# colour each subclass by its class (the next level up in the census map)
cmap = pd.read_csv(MAP, sep="\t").drop_duplicates("subclass").set_index("subclass")["class"]
labels = sorted(keep, key=lambda l: (cmap.get(l, l), l))
tab = plt.get_cmap("tab20")
col = {l: tab(i % 20) for i, l in enumerate(labels)}

plt.rcParams.update({"font.size": 13})
cols = [("f1", "F1"), ("frac_labeled_unknown", "labeled called unknown"),
        ("frac_unlabeled_unknown", "unlabeled called unknown")]
fig, axes = plt.subplots(len(METHODS), 3, figsize=(18, 13), sharex=True, sharey=True)
for i, meth in enumerate(METHODS):
    for j, (c, title) in enumerate(cols):
        ax = axes[i, j]
        for l in labels:
            g = t[(t["method"] == meth) & (t["label"] == l)]
            ax.plot(g["cutoff"], g[c], color=col[l], lw=1.8, label=l)
        ax.spines[["top", "right"]].set_visible(False); ax.set_ylim(0, 1); ax.set_xlim(0, t["cutoff"].max())
        if i == 0: ax.set_title(title, fontsize=13)
        if i == len(METHODS) - 1: ax.set_xlabel("probability cutoff")
        if j == 0: ax.set_ylabel(meth)
h, l_ = axes[0, 0].get_legend_handles_labels()
fig.legend(h, l_, frameon=False, fontsize=11, loc="lower center", ncol=min(len(l_), 9))
fig.tight_layout(rect=(0, 0.09, 1, 1)); fig.savefig(f"{args.figdir}/cutoff_tradeoff_by_celltype.png", dpi=200); plt.close(fig)
# one figure with every subclass: colour = subclass, line type = F1 (solid), labeled unknown (dashed), unlabeled unknown (dotted)
from matplotlib.lines import Line2D
all_labels = sorted(has_labeled, key=lambda l: (cmap.get(l, l), l))
acol = {l: tab(i % 20) for i, l in enumerate(all_labels)}
styles = [("f1", "-", "F1"), ("frac_labeled_unknown", "--", "labeled called unknown"), ("frac_unlabeled_unknown", ":", "unlabeled called unknown")]
fig, axes = plt.subplots(1, 3, figsize=(18, 6.5), sharey=True)
for ax, meth in zip(axes, METHODS):
    for l in all_labels:
        g = tall[(tall["method"] == meth) & (tall["label"] == l)]
        for c, ls, _ in styles:
            ax.plot(g["cutoff"], g[c], color=acol[l], ls=ls, lw=1.8)
    ax.set_title(meth); ax.set_xlabel("probability cutoff"); ax.set_xlim(0, tall["cutoff"].max()); ax.set_ylim(0, 1)
    ax.spines[["top", "right"]].set_visible(False)
axes[0].set_ylabel("score or fraction of cells")
hs = [Line2D([], [], color="black", ls=ls, lw=2.5) for _, ls, _ in styles] + [Line2D([], [], color=acol[l], lw=3) for l in all_labels]
fig.legend(hs, [n for _, _, n in styles] + all_labels, frameon=False, fontsize=11, loc="lower center", ncol=9)
fig.tight_layout(rect=(0, 0.13, 1, 1)); fig.savefig(f"{args.figdir}/cutoff_tradeoff_all_celltypes.png", dpi=200); plt.close(fig)

# one figure per subclass: F1, labeled unknown and unlabeled unknown for that subclass, a panel per method
os.makedirs(f"{args.figdir}/cutoff_tradeoff_by_celltype", exist_ok=True)
for l in sorted(has_labeled):
    fig, axes = plt.subplots(1, 3, figsize=(18, 5.5), sharey=True)
    for ax, meth in zip(axes, METHODS):
        g = tall[(tall["method"] == meth) & (tall["label"] == l)]
        ax.plot(g["cutoff"], g["f1"], color="#1b9e77", lw=2.5, label=f"F1, {l}")
        ax.plot(g["cutoff"], g["frac_labeled_unknown"], color="#1b9e77", lw=2.5, ls="--", label="labeled called unknown")
        ax.plot(g["cutoff"], g["frac_unlabeled_unknown"], color="#d95f02", lw=2.5, label="unlabeled called unknown")
        ax.set_title(meth); ax.set_xlabel("probability cutoff"); ax.set_xlim(0, g["cutoff"].max()); ax.set_ylim(0, 1)
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].set_ylabel("score or fraction of cells")
    h, l_ = axes[0].get_legend_handles_labels()
    fig.legend(h, l_, frameon=False, fontsize=13, loc="lower center", ncol=3)
    fig.suptitle(l, fontsize=16)
    fig.tight_layout(rect=(0, 0.07, 1, 1))
    fig.savefig(f"{args.figdir}/cutoff_tradeoff_by_celltype/{l.replace('/', '_').replace(' ', '_')}.png", dpi=200); plt.close(fig)
print(len(labels), "subclasses:", ", ".join(labels))

git = lambda repo, *a: subprocess.run(["git", "-C", repo, *a], capture_output=True, text=True).stdout.strip()
json.dump({"timestamp": datetime.datetime.now().isoformat(timespec="seconds"),
           "git_commit": git(ROOT, "rev-parse", "HEAD"),
           "script_uncommitted_changes": bool(git(ROOT, "status", "--porcelain", "--", os.path.abspath(__file__))),
           "data_version": {"rebuilt_dir": args.rebuilt, "eval_branch": git(EVAL_REPO, "rev-parse", "--abbrev-ref", "HEAD"),
                            "eval_commit": git(EVAL_REPO, "rev-parse", "HEAD"), "min_cells": args.min_cells},
           "inputs": {pp: sha(pp), MAP: sha(MAP), f"{args.rebuilt}/manifest.json": sha(f"{args.rebuilt}/manifest.json")}},
          open(f"{args.outdir}/manifest.json", "w"), indent=1)
