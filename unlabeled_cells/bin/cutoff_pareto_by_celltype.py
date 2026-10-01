#!/usr/bin/env python
"""Best cutoff per cell type: unlabeled cells caught vs labeled cells lost, and where the gap between them peaks.

Run: standalone: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python bin/cutoff_pareto_by_celltype.py
Reads results/eval_cutoff/cutoff_tradeoff_by_celltype/cutoff_tradeoff_by_celltype.tsv (pooled per method, subclass and cutoff;
written by bin/cutoff_tradeoff_by_celltype.py). For each method and subclass, "caught" is the share of unlabeled
cells predicted as that subclass that are called unknown, "lost" the share of its labeled cells called unknown, and
the gap (Youden's J) is caught minus lost. The best cutoff is where the gap peaks (the first such cutoff on ties).
Subclasses with fewer than --min-cells labeled cells are left out. Writes best_cutoff_by_celltype.tsv (best cutoff,
caught, lost, gap and F1 there, with F1 at cutoff 0 for comparison), cutoff_pareto_by_celltype.png (gap vs cutoff), cutoff_roc_by_celltype.png (caught vs lost) and manifest.json
(input sha256s, git commit, data version). Tables and manifest go to results/eval_cutoff/cutoff_pareto_by_celltype/, the figure to figures/.
"""
import argparse, os, json, hashlib, datetime, subprocess
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

METHODS = ["scvi_knn", "scvi_rf", "seurat"]
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
EVAL_REPO = "/space/grp/rschwartz/rschwartz/nextflow_eval_pipeline-worktrees/census-map-fixes"
MAP = f"{EVAL_REPO}/meta/census_map_mouse_author.tsv"
ap = argparse.ArgumentParser()
ap.add_argument("--table", default=f"{ROOT}/results/eval_cutoff/cutoff_tradeoff_by_celltype/cutoff_tradeoff_by_celltype.tsv")
ap.add_argument("--min-cells", type=int, default=500, help="smallest labeled count (all queries pooled) to plot a subclass")
ap.add_argument("--outdir", default=f"{ROOT}/results/eval_cutoff/cutoff_pareto_by_celltype")
ap.add_argument("--figdir", default=f"{ROOT}/results/eval_cutoff/cutoff_pareto_by_celltype/figures")
args = ap.parse_args()
os.makedirs(args.outdir, exist_ok=True)
os.makedirs(args.figdir, exist_ok=True)


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()


t = pd.read_csv(args.table, sep="\t")
n0 = t[(t["cutoff"] == 0) & (t["method"] == METHODS[0])].set_index("label")["n_true"]
keep = n0[n0 >= args.min_cells].index
t = t[t["label"].isin(keep)].copy()
t["gap"] = t["frac_unlabeled_unknown"] - t["frac_labeled_unknown"]
# a method that never predicts a subclass for an unlabeled cell has no "caught" rate for it: leave the pair out
missing = t[t["gap"].isna()].groupby(["method", "label"]).size().reset_index()[["method", "label"]]
t = t.merge(missing.assign(skip=True), how="left", on=["method", "label"])
t = t[t["skip"].isna()].drop(columns="skip")
print("left out (no unlabeled cell predicted as the subclass):", missing.values.tolist())

best = []
for (m, l), g in t.groupby(["method", "label"]):
    g = g.sort_values("cutoff")
    b = g.loc[g["gap"].idxmax()]
    best.append({"method": m, "label": l, "best_cutoff": b["cutoff"], "frac_unlabeled_unknown": b["frac_unlabeled_unknown"],
                 "frac_labeled_unknown": b["frac_labeled_unknown"], "gap": b["gap"], "f1_at_best": b["f1"],
                 "f1_at_cutoff0": g.loc[g["cutoff"] == 0, "f1"].iloc[0]})
best = pd.DataFrame(best)
best.to_csv(f"{args.outdir}/best_cutoff_by_celltype.tsv", sep="\t", index=False)

cmap = pd.read_csv(MAP, sep="\t").drop_duplicates("subclass").set_index("subclass")["class"]
labels = sorted(keep, key=lambda l: (cmap.get(l, l), l))
tab = plt.get_cmap("tab20")
col = {l: tab(i % 20) for i, l in enumerate(labels)}

plt.rcParams.update({"font.size": 14})
# figure 1: gap vs cutoff, a panel per method, same x axis (cutoff) as the other cutoff figures; star = peak
fig, axes = plt.subplots(1, 3, figsize=(18, 6), sharey=True)
for ax, meth in zip(axes, METHODS):
    for l in labels:
        g = t[(t["method"] == meth) & (t["label"] == l)].sort_values("cutoff")
        if g.empty: continue
        b = best[(best["method"] == meth) & (best["label"] == l)].iloc[0]
        ax.plot(g["cutoff"], g["gap"], color=col[l], lw=2.2, label=l)
        ax.scatter(b["best_cutoff"], b["gap"], color=col[l], marker="*", s=220, edgecolor="black", zorder=3)
    ax.axhline(0, color="grey", lw=0.8, ls=":")
    ax.set_title(meth); ax.set_xlabel("probability cutoff"); ax.set_xlim(0, t["cutoff"].max())
    ax.spines[["top", "right"]].set_visible(False)
axes[0].set_ylabel("unlabeled caught minus labeled lost")
h, l_ = axes[0].get_legend_handles_labels()
fig.legend(h, l_, frameon=False, fontsize=13, loc="lower center", ncol=6)
fig.tight_layout(rect=(0, 0.08, 1, 1)); fig.savefig(f"{args.figdir}/cutoff_pareto_by_celltype.png", dpi=200); plt.close(fig)

# figure 2: caught vs lost as the cutoff rises (each curve starts at the origin and ends top right); star = peak of the gap
fig, axes = plt.subplots(1, 3, figsize=(18, 6.5), sharex=True, sharey=True)
for ax, meth in zip(axes, METHODS):
    ax.plot([0, 1], [0, 1], ls=":", color="grey")
    for l in labels:
        g = t[(t["method"] == meth) & (t["label"] == l)].sort_values("cutoff")
        if g.empty: continue
        b = best[(best["method"] == meth) & (best["label"] == l)].iloc[0]
        ax.plot(g["frac_labeled_unknown"], g["frac_unlabeled_unknown"], color=col[l], lw=2.2, label=l)
        ax.scatter(b["frac_labeled_unknown"], b["frac_unlabeled_unknown"], color=col[l], marker="*", s=220, edgecolor="black", zorder=3)
    ax.set_title(meth); ax.set_xlabel("labeled called unknown (lost)"); ax.set_xlim(0, 1); ax.set_ylim(0, 1.02)
    ax.spines[["top", "right"]].set_visible(False)
axes[0].set_ylabel("unlabeled called unknown (caught)")
fig.legend(h, l_, frameon=False, fontsize=13, loc="lower center", ncol=6)
fig.tight_layout(rect=(0, 0.08, 1, 1)); fig.savefig(f"{args.figdir}/cutoff_roc_by_celltype.png", dpi=200); plt.close(fig)
print(best.round(3).to_string())

git = lambda repo, *a: subprocess.run(["git", "-C", repo, *a], capture_output=True, text=True).stdout.strip()
json.dump({"timestamp": datetime.datetime.now().isoformat(timespec="seconds"),
           "git_commit": git(ROOT, "rev-parse", "HEAD"),
           "script_uncommitted_changes": bool(git(ROOT, "status", "--porcelain", "--", os.path.abspath(__file__))),
           "data_version": {"table": args.table, "min_cells": args.min_cells, "eval_branch": git(EVAL_REPO, "rev-parse", "--abbrev-ref", "HEAD"),
                            "eval_commit": git(EVAL_REPO, "rev-parse", "HEAD")},
           "inputs": {args.table: sha(args.table), MAP: sha(MAP)}},
          open(f"{args.outdir}/manifest.json", "w"), indent=1)
