#!/usr/bin/env python
"""Cutoff choice when author-unlabeled cells count as a true "unknown" class.

Run: standalone: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python bin/cutoff_unknown_class_f1.py
Assumption: every dataset has a population of unknown cells (noise or types the authors did not label), so each
author-unlabeled cell has true label "unknown". Reads rebuilt_per_label.tsv and rebuilt_label_metrics.tsv.gz from the
eval-pipeline's scripts/rebuild_cutoff_metrics.py (mouse cutoff 0 run, native unlabeled ratio). Per query, cutoff and
subclass, an unlabeled cell whose top prediction is that subclass and is not called unknown is a false positive for it,
so F1 = 2 tp / (n_true + n_pred + n_unlabeled_pred - n_unlabeled_pred_unknown). The unknown class has
true = unlabeled cells, predicted = called-unknown cells (labeled and unlabeled), tp = unlabeled called unknown.
Scoring follows the pipeline: per query, a subclass counts only where rebuilt_label_metrics f1_score is not NaN
(true cells present and reference support), the unknown class only where the query has unlabeled cells, and F1 is
averaged over queries with NaN skipped. "labeled_only" columns drop the unlabeled false positives and the unknown class,
so they equal the pipeline's labeled-cell scores. Macro F1 per method and cutoff averages per-query macros over the
subclasses (plus unknown for with_unknown). Writes unknown_class_f1_by_method.tsv, unknown_class_f1_by_celltype.tsv
(subclass F1 labeled_only vs with_unknown, and the unknown class F1), best_cutoff_unknown_class.tsv, figures
unknown_class_f1_by_method.png and unknown_class_f1_by_celltype.png, and manifest.json (input sha256s, git commit,
data version). Tables and manifest go to results/cutoff_unknown_class_f1/, figures to figures/.
"""
import argparse, os, json, hashlib, datetime, subprocess
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

REBUILT = "/cosmos/data/nextflow-eval-pipeline/results/census-map-fixes_with_unlabeled_test/mus_musculus/ratio_native/ref_500/cutoff_0/rebuilt_cutoffs"
EVAL_REPO = "/space/grp/rschwartz/rschwartz/nextflow_eval_pipeline-worktrees/census-map-fixes"
MAP = f"{EVAL_REPO}/meta/census_map_mouse_author.tsv"
METHODS = ["scvi_knn", "scvi_rf", "seurat"]
Q = ["method", "study", "reference", "query", "cutoff"]
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ap = argparse.ArgumentParser()
ap.add_argument("--rebuilt", default=REBUILT)
ap.add_argument("--min-cells", type=int, default=500, help="smallest labeled count (all queries pooled) to plot a subclass")
ap.add_argument("--outdir", default=f"{ROOT}/results/cutoff_unknown_class_f1")
ap.add_argument("--figdir", default=f"{ROOT}/results/cutoff_unknown_class_f1/figures")
args = ap.parse_args()
os.makedirs(args.outdir, exist_ok=True)
os.makedirs(args.figdir, exist_ok=True)


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()


pp, lp = f"{args.rebuilt}/rebuilt_per_label.tsv", f"{args.rebuilt}/rebuilt_label_metrics.tsv.gz"
d = pd.read_csv(pp, sep="\t")
lm = pd.read_csv(lp, sep="\t")
lm = lm[lm["key"] == "subclass"][Q + ["label", "f1_score"]]
d = d.merge(lm, how="left", on=Q + ["label"])
valid = d["f1_score"].notna()  # pipeline: true cells present and reference support
d["n_fp_unl"] = d["n_unlabeled_pred"] - d["n_unlabeled_pred_unknown"]
d["f1_labeled_only"] = np.where(valid, 2 * d["tp"] / (d["n_true"] + d["n_pred"]).replace(0, np.nan), np.nan)
d["f1_with_unknown"] = np.where(valid, 2 * d["tp"] / (d["n_true"] + d["n_pred"] + d["n_fp_unl"]).replace(0, np.nan), np.nan)
chk = (d["f1_labeled_only"] - d["f1_score"]).abs().max()
assert chk < 1e-9, f"labeled-only F1 differs from the pipeline's by {chk}"

# unknown class per query and cutoff
un = pd.read_csv(f"{args.rebuilt}/rebuilt_unlabeled_unknown.tsv", sep="\t")
lab_unk = d.groupby(Q, as_index=False)["n_true_unknown"].sum()
un = un.merge(lab_unk, on=Q)
un["f1_unknown"] = np.where(un["n_unlabeled"] > 0,
                            2 * un["n_unlabeled_unknown"] / (un["n_unlabeled"] + un["n_unlabeled_unknown"] + un["n_true_unknown"]), np.nan)

# macro per query, then mean over queries (NaN skipped)
mq = d.groupby(Q, as_index=False)[["f1_labeled_only", "f1_with_unknown"]].mean()
mq = mq.merge(un[Q + ["f1_unknown"]], on=Q)
k = mq["f1_unknown"].notna()
n_sub = d[valid].groupby(Q).size().rename("n_sub").reset_index()
mq = mq.merge(n_sub, on=Q, how="left").fillna({"n_sub": 0})
mq["macro_with_unknown"] = np.where(k, (mq["f1_with_unknown"] * mq["n_sub"] + mq["f1_unknown"].fillna(0)) / (mq["n_sub"] + 1), mq["f1_with_unknown"])
bm = mq.groupby(["method", "cutoff"], as_index=False).agg(
    macro_f1_labeled_only=("f1_labeled_only", "mean"), macro_f1_subclasses_with_unlabeled_fp=("f1_with_unknown", "mean"),
    f1_unknown_class=("f1_unknown", "mean"), macro_f1_with_unknown=("macro_with_unknown", "mean"))
bm.to_csv(f"{args.outdir}/unknown_class_f1_by_method.tsv", sep="\t", index=False)

# per subclass: mean over queries, NaN skipped
bc = d.groupby(["method", "label", "cutoff"], as_index=False).agg(
    f1_labeled_only=("f1_labeled_only", "mean"), f1_with_unknown=("f1_with_unknown", "mean"), n_true=("n_true", "sum"))
bc.to_csv(f"{args.outdir}/unknown_class_f1_by_celltype.tsv", sep="\t", index=False)

# best cutoff: first maximum of the with_unknown score
rows = []
for m, g in bm.groupby("method"):
    g = g.sort_values("cutoff")
    b = g.loc[g["macro_f1_with_unknown"].idxmax()]
    z = g[g["cutoff"] == 0].iloc[0]
    rows.append({"method": m, "scope": "all subclasses + unknown", "best_cutoff": b["cutoff"], "score_at_best": b["macro_f1_with_unknown"],
                 "score_at_cutoff0": z["macro_f1_with_unknown"], "labeled_only_f1_at_best": b["macro_f1_labeled_only"],
                 "labeled_only_f1_at_cutoff0": z["macro_f1_labeled_only"]})
n0 = bc[(bc["cutoff"] == 0) & (bc["method"] == METHODS[0])].set_index("label")["n_true"]
keep = n0[n0 >= args.min_cells].index
for (m, l), g in bc[bc["label"].isin(keep)].groupby(["method", "label"]):
    g = g.sort_values("cutoff")
    b = g.loc[g["f1_with_unknown"].idxmax()]
    z = g[g["cutoff"] == 0].iloc[0]
    rows.append({"method": m, "scope": l, "best_cutoff": b["cutoff"], "score_at_best": b["f1_with_unknown"],
                 "score_at_cutoff0": z["f1_with_unknown"], "labeled_only_f1_at_best": b["f1_labeled_only"],
                 "labeled_only_f1_at_cutoff0": z["f1_labeled_only"]})
pd.DataFrame(rows).to_csv(f"{args.outdir}/best_cutoff_unknown_class.tsv", sep="\t", index=False)

plt.rcParams.update({"font.size": 13})
G, O, P = "#1b9e77", "#d95f02", "#7570b3"
fig, axes = plt.subplots(1, 3, figsize=(18, 5.5), sharey=True)
for ax, m in zip(axes, METHODS):
    g = bm[bm["method"] == m].sort_values("cutoff")
    ax.plot(g["cutoff"], g["macro_f1_labeled_only"], color=G, lw=2.5, label="macro F1, labeled cells only")
    ax.plot(g["cutoff"], g["macro_f1_with_unknown"], color=P, lw=2.5, label="macro F1, unlabeled cells as 'unknown'")
    ax.plot(g["cutoff"], g["f1_unknown_class"], color=O, lw=2.5, ls="--", label="F1 of the unknown class")
    b = g.loc[g["macro_f1_with_unknown"].idxmax()]
    ax.plot(b["cutoff"], b["macro_f1_with_unknown"], "*", color=P, ms=16, mec="k")
    ax.set_title(m); ax.set_xlabel("probability cutoff"); ax.set_xlim(0, g["cutoff"].max()); ax.set_ylim(0, 1)
    ax.spines[["top", "right"]].set_visible(False)
axes[0].set_ylabel("F1 score")
h, l_ = axes[0].get_legend_handles_labels()
fig.legend(h, l_, frameon=False, fontsize=12, loc="lower center", ncol=3)
fig.tight_layout(rect=(0, 0.08, 1, 1)); fig.savefig(f"{args.figdir}/unknown_class_f1_by_method.png", dpi=200); plt.close(fig)

cmap = pd.read_csv(MAP, sep="\t").drop_duplicates("subclass").set_index("subclass")["class"]
labels = sorted(keep, key=lambda l: (cmap.get(l, l), l))
tab = plt.get_cmap("tab20"); col = {l: tab(i % 20) for i, l in enumerate(labels)}
fig, axes = plt.subplots(len(METHODS), 1, figsize=(9, 13), sharex=True)
for ax, m in zip(axes, METHODS):
    for l in labels:
        g = bc[(bc["method"] == m) & (bc["label"] == l)].sort_values("cutoff")
        ax.plot(g["cutoff"], g["f1_with_unknown"], color=col[l], lw=1.8, label=l)
        b = g.loc[g["f1_with_unknown"].idxmax()]
        ax.plot(b["cutoff"], b["f1_with_unknown"], "*", color=col[l], ms=11, mec="k", mew=0.5)
    ax.set_title(m); ax.set_ylabel("subclass F1, unlabeled as 'unknown'"); ax.set_ylim(0, 1)
    ax.spines[["top", "right"]].set_visible(False)
axes[-1].set_xlabel("probability cutoff")
h, l_ = axes[0].get_legend_handles_labels()
fig.legend(h, l_, frameon=False, fontsize=10, loc="lower center", ncol=5)
fig.tight_layout(rect=(0, 0.07, 1, 1)); fig.savefig(f"{args.figdir}/unknown_class_f1_by_celltype.png", dpi=200); plt.close(fig)

git = lambda repo, *a: subprocess.run(["git", "-C", repo, *a], capture_output=True, text=True).stdout.strip()
json.dump({"timestamp": datetime.datetime.now().isoformat(timespec="seconds"),
           "git_commit": git(ROOT, "rev-parse", "HEAD"),
           "script_uncommitted_changes": bool(git(ROOT, "status", "--porcelain", "--", os.path.abspath(__file__))),
           "data_version": {"rebuilt_dir": args.rebuilt, "eval_branch": git(EVAL_REPO, "rev-parse", "--abbrev-ref", "HEAD"),
                            "eval_commit": git(EVAL_REPO, "rev-parse", "HEAD"), "min_cells": args.min_cells,
                            "labeled_only_vs_pipeline_max_absdiff": float(chk)},
           "inputs": {pp: sha(pp), lp: sha(lp), f"{args.rebuilt}/rebuilt_unlabeled_unknown.tsv": sha(f"{args.rebuilt}/rebuilt_unlabeled_unknown.tsv"),
                      MAP: sha(MAP), f"{args.rebuilt}/manifest.json": sha(f"{args.rebuilt}/manifest.json")}},
          open(f"{args.outdir}/manifest.json", "w"), indent=1)
print(pd.DataFrame(rows).query("scope.str.startswith('all')").to_string())
