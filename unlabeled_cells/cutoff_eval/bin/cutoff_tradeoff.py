#!/usr/bin/env python
"""What does raising the probability cutoff buy and cost? Macro F1 of labeled cells vs unknown rates of both groups.

Run: standalone: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python bin/cutoff_tradeoff.py
Reads rebuilt_metrics.tsv and rebuilt_unlabeled_unknown.tsv written by the eval-pipeline's
scripts/rebuild_cutoff_metrics.py (metrics rebuilt at each cutoff from the mouse cutoff 0 run; it reproduces the
real cutoff 0.25 run exactly). Writes cutoff_tradeoff.tsv (per method and cutoff: mean macro F1 over queries at
--key, pooled unknown fraction of labeled and of author-unlabeled cells), cutoff_tradeoff.png, and manifest.json
(input sha256s, git commit, data version). Tables and manifest go to results/mus_musculus/cutoff_tradeoff/, the figure to figures/.
"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2] / "lib"))
import paths  # noqa: E402  path roots: config/paths.env
import argparse, os, json, hashlib, datetime, subprocess
import pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

REBUILT = f"{paths.NF_RESULTS}/census-map-fixes_with_unlabeled_test/mus_musculus/ratio_native/ref_500/cutoff_0/rebuilt_cutoffs"
EVAL_REPO = f"{paths.WORKSPACE}/annotation-benchmark"
METHODS = ["scvi_knn", "scvi_rf", "seurat"]
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ap = argparse.ArgumentParser()
ap.add_argument("--rebuilt", default=REBUILT)
ap.add_argument("--key", default="subclass", help="label level for F1")
ap.add_argument("--outdir", default=f"{ROOT}/results/mus_musculus/cutoff_tradeoff")
ap.add_argument("--figdir", default=f"{ROOT}/results/mus_musculus/cutoff_tradeoff/figures")
args = ap.parse_args()
os.makedirs(args.outdir, exist_ok=True)
os.makedirs(args.figdir, exist_ok=True)


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()


mp, up = f"{args.rebuilt}/rebuilt_metrics.tsv", f"{args.rebuilt}/rebuilt_unlabeled_unknown.tsv"
m = pd.read_csv(mp, sep="\t")
u = pd.read_csv(up, sep="\t")
m = m[m["key"] == args.key]
f1 = m.groupby(["method", "cutoff"]).agg(queries=("query", "size"), mean_macro_f1=("macro_f1", "mean"),
                                         n_labeled=("n_labeled", "sum"), n_labeled_unknown=("n_labeled_unknown", "sum"))
f1["frac_labeled_unknown"] = f1["n_labeled_unknown"] / f1["n_labeled"]
un = u.groupby(["method", "cutoff"]).agg(n_unlabeled=("n_unlabeled", "sum"), n_unlabeled_unknown=("n_unlabeled_unknown", "sum"))
un["frac_unlabeled_unknown"] = un["n_unlabeled_unknown"] / un["n_unlabeled"]
t = f1.join(un).reset_index()
t.to_csv(f"{args.outdir}/cutoff_tradeoff.tsv", sep="\t", index=False)

plt.rcParams.update({"font.size": 14})
fig, axes = plt.subplots(1, 3, figsize=(18, 5.5), sharey=True)
for ax, meth in zip(axes, METHODS):
    d = t[t["method"] == meth]
    ax.plot(d["cutoff"], d["mean_macro_f1"], color="#1b9e77", lw=2.5, label=f"macro F1, labeled ({args.key})")
    ax.plot(d["cutoff"], d["frac_labeled_unknown"], color="#1b9e77", lw=2.5, ls="--", label="labeled called unknown")
    ax.plot(d["cutoff"], d["frac_unlabeled_unknown"], color="#d95f02", lw=2.5, label="unlabeled called unknown")
    ax.set_title(meth); ax.set_xlabel("probability cutoff"); ax.set_xlim(0, d["cutoff"].max())
    ax.spines[["top", "right"]].set_visible(False)
axes[0].set_ylim(0, 1); axes[0].set_ylabel("score or fraction of cells")
h, l = axes[0].get_legend_handles_labels()
fig.legend(h, l, frameon=False, fontsize=13, loc="lower center", ncol=3)
fig.tight_layout(rect=(0, 0.07, 1, 1)); fig.savefig(f"{args.figdir}/cutoff_tradeoff.png", dpi=200); plt.close(fig)
print(t.round(3).to_string())

git = lambda repo, *a: subprocess.run(["git", "-C", repo, *a], capture_output=True, text=True).stdout.strip()
json.dump({"timestamp": datetime.datetime.now().isoformat(timespec="seconds"),
           "git_commit": git(ROOT, "rev-parse", "HEAD"),
           "script_uncommitted_changes": bool(git(ROOT, "status", "--porcelain", "--", os.path.abspath(__file__))),
           "data_version": {"rebuilt_dir": args.rebuilt, "eval_branch": git(EVAL_REPO, "rev-parse", "--abbrev-ref", "HEAD"),
                            "eval_commit": git(EVAL_REPO, "rev-parse", "HEAD"), "key": args.key},
           "inputs": {mp: sha(mp), up: sha(up), f"{args.rebuilt}/manifest.json": sha(f"{args.rebuilt}/manifest.json")}},
          open(f"{args.outdir}/manifest.json", "w"), indent=1)
