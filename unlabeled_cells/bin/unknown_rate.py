#!/usr/bin/env python
"""How many author-unlabeled cells does the classifier probability cutoff call "unknown"?

Run: part of main.nf (nextflow run main.nf); standalone: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python bin/unknown_rate.py
Reads the unlabeled_qc/ tables that the eval-pipeline cutoff test (branch unlabeled-cells-cutoff) writes per
query and reference: *.unlabeled_unknown_rate.<cutoff>.tsv.gz (n_unknown per group) and
*.unlabeled_cells.<cutoff>.tsv.gz (per-cell confidence). Groups are "labeled" (author-labeled) and
"author_unlabeled". Writes unknown_rate_by_method.tsv, unknown_rate_by_study.tsv, cutoff_sweep.tsv
(unknown fraction of each group at every cutoff, from the per-cell confidence), matched_labeled_rate.tsv
(unlabeled cells caught when at most 1% and 5% of labeled cells are lost, per method), youden_cutoff.tsv (the cutoff
maximising caught minus lost, per method), the figures
unknown_rate_by_method.png, unknown_rate_by_study.png and unknown_rate_roc.png, and input sha256s, git commit and
data version to manifest.json. Tables and manifest go to results/eval_cutoff/unknown_rate/, figures to <outdir>/figures/.
"""
import argparse, glob, os, subprocess, json, hashlib, datetime
import pandas as pd, numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

RESULTS = "/cosmos/data/nextflow-eval-pipeline/results/census-map-fixes_with_unlabeled_test/mus_musculus/ratio_native/ref_500/cutoff_0.25"
EVAL_REPO = "/space/grp/rschwartz/rschwartz/nextflow_eval_pipeline-worktrees/census-map-fixes"  # code that made RESULTS
STUDIES = ["GSE124952", "GSE181021.2", "GSE185454", "GSE199460.2", "GSE214244.1", "GSE247339.1", "GSE247339.2"]
METHODS = ["scvi_knn", "scvi_rf", "seurat"]
GROUPS = ["labeled", "author_unlabeled"]
COLORS = {"labeled": "#1b9e77", "author_unlabeled": "#d95f02"}
MCOLORS = {"scvi_knn": "#1b9e77", "scvi_rf": "#d95f02", "seurat": "#7570b3"}
MATCH_RATES = [0.01, 0.05]  # largest share of labeled cells we accept losing to "unknown"
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ap = argparse.ArgumentParser()
ap.add_argument("--results", default=RESULTS, help="eval-pipeline cutoff dir holding {scvi_knn,scvi_rf,seurat}/")
ap.add_argument("--outdir", default=f"{ROOT}/results/eval_cutoff/unknown_rate", help="tables + manifest")
ap.add_argument("--figdir", default=f"{ROOT}/results/eval_cutoff/unknown_rate/figures")
args = ap.parse_args()
OUT, FIG = args.outdir, args.figdir
os.makedirs(OUT, exist_ok=True)
os.makedirs(FIG, exist_ok=True)


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()


inputs = {}


def read_all(pattern, **kw):
    """Concatenate every unlabeled_qc table matching pattern; method comes from the path."""
    frames = []
    for m in METHODS:
        for f in sorted(glob.glob(f"{args.results}/{m}/*/*/*/unlabeled_qc/{pattern}")):
            inputs[f] = {"sha256": sha(f), "mtime": datetime.datetime.fromtimestamp(os.path.getmtime(f)).isoformat(timespec="seconds")}
            frames.append(pd.read_csv(f, sep="\t", **kw).assign(method=m))
    return pd.concat(frames, ignore_index=True)


rates = read_all("*.unlabeled_unknown_rate.*.tsv.gz")
cells = read_all("*.unlabeled_cells.*.tsv.gz", dtype={"sample_id": str, "cell_id": str})
cells["group"] = np.where(cells["author_unlabeled"].astype(str) == "True", "author_unlabeled", "labeled")
cutoffs = rates["cutoff"].unique()
assert len(cutoffs) == 1, f"mixed cutoffs in {args.results}: {cutoffs}"
CUTOFF = float(cutoffs[0])

# which comparison did the pipeline use? check against its own predicted_unknown flag
conf = cells["confidence"].values
mismatch = {"<": int(((conf < CUTOFF) != cells["predicted_unknown"].values).sum()),
            "<=": int(((conf <= CUTOFF) != cells["predicted_unknown"].values).sum())}
RULE = min(mismatch, key=mismatch.get)
print("unknown rule check (cells disagreeing with predicted_unknown):", mismatch, "-> using", RULE)

# table 1 and 2: rates from the pipeline's own counts
def pooled(keys):
    t = rates.groupby(keys + ["group"], sort=False).agg(queries=("query", "nunique"), n_cells=("n_cells", "sum"),
                                                         n_unknown=("n_unknown", "sum")).reset_index()
    t["frac_unknown"] = t["n_unknown"] / t["n_cells"]
    return t


by_method = pooled(["method"])
by_study = pooled(["method", "study"])
by_method.to_csv(f"{OUT}/unknown_rate_by_method.tsv", sep="\t", index=False)
by_study.to_csv(f"{OUT}/unknown_rate_by_study.tsv", sep="\t", index=False)

# table 3: unknown fraction at every cutoff, from the per-cell confidence
grid = np.round(np.arange(0, 1.0001, 0.01), 2)
sweep = []
for (m, g), d in cells.groupby(["method", "group"]):
    c = np.sort(d["confidence"].values)
    n_unknown = np.searchsorted(c, grid, side="left" if RULE == "<" else "right")
    sweep.append(pd.DataFrame({"method": m, "group": g, "cutoff": grid, "n_cells": len(c), "n_unknown": n_unknown,
                               "frac_unknown": n_unknown / len(c)}))
sweep = pd.concat(sweep, ignore_index=True)
sweep.to_csv(f"{OUT}/cutoff_sweep.tsv", sep="\t", index=False)

# table 4: the highest cutoff that keeps labeled losses under each rate, and what it catches
rows = []
for m in METHODS:
    w = sweep[sweep["method"] == m].pivot(index="cutoff", columns="group", values="frac_unknown")
    for r in MATCH_RATES:
        ok = w[w["labeled"] <= r]
        c = ok.index.max()
        rows.append({"method": m, "max_labeled_loss": r, "cutoff": c, "frac_labeled_unknown": ok.loc[c, "labeled"],
                     "frac_unlabeled_unknown": ok.loc[c, "author_unlabeled"]})
matched = pd.DataFrame(rows)
matched.to_csv(f"{OUT}/matched_labeled_rate.tsv", sep="\t", index=False)

# table 5: Youden's J per method, the cutoff that maximises caught - lost (the ROC knee)
rows = []
for m in METHODS:
    w = sweep[sweep["method"] == m].pivot(index="cutoff", columns="group", values="frac_unknown")
    j = w["author_unlabeled"] - w["labeled"]
    c = j.idxmax()
    rows.append({"method": m, "youden_cutoff": c, "youden_j": j.loc[c], "frac_labeled_unknown": w.loc[c, "labeled"],
                 "frac_unlabeled_unknown": w.loc[c, "author_unlabeled"]})
youden = pd.DataFrame(rows)
youden.to_csv(f"{OUT}/youden_cutoff.tsv", sep="\t", index=False)

# figure 1: pooled unknown fraction per method, at the cutoff the pipeline ran with
plt.rcParams.update({"font.size": 14})
fig, ax = plt.subplots(figsize=(8, 5.5))
w = 0.38
for off, g in ((-w / 2, "labeled"), (w / 2, "author_unlabeled")):
    t = by_method[by_method["group"] == g].set_index("method").loc[METHODS]
    bars = ax.bar(np.arange(len(METHODS)) + off, t["frac_unknown"], w, color=COLORS[g], label=g.replace("_", " "))
    for b, v in zip(bars, t["frac_unknown"]):
        ax.text(b.get_x() + b.get_width() / 2, v, f"{v:.1%}", ha="center", va="bottom", fontsize=12)
ax.set_xticks(np.arange(len(METHODS))); ax.set_xticklabels(METHODS)
ax.set_ylabel("fraction of cells called unknown"); ax.set_ylim(0, ax.get_ylim()[1] * 1.08)
ax.set_title(f"Unknown rate at cutoff {CUTOFF:g}, all queries pooled")
ax.legend(frameon=False); ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout(); fig.savefig(f"{FIG}/unknown_rate_by_method.png", dpi=200); plt.close(fig)

# figure 2: same, per study (one panel per method)
fig, axes = plt.subplots(1, len(METHODS), figsize=(18, 5.5), sharey=True)
x = np.arange(len(STUDIES))
for ax, m in zip(axes, METHODS):
    for off, g in ((-w / 2, "labeled"), (w / 2, "author_unlabeled")):
        t = by_study[(by_study["method"] == m) & (by_study["group"] == g)].set_index("study").reindex(STUDIES)
        ax.bar(x + off, t["frac_unknown"], w, color=COLORS[g], label=g.replace("_", " "))
    ax.set_xticks(x); ax.set_xticklabels(STUDIES, rotation=40, ha="right"); ax.set_title(m)
    ax.spines[["top", "right"]].set_visible(False)
axes[0].set_ylabel("fraction of cells called unknown"); axes[0].legend(frameon=False)
fig.suptitle(f"Unknown rate per study at cutoff {CUTOFF:g}", fontsize=16)
fig.tight_layout(); fig.savefig(f"{FIG}/unknown_rate_by_study.png", dpi=200); plt.close(fig)

# figure 3: unlabeled caught vs labeled lost as the cutoff moves (one curve per method)
fig, ax = plt.subplots(figsize=(7.5, 7))
for m in METHODS:
    w_ = sweep[sweep["method"] == m].pivot(index="cutoff", columns="group", values="frac_unknown")
    ax.plot(w_["labeled"], w_["author_unlabeled"], color=MCOLORS[m], lw=2.5, label=m)
    at = w_.loc[CUTOFF]
    ax.scatter([at["labeled"]], [at["author_unlabeled"]], marker="*", s=260, color=MCOLORS[m], edgecolor="black", zorder=3)
    yj = youden.set_index("method").loc[m]
    ax.scatter([yj["frac_labeled_unknown"]], [yj["frac_unlabeled_unknown"]], marker="o", s=110, color=MCOLORS[m],
               edgecolor="black", zorder=3)
    ax.annotate(f"{yj['youden_cutoff']:.2f}", (yj["frac_labeled_unknown"], yj["frac_unlabeled_unknown"]),
                xytext=(8, -14), textcoords="offset points", fontsize=12, color=MCOLORS[m])
ax.plot([0, 1], [0, 1], ls=":", color="grey")
ax.set_xlabel("fraction of labeled cells called unknown (lost)")
ax.set_ylabel("fraction of unlabeled cells called unknown (caught)")
ax.set_title("Caught vs lost as the cutoff rises\n(star: cutoff run; circle: Youden's J cutoff)")
ax.legend(frameon=False, loc="lower right"); ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout(); fig.savefig(f"{FIG}/unknown_rate_roc.png", dpi=200); plt.close(fig)

print(by_method.round(4).to_string()); print(matched.round(4).to_string()); print(youden.round(4).to_string())

# provenance: code from git (this repo and the eval-pipeline branch that produced the inputs), inputs by sha256
git = lambda repo, *a: subprocess.run(["git", "-C", repo, *a], capture_output=True, text=True).stdout.strip()
extra = {p: sha(p) for p in (f"{args.results}/params.yaml", f"{args.results}/trace.txt") if os.path.exists(p)}
manifest = {
    "timestamp": datetime.datetime.now().isoformat(timespec="seconds"),
    "git_commit": git(ROOT, "rev-parse", "HEAD"),
    "script_uncommitted_changes": bool(git(ROOT, "status", "--porcelain", "--", os.path.abspath(__file__))),
    "data_version": {"results_dir": args.results, "eval_branch": git(EVAL_REPO, "rev-parse", "--abbrev-ref", "HEAD"),
                     "eval_commit": git(EVAL_REPO, "rev-parse", "HEAD"), "cutoff": CUTOFF},
    "unknown_rule": {"comparison": RULE, "cells_disagreeing_with_predicted_unknown": mismatch},
    "n_files": len(inputs),
    "inputs": {**extra, **{k: v["sha256"] for k, v in inputs.items()}},
    "input_mtimes": {k: v["mtime"] for k, v in inputs.items()},
}
json.dump(manifest, open(f"{OUT}/manifest.json", "w"), indent=1)
