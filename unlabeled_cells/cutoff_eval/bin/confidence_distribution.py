#!/usr/bin/env python
"""Do the classifiers give author-unlabeled cells a lower top-class probability than labeled cells?

Run: part of main.nf (nextflow run main.nf); standalone: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python bin/confidence_distribution.py
Reads the per-cell tables *.unlabeled_cells.*.tsv.gz that the eval-pipeline cutoff test (branch unlabeled-cells-cutoff)
writes per query and reference (confidence = top-class probability, saved for every cell whatever the cutoff). Cells are
pooled over queries, per method and study, in two groups: labeled and author_unlabeled. For each pair writes the
quartiles of confidence, the Kolmogorov-Smirnov distance D between the two distributions, and the AUC, the chance that
a random unlabeled cell has lower confidence than a random labeled cell (0.5 = indistinguishable, 1 = unlabeled cells
always lower). A cutoff can only separate the groups to the degree that AUC exceeds 0.5. Writes confidence_distribution.tsv
(per method and study, plus a pooled "all" row per method), confidence_ecdf.png (empirical CDF of confidence per method and
study), confidence_roc.tsv (fraction of labeled and of unlabeled cells with confidence <= each cutoff, 0 to 1 in steps
of 0.01, per method, pooled over studies; the pipeline calls a cell unknown when confidence <= cutoff), confidence_roc.png
(unlabeled cells caught against labeled cells lost as the cutoff rises, one curve per method) and manifest.json (input sha256s, git commit, data version) to results/mus_musculus/confidence_distribution/, figure to figures/.
"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2] / "lib"))
import paths  # noqa: E402  path roots: config/paths.env
import argparse, glob, os, json, hashlib, datetime, subprocess
import numpy as np, pandas as pd
from scipy.stats import ks_2samp, rankdata
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

RESULTS = f"{paths.NF_RESULTS}/census-map-fixes_with_unlabeled_test/mus_musculus/ratio_native/ref_500/cutoff_0.25"
EVAL_REPO = f"{paths.WORKSPACE}/annotation-benchmark"
METHODS = ["scvi_knn", "scvi_rf", "seurat"]
COLORS = {"labeled": "#1b9e77", "author_unlabeled": "#d95f02"}
MCOLORS = {"scvi_knn": "#1b9e77", "scvi_rf": "#d95f02", "seurat": "#7570b3"}
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ap = argparse.ArgumentParser()
ap.add_argument("--results", default=RESULTS, help="eval-pipeline cutoff dir holding {scvi_knn,scvi_rf,seurat}/")
ap.add_argument("--stage1", default=None, help="annotation-benchmark stage 1 output dir (predictions/<method>/<study>/<ref>/<query>/probs.tsv.gz + "
                "*.obs.relabel.tsv); replaces --results. confidence = max probability, as in utils.py")
ap.add_argument("--outdir", default=f"{ROOT}/results/mus_musculus/confidence_distribution", help="tables + manifest")
ap.add_argument("--figdir", default=f"{ROOT}/results/mus_musculus/confidence_distribution/figures")
args = ap.parse_args()
os.makedirs(args.outdir, exist_ok=True)
os.makedirs(args.figdir, exist_ok=True)


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()


inputs, frames = {}, []
if args.stage1:
    EVAL_REPO = f"{paths.WORKSPACE}/annotation-benchmark"
    for m in METHODS:
        for f in sorted(glob.glob(f"{args.stage1}/predictions/{m}/*/*/*/probs.tsv.gz")):
            o = glob.glob(f"{os.path.dirname(f)}/*.obs.relabel.tsv")
            if len(o) != 1: continue  # still being published
            probs = pd.read_csv(f, sep="\t")
            obs = pd.read_csv(o[0], sep="\t", usecols=["author_unlabeled"])
            assert len(probs) == len(obs), (f, len(probs), len(obs))
            inputs[f], inputs[o[0]] = sha(f), sha(o[0])
            frames.append(pd.DataFrame({"author_unlabeled": obs["author_unlabeled"].values, "confidence": probs.max(axis=1).values})
                          .assign(method=m, study=f.split("/")[-4]))
    inputs[f"{args.stage1}/params.yaml"] = sha(f"{args.stage1}/params.yaml")
else:
    for m in METHODS:
        for f in sorted(glob.glob(f"{args.results}/{m}/*/*/*/unlabeled_qc/*.unlabeled_cells.*.tsv.gz")):
            inputs[f] = sha(f)
            frames.append(pd.read_csv(f, usecols=["author_unlabeled", "confidence"], sep="\t").assign(method=m, study=f.split("/")[-5]))
cells = pd.concat(frames, ignore_index=True)
cells["group"] = np.where(cells["author_unlabeled"].astype(str) == "True", "author_unlabeled", "labeled")


def compare(d):
    a, b = d.loc[d["group"] == "author_unlabeled", "confidence"].values, d.loc[d["group"] == "labeled", "confidence"].values
    if len(a) == 0 or len(b) == 0: return None
    r = rankdata(np.concatenate([a, b]))
    auc = 1 - (r[:len(a)].sum() - len(a) * (len(a) + 1) / 2) / (len(a) * len(b))  # P(unlabeled < labeled), ties count half
    q = lambda x: np.quantile(x, [0.25, 0.5, 0.75])
    return {"n_labeled": len(b), "n_unlabeled": len(a), "labeled_q25": q(b)[0], "labeled_median": q(b)[1], "labeled_q75": q(b)[2],
            "unlabeled_q25": q(a)[0], "unlabeled_median": q(a)[1], "unlabeled_q75": q(a)[2],
            "ks_D": ks_2samp(a, b).statistic, "auc_unlabeled_lower": auc}


rows = []
for (m, s), d in cells.groupby(["method", "study"]):
    r = compare(d)
    if r: rows.append({"method": m, "study": s, **r})
for m, d in cells.groupby("method"):
    rows.append({"method": m, "study": "all", **compare(d)})
tab = pd.DataFrame(rows)
tab.to_csv(f"{args.outdir}/confidence_distribution.tsv", sep="\t", index=False)

studies = sorted(tab.loc[tab["study"] != "all", "study"].unique())  # only studies with both groups; a study with no unlabeled cells has no comparison
plt.rcParams.update({"font.size": 11})
fig, axes = plt.subplots(len(METHODS), len(studies), figsize=(2.6 * len(studies), 8), sharex=True, sharey=True)
for i, m in enumerate(METHODS):
    for j, s in enumerate(studies):
        ax = axes[i, j]
        for g in ["labeled", "author_unlabeled"]:
            x = np.sort(cells.loc[(cells["method"] == m) & (cells["study"] == s) & (cells["group"] == g), "confidence"].values)
            if len(x): ax.step(x, np.arange(1, len(x) + 1) / len(x), where="post", color=COLORS[g], lw=1.8, label=g)
        r = tab[(tab["method"] == m) & (tab["study"] == s)]
        if len(r): ax.text(0.04, 0.9, f"AUC {r['auc_unlabeled_lower'].iloc[0]:.2f}", transform=ax.transAxes, fontsize=10)
        ax.spines[["top", "right"]].set_visible(False); ax.set_xlim(0, 1); ax.set_ylim(0, 1)
        if i == 0: ax.set_title(s, fontsize=10)
        if i == len(METHODS) - 1: ax.set_xlabel("confidence")
        if j == 0: ax.set_ylabel(f"{m}\nfraction of cells")
h, l_ = axes[0, 0].get_legend_handles_labels()
fig.legend(h, l_, frameon=False, loc="lower center", ncol=2)
fig.tight_layout(rect=(0, 0.04, 1, 1)); fig.savefig(f"{args.figdir}/confidence_ecdf.png", dpi=200); plt.close(fig)

# ROC: unlabeled cells caught vs labeled cells lost as the cutoff rises, pooled over studies
grid = np.round(np.arange(0, 1.0001, 0.01), 2)
roc = []
for m in METHODS:
    for g in ["labeled", "author_unlabeled"]:
        c = np.sort(cells.loc[(cells["method"] == m) & (cells["group"] == g), "confidence"].values)
        roc.append(pd.DataFrame({"method": m, "group": g, "cutoff": grid, "n_cells": len(c),
                                 "frac_unknown": np.searchsorted(c, grid, side="right") / len(c)}))
roc = pd.concat(roc).pivot(index=["method", "cutoff"], columns="group", values="frac_unknown").reset_index()
roc = roc.rename(columns={"labeled": "frac_labeled_unknown", "author_unlabeled": "frac_unlabeled_unknown"})
roc.to_csv(f"{args.outdir}/confidence_roc.tsv", sep="\t", index=False)
fig, ax = plt.subplots(figsize=(7.5, 7))
for m in METHODS:
    r = roc[roc["method"] == m]
    auc = tab[(tab["method"] == m) & (tab["study"] == "all")]["auc_unlabeled_lower"].iloc[0]
    ax.plot(r["frac_labeled_unknown"], r["frac_unlabeled_unknown"], color=MCOLORS[m], lw=2.5, label=f"{m} (AUC {auc:.2f})")
    for c in (0.25, 0.5, 0.75):
        t = r[np.isclose(r["cutoff"], c)].iloc[0]
        ax.scatter([t["frac_labeled_unknown"]], [t["frac_unlabeled_unknown"]], s=60, color=MCOLORS[m], edgecolor="black", zorder=3)
        ax.annotate(f"{c:g}", (t["frac_labeled_unknown"], t["frac_unlabeled_unknown"]), xytext=(6, -12), textcoords="offset points", fontsize=10, color=MCOLORS[m])
ax.plot([0, 1], [0, 1], ls=":", color="grey")
ax.set_xlabel("fraction of labeled cells called unknown (lost)")
ax.set_ylabel("fraction of unlabeled cells called unknown (caught)")
ax.set_title("Caught vs lost as the cutoff rises\n(dots: cutoffs 0.25, 0.5, 0.75)")
ax.legend(frameon=False, loc="lower right"); ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout(); fig.savefig(f"{args.figdir}/confidence_roc.png", dpi=200); plt.close(fig)

git = lambda repo, *a: subprocess.run(["git", "-C", repo, *a], capture_output=True, text=True).stdout.strip()
json.dump({"timestamp": datetime.datetime.now().isoformat(timespec="seconds"), "git_commit": git(ROOT, "rev-parse", "HEAD"),
           "script_uncommitted_changes": bool(git(ROOT, "status", "--porcelain", "--", os.path.abspath(__file__))),
           "data_version": {"results_dir": args.stage1 or args.results, "eval_branch": git(EVAL_REPO, "rev-parse", "--abbrev-ref", "HEAD"),
                            "eval_commit": git(EVAL_REPO, "rev-parse", "HEAD")},
           "n_files": len(inputs), "inputs": inputs}, open(f"{args.outdir}/manifest.json", "w"), indent=1)
print(tab[tab["study"] == "all"].round(3).to_string())
