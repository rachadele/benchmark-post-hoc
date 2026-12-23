#!/usr/bin/env python
"""Does the confidence gap between labeled and unlabeled cells follow the QC difference between them?

Run: part of main.nf (nextflow run main.nf); standalone: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python bin/auc_vs_qc.py --table <confidence_distribution.tsv> --qc <qc_labeled_vs_unlabeled_by_study.tsv>
Joins, per study, the AUC from confidence_distribution.tsv (chance that an unlabeled cell has lower confidence than a
labeled cell, one value per method) with the QC of the same cells from mask-annotation-overlap
(qc_labeled_vs_unlabeled_by_study.tsv). The QC measures are absolute shifts, so a change in either direction counts
the same (authors may have dropped low and high count cells): |log2(median UMI of unlabeled / labeled cells)|, the same
for detected genes, and |median percent mitochondrial reads of unlabeled minus labeled cells|. Writes auc_vs_qc.tsv (one
row per method and study), auc_vs_qc_correlation.tsv (Pearson r and Spearman rho with p values, and n studies, per method
and QC measure), auc_vs_qc.png (AUC against each absolute shift, one row per measure, one panel per method, one point per
study, with the least-squares line and the correlations) and manifest.json (input sha256s, git commit) to --outdir, figure to --figdir.
"""
import argparse, os, json, hashlib, datetime, subprocess
import numpy as np, pandas as pd
from scipy.stats import spearmanr, pearsonr
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

METHODS = ["scvi_knn", "scvi_rf", "seurat"]
MCOLORS = {"scvi_knn": "#1b9e77", "scvi_rf": "#d95f02", "seurat": "#7570b3"}
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ap = argparse.ArgumentParser()
ap.add_argument("--table", default=f"{ROOT}/results/mus_musculus/confidence_distribution/confidence_distribution.tsv")
ap.add_argument("--qc", default="/space/grp/rschwartz/rschwartz/benchmark-post-hoc/note05_unlabeled_qc/unlabeled_cells/qc_mask_overlap/results/mus_musculus/qc_labeled_vs_unlabeled/qc_labeled_vs_unlabeled_by_study.tsv")
ap.add_argument("--outdir", default=f"{ROOT}/results/mus_musculus/auc_vs_qc")
ap.add_argument("--figdir", default=f"{ROOT}/results/mus_musculus/auc_vs_qc/figures")
args = ap.parse_args()
os.makedirs(args.outdir, exist_ok=True)
os.makedirs(args.figdir, exist_ok=True)


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()


auc = pd.read_csv(args.table, sep="\t")
auc = auc[auc["study"] != "all"][["method", "study", "n_labeled", "n_unlabeled", "auc_unlabeled_lower", "ks_D"]]
qc = pd.read_csv(args.qc, sep="\t")
qc["umi_ratio"] = qc["umi_median_unlabeled"] / qc["umi_median_labeled"]
qc["genes_ratio"] = qc["genes_median_unlabeled"] / qc["genes_median_labeled"]
qc["mito_diff"] = qc["pct_mito_median_unlabeled"] - qc["pct_mito_median_labeled"]  # percentage points; a difference because mito can be near 0
# absolute versions count a shift in either direction the same (authors may have dropped both low and high count cells)
qc["umi_abs_log2"] = np.abs(np.log2(qc["umi_ratio"]))
qc["genes_abs_log2"] = np.abs(np.log2(qc["genes_ratio"]))
qc["mito_abs_diff"] = qc["mito_diff"].abs()
d = auc.merge(qc[["study", "umi_median_labeled", "umi_median_unlabeled", "umi_abs_log2", "genes_abs_log2", "mito_abs_diff"]], on="study", how="inner")
assert d["study"].nunique() == auc["study"].nunique(), f"studies without QC: {set(auc['study']) - set(qc['study'])}"
d.to_csv(f"{args.outdir}/auc_vs_qc.tsv", sep="\t", index=False)

rows = []
for m in METHODS:
    g = d[d["method"] == m]
    for c in ["umi_abs_log2", "genes_abs_log2", "mito_abs_diff"]:
        gc = g.dropna(subset=[c])  # rerun_ling_na: Ling-2024 has no chrM genes, so no % mito
        r = spearmanr(gc[c], gc["auc_unlabeled_lower"])
        pr = pearsonr(gc[c], gc["auc_unlabeled_lower"])
        rows.append({"method": m, "qc_measure": c, "spearman_rho": r.statistic, "p_value": r.pvalue,
                     "pearson_r": pr.statistic, "pearson_p_value": pr.pvalue, "n_studies": len(gc)})
pd.DataFrame(rows).to_csv(f"{args.outdir}/auc_vs_qc_correlation.tsv", sep="\t", index=False)

plt.rcParams.update({"font.size": 12})
PANELS = ["scvi_rf", "scvi_knn", "seurat"]  # scvi_rf first
ABSOLUTE = [("umi_abs_log2", "|log2(median UMI, unlabeled / labeled cells)|\n(0 = same, higher = further from labeled in either direction)"),
            ("genes_abs_log2", "|log2(median genes detected, unlabeled / labeled cells)|\n(0 = same, higher = further from labeled in either direction)"),
            ("mito_abs_diff", "|median % mito, unlabeled minus labeled cells|\n(0 = same, higher = further from labeled in either direction)")]


def plot(qcs, fname):
    fig, axes = plt.subplots(len(qcs), len(PANELS), figsize=(16, 5.2 * len(qcs)), sharey=True, sharex="row")
    for i, (qc_col, xlab) in enumerate(qcs):
        for j, m in enumerate(PANELS):
            ax = axes[i, j]
            g = d[d["method"] == m].dropna(subset=[qc_col])  # rerun_ling_na: no % mito for Ling-2024
            ax.axhline(0.5, ls=":", color="grey")
            ax.scatter(g[qc_col], g["auc_unlabeled_lower"], s=70, color=MCOLORS[m], edgecolor="black", zorder=3)
            slope, icpt = np.polyfit(g[qc_col], g["auc_unlabeled_lower"], 1)  # least-squares line, to show the trend
            xs = np.array([g[qc_col].min(), g[qc_col].max()])
            ax.plot(xs, slope * xs + icpt, color=MCOLORS[m], lw=2, alpha=0.8, zorder=2)
            for r in g.itertuples():
                ax.annotate(r.study, (getattr(r, qc_col), r.auc_unlabeled_lower), xytext=(5, 4), textcoords="offset points", fontsize=9)
            rho = [x for x in rows if x["method"] == m and x["qc_measure"] == qc_col][0]
            if i == 0: ax.set_title(m, fontsize=13)
            ax.text(0.03, 0.97, f"Pearson r = {rho['pearson_r']:.2f}, p = {rho['pearson_p_value']:.3g}\nSpearman rho = {rho['spearman_rho']:.2f}, p = {rho['p_value']:.3g}\nn = {rho['n_studies']} studies", transform=ax.transAxes,
                    ha="left", va="top", fontsize=12, bbox=dict(boxstyle="round", fc="white", ec="grey"))
            ax.set_xlabel(xlab, fontsize=11); ax.tick_params(labelbottom=True)
            if j == 0: ax.set_ylabel("AUC\n(0.5 = no confidence gap)", fontsize=11)
            ax.spines[["top", "right"]].set_visible(False)
    axes[0, 0].set_ylim(0.45, 1)
    fig.tight_layout(); fig.savefig(f"{args.figdir}/{fname}", dpi=200); plt.close(fig)


plot(ABSOLUTE, "auc_vs_qc.png")

git = lambda repo, *a: subprocess.run(["git", "-C", repo, *a], capture_output=True, text=True).stdout.strip()
json.dump({"timestamp": datetime.datetime.now().isoformat(timespec="seconds"), "git_commit": git(ROOT, "rev-parse", "HEAD"),
           "script_uncommitted_changes": bool(git(ROOT, "status", "--porcelain", "--", os.path.abspath(__file__))),
           "data_version": {"qc_table": args.qc, "qc_repo_commit": git(os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(args.qc)))), "rev-parse", "HEAD")},
           "inputs": {args.table: sha(args.table), args.qc: sha(args.qc)}}, open(f"{args.outdir}/manifest.json", "w"), indent=1)
print(pd.DataFrame(rows).round(3).to_string())
