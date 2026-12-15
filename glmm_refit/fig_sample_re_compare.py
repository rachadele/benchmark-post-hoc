"""Forest plot: every Figure 2 odds-ratio contrast from the published model (grey) and the model with a
sample random effect (colour), human H0 vs H2 and mouse M0 vs M1, from contrasts_compare.tsv.

Rows: 2D covariates (disease/treatment, female/male, region match), 2B method pairs, 2D subsampling,
threshold (Seurat at cutoff 0.25/0.5/0.75 vs 0; main-effect coefficient, Wald CI; the lower cutoffs are
~1 in every fit) and the six 2E within-reference method pairs per species with the largest change in
log odds ratio (any star change is always included). Stars (Figure 2 thresholds) are printed at the right:
published | with sample effect. Colour for the refit: #332288 from manuscript_palette.tsv (the figure has
no study or classifier dimension). Usage: python -I fig_sample_re_compare.py
"""
import os, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

HERE = os.path.dirname(os.path.abspath(__file__))
PAL = pd.read_csv("/space/grp/rschwartz/rschwartz/benchmark-post-hoc/manuscript_palette.tsv", sep="\t", comment=None)
REFIT_COL = PAL.query("level == 'study' and label == '2'").hex.iloc[0]
GREY = "#8C8C8C"
M = {"seurat": "Seurat", "scvi_rf": "RF", "scvi_knn": "kNN"}
REF = {"Dissection Angular gyrus AnG": "AnG", "Dissection Anterior cingulate cortex ACC": "ACC",
       "Dissection Dorsolateral prefrontal cortex DFC": "DFC", "Dissection Primary auditory cortexA1": "A1",
       "Dissection Primary somatosensory cortex S1": "S1", "Dissection Primary visual cortexV1": "V1",
       "Human Multiple Cortical Areas SMART-seq": "SMART-seq",
       "Whole Taxonomy - DLPFC Seattle Alzheimers Disease Atlas SEA-AD": "SEA-AD DLPFC",
       "Whole Taxonomy - MTG Seattle Alzheimers Disease Atlas SEA-AD": "SEA-AD MTG",
       "Whole Taxonomy / DLPFC Seattle Alzheimers Disease Atlas SEA-AD": "SEA-AD DLPFC",
       "Whole Taxonomy / MTG Seattle Alzheimers Disease Atlas SEA-AD": "SEA-AD MTG",
       "Single-nucleus transcriptome data from the dlPFC": "dlPFC snRNA", "whole cortex": "Aggregated",
       "An integrated transcriptomic and epigenomic atlas of mouse primary motor cortex cell types": "Motor ctx",
       "Single-cell RNA-seq for all cortical  hippocampal regions 10x": "Ctx&Hip 10x",
       "Single-cell RNA-seq for all cortical  hippocampal regions SMART-Seq v4": "Ctx&Hip SSv4"}

cc = pd.read_csv(f"{HERE}/contrasts_compare.tsv", sep="\t")
cc = cc[cc.scale == "odds_ratio"].copy()


def label(r):
    c = r.contrast
    if r.factor.startswith("Reference"):
        a = pd.Series([c]).str.extract(r"^\(?(.+?) (seurat|scvi_rf|scvi_knn)\)? / \(?(.+?) (seurat|scvi_rf|scvi_knn)\)?$").iloc[0]
        return f"{REF.get(a[0], a[0])}: {M[a[1]]} / {M[a[3]]}"
    if r.factor == "Method":
        a, b = c.split(" / ")
        return f"{M[a]} / {M[b]}"
    if r.factor.startswith("Threshold"):
        return "Seurat " + c.replace("cutoff ", "")
    if r.factor == "Subsampling":
        return "Ref. size " + c.replace("subsample_ref", "")
    if r.factor == "Region match":
        return "Region match: no / yes"
    return c[0].upper() + c[1:]


def rows(org):
    d = cc[cc.organism == org].copy()
    d = d[~d.contrast.str.contains("None")]
    d = d[~(d.factor.str.startswith("Threshold") & ~d.contrast.str.match(r"cutoff 0\.(25|5|75) "))]
    e = d[d.factor.str.startswith("Reference")].copy()
    e["chg"] = (np.log(e.est_refit) - np.log(e.est_base)).abs()
    keep = e[e.star_change].index.union(e.sort_values("chg", ascending=False).index[:6])
    e = e.loc[keep].sort_values("chg", ascending=False)
    order = ["Disease/Treatment", "Sex", "Region match", "Method", "Subsampling", "Threshold (Seurat, cutoff vs 0)"]
    d = pd.concat([d[d.factor == f] for f in order] + [e.drop(columns="chg")])
    d["label"] = d.apply(label, axis=1)
    return d.reset_index(drop=True)


plt.rcParams.update({"font.size": 15, "font.family": "DejaVu Sans"})
data = {o: rows(o) for o in ("human", "mouse")}
n = max(len(v) for v in data.values())
fig, axes = plt.subplots(1, 2, figsize=(15, 0.5 * n + 2.2), dpi=200)
for ax, (org, d) in zip(axes, data.items()):
    y = (n - 1 - np.arange(len(d))).astype(float)
    off = 0.17
    for col, sfx, dy in ((GREY, "base", off), (REFIT_COL, "refit", -off)):
        ax.errorbar(d[f"est_{sfx}"], y + dy, xerr=[d[f"est_{sfx}"] - d[f"lo_{sfx}"], d[f"hi_{sfx}"] - d[f"est_{sfx}"]],
                    fmt="o", ms=5, color=col, ecolor=col, elinewidth=1.6, capsize=0)
    ax.axvline(1, color="black", lw=0.8, ls=":")
    ax.set_xscale("log")
    ax.set_xticks([0.5, 0.7, 1, 1.4, 2], ["0.5", "0.7", "1", "1.4", "2"])
    ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    ax.set_yticks(y, d.label)
    ax.set_ylim(-0.7, n - 0.3)
    groups = d.factor.where(~d.factor.str.startswith("Reference"), "2E")
    for i in np.where(groups.values[1:] != groups.values[:-1])[0]:
        ax.axhline(y[i] - 0.5, color="#D0D0D0", lw=0.8)
    for yi, (sb, sr, ch) in zip(y, d[["star_base", "star_refit", "star_change"]].values):
        kw = dict(transform=ax.get_yaxis_transform(), va="center", fontsize=15)
        ax.text(1.03, yi, sb, color=GREY, ha="left", **kw)
        ax.text(1.2, yi, sr, color=REFIT_COL, ha="left", fontweight="bold" if ch else "normal", **kw)
    ax.text(1.03, 1.0, "pub.", transform=ax.transAxes, color=GREY, fontsize=14, va="bottom")
    ax.text(1.2, 1.0, "+sample", transform=ax.transAxes, color=REFIT_COL, fontsize=14, va="bottom")
    ax.set_title(org.capitalize(), fontsize=17, fontweight="bold", pad=14)
    ax.set_xlabel("Odds ratio (95% CI, log scale)", fontsize=16)
    ax.tick_params(axis="both", labelsize=15)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
h = [Line2D([], [], color=GREY, marker="o", lw=1.6, label="Published model (study effect)"),
     Line2D([], [], color=REFIT_COL, marker="o", lw=1.6, label="With sample effect (H2, M1)")]
fig.legend(handles=h, loc="upper center", ncol=2, frameon=False, fontsize=15, bbox_to_anchor=(0.5, 1.0))
fig.subplots_adjust(left=0.2, right=0.88, wspace=1.3, top=0.9, bottom=0.08)
fig.savefig(f"{HERE}/fig_sample_re_compare.png", facecolor="white")
for o, d in data.items():
    print(o, len(d), d[d.star_change].label.tolist())
