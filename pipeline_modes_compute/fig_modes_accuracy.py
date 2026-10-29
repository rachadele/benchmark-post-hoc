#!/usr/bin/env python
"""Manuscript Figure S8: whole-study vs per-sample accuracy.

Reads modes_f1.tsv and modes_f1_diff.tsv (run score_modes.py first). Uses qc_mask == "all"
(every author-labelled cell, as the benchmark). Colours from
/space/grp/rschwartz/rschwartz/benchmark-post-hoc/manuscript_palette.tsv.
Writes fig_modes_accuracy.png and fig_modes_accuracy_layout_qa.json in this folder.

A: pooled macro F1 per study, whole study (x) vs per sample (y), one panel per level
(subclass, class, family); colour = classifier, marker = reference cells per type; 1:1 line.
B: per-sample minus whole-study pooled macro F1 per study, by level and classifier.
Drawn at 7.2 in wide, so font sizes are print sizes.
"""
import itertools, json, os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

HERE = os.path.dirname(os.path.abspath(__file__))
PAL = pd.read_csv("/space/grp/rschwartz/rschwartz/benchmark-post-hoc/manuscript_palette.tsv", sep="\t")
PAL = PAL[PAL.level == "classifier"].set_index("label").hex.to_dict()
CLF = ["rf", "knn", "seurat"]
CLF_LABEL = {"rf": "scVI RF", "knn": "scVI kNN", "seurat": "Seurat"}
COL = {c: PAL[CLF_LABEL[c]] for c in CLF}
REFS = [50, 100, 500]
REF_MARK = {50: "v", 100: "o", 500: "s"}
LEVELS = ["subclass", "class", "family"]

plt.rcParams.update({"font.size": 10, "axes.labelsize": 12, "xtick.labelsize": 10,
                     "ytick.labelsize": 10, "legend.fontsize": 10,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "font.family": "DejaVu Sans"})

f1 = pd.read_csv(os.path.join(HERE, "modes_f1.tsv"), sep="\t")
f1 = f1[(f1.qc_mask == "all") & (f1.scope == "pooled")].copy()
f1["mode"] = f1["mode"].map({"study": "whole", "sample": "persample"})
w = f1.pivot_table(index=["study", "classifier", "ref_n", "level"], columns="mode",
                   values="macro_f1").reset_index()
w["diff"] = w["persample"] - w["whole"]

fig = plt.figure(figsize=(7.2, 6.6))
gs = fig.add_gridspec(2, 3, height_ratios=[1, 0.9], hspace=0.55, wspace=0.12)
axs = [fig.add_subplot(gs[0, i]) for i in range(3)]
lo = np.floor(min(w["whole"].min(), w["persample"].min()) * 10) / 10
for i, (ax, lv) in enumerate(zip(axs, LEVELS)):
    d = w[w.level == lv]
    ax.plot([lo, 1], [lo, 1], color="#999999", lw=0.9, ls="--", zorder=1)
    for c in ["rf", "knn", "seurat"]:
        for r in REFS:
            x = d[(d.classifier == c) & (d.ref_n == r)]
            ax.scatter(x["whole"], x["persample"], marker=REF_MARK[r], s=24, lw=0.6,
                       facecolor=COL[c], edgecolor="white", alpha=0.9, zorder=3)
    ax.set_xlim(lo, 1.0); ax.set_ylim(lo, 1.0)
    ax.set_aspect("equal")
    ticks = [t for t in [0.5, 0.7, 0.9] if t > lo]
    ax.set_xticks(ticks); ax.set_yticks(ticks)
    ax.set_title(lv.capitalize(), fontsize=12)
    ax.set_xlabel("Whole study F1" if i == 1 else "")
    if i == 0:
        ax.set_ylabel("Per-sample F1")
    else:
        ax.set_yticklabels([])
    ax.grid(True, color="#eeeeee", lw=0.6); ax.set_axisbelow(True)

# D: differences
axD = fig.add_subplot(gs[1, :])
rng = np.random.default_rng(0)
xt, xl = [], []
for gi, lv in enumerate(LEVELS):
    for ci, c in enumerate(CLF):
        x0 = gi * 3.6 + ci
        d = w[(w.level == lv) & (w.classifier == c)]
        for r in REFS:
            v = d[d.ref_n == r]["diff"]
            axD.scatter(x0 + (REFS.index(r) - 1) * 0.22 + rng.uniform(-0.06, 0.06, len(v)), v,
                        marker=REF_MARK[r], s=20, lw=0.5, facecolor=COL[c],
                        edgecolor="white", zorder=3)
        if len(d):
            axD.hlines(d["diff"].median(), x0 - 0.38, x0 + 0.38, color="k", lw=1.4, zorder=4)
        xt.append(x0); xl.append({"rf": "RF", "knn": "kNN", "seurat": "Seurat"}[c])
    axD.text(gi * 3.6 + 1, 1.02, lv.capitalize(), transform=axD.get_xaxis_transform(),
             ha="center", va="bottom", fontsize=11)
axD.axhline(0, color="#999999", lw=0.9, ls="--", zorder=1)
axD.set_xticks(xt); axD.set_xticklabels(xl)
axD.set_ylabel("Per sample minus\nwhole study F1")
axD.grid(True, axis="y", color="#eeeeee", lw=0.6); axD.set_axisbelow(True)

for a, L in zip(axs[:1] + [axD], "AB"):
    a.text(-0.3 if a is axs[0] else -0.1, 1.08 if a is axs[0] else 1.1, L,
           transform=a.transAxes, fontsize=14, fontweight="bold", va="bottom")

h = [Line2D([], [], marker="o", ls="", ms=7, color=COL[c], label=CLF_LABEL[c]) for c in CLF]
h += [Line2D([], [], marker=REF_MARK[r], ls="", ms=7, color="#555555",
             label=f"{r} ref. cells per type") for r in REFS]
h += [Line2D([], [], color="#999999", ls="--", lw=0.9, label="Equal F1 (A), no change (B)"),
      Line2D([], [], color="k", lw=1.4, label="Median over studies (B)")]
fig.legend(handles=h, loc="upper center", ncol=3, frameon=False, bbox_to_anchor=(0.5, 1.0),
           columnspacing=1.0, handletextpad=0.3)
fig.subplots_adjust(top=0.83, bottom=0.07, left=0.15, right=0.98)
fig.savefig(os.path.join(HERE, "fig_modes_accuracy.png"), dpi=300)

fig.canvas.draw()
rend = fig.canvas.get_renderer()
texts = [t for t in fig.findobj(matplotlib.text.Text) if t.get_visible() and t.get_text().strip()]
W, H = fig.bbox.width, fig.bbox.height
issues = []
for t in texts:
    if t.get_fontsize() < 10:
        issues.append(f"small text {t.get_fontsize()} pt: {t.get_text()!r}")
    bb = t.get_window_extent(rend)
    if bb.x0 < -1 or bb.y0 < -1 or bb.x1 > W + 1 or bb.y1 > H + 1:
        issues.append(f"clipped: {t.get_text()!r}")
for a, b in itertools.combinations(texts, 2):
    if a.get_window_extent(rend).padded(1).overlaps(b.get_window_extent(rend).padded(1)):
        issues.append(f"overlap: {a.get_text()!r} / {b.get_text()!r}")
qa = {"figure_in": list(fig.get_size_inches()), "min_font_pt": min(t.get_fontsize() for t in texts),
      "issues": issues, "n_pairs": int(len(w) / len(LEVELS))}
json.dump(qa, open(os.path.join(HERE, "fig_modes_accuracy_layout_qa.json"), "w"), indent=1)
print(json.dumps(qa))
