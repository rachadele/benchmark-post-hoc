#!/usr/bin/env python
"""Figure: % labeled and % unlabeled cells flagged vs MAD cutoff k, per metric, mouse, 20 vs seven studies (2026-12-22).
Copy of sc-manuscript/documents/qc_audit/data_driven_thresholds/make_figure.py; colors are study sets instead of species.

Reads results/curves_by_study.tsv.gz and results/insample_cutoffs.tsv (data_driven_thresholds.py). Curves are the median over
studies of the per-study value (per sample, median over samples). Writes data_driven_thresholds.png (one fixed path).
"""
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

HERE = Path(__file__).resolve().parent
cv = pd.read_csv(HERE / "results/curves_by_study.tsv.gz", sep="\t")
cut = pd.read_csv(HERE / "results/old_vs_new.tsv", sep="\t").set_index("metric")
med = cv.groupby(["organism", "metric", "k"])[["pct_unlabeled", "pct_labeled"]].median().reset_index()
COL = {"mus_musculus_old7": "#6b7280", "mus_musculus": "#d97706"}
NAME = {"umi": "log1p UMI", "genes": "log1p genes", "resid": "residual", "mito": "% mito",
        "combined": "combined (max)"}
plt.rcParams.update({"font.size": 20, "axes.titlesize": 24, "axes.labelsize": 24, "xtick.labelsize": 20, "ytick.labelsize": 20,
                     "axes.spines.top": False, "axes.spines.right": False})
fig, axs = plt.subplots(2, 3, figsize=(14, 11), sharey=True)
for ax, m, letter in zip(axs.flat, NAME, "ABCDE"):
    for org, col in COL.items():
        t = med[(med.organism == org) & (med.metric == m)]
        ax.plot(t.k, t.pct_labeled.clip(lower=1e-2), color=col, lw=2.5)
        ax.plot(t.k, t.pct_unlabeled.clip(lower=1e-2), color=col, lw=2.5, ls="--")
        for rule, mk in (("new_cutoff", "o"), ("old_cutoff", "D")):
            if org != "mus_musculus": continue
            k = cut.loc[m, rule]
            y = np.interp(k, t.k, t.pct_labeled.clip(lower=1e-2))
            ax.plot(k, y, mk, ms=11, mfc=col if rule == "new_cutoff" else "white", mec=col, mew=2.2, zorder=5)
    ax.axhline(1, color="grey", lw=1, ls=":")
    ax.set_yscale("log"); ax.set_ylim(1e-2, 100); ax.set_xlim(0, 12)
    ax.set_title(NAME[m]); ax.set_xlabel("cutoff k (MADs)")
    ax.text(-0.12, 1.06, letter, transform=ax.transAxes, fontsize=28, fontweight="bold")
for ax in axs[:, 0]: ax.set_ylabel("% cells flagged")
leg = axs.flat[5]; leg.axis("off")
h = [Line2D([], [], color=COL["mus_musculus"], lw=3, label="20 studies"), Line2D([], [], color=COL["mus_musculus_old7"], lw=3, label="seven studies"),
     Line2D([], [], color="k", lw=2.5, label="labeled"), Line2D([], [], color="k", lw=2.5, ls="--", label="author-unlabeled"),
     Line2D([], [], marker="o", color=COL["mus_musculus"], ls="", ms=13, label="new cutoff"),
     Line2D([], [], marker="D", color=COL["mus_musculus"], mfc="white", mew=2.2, ls="", ms=13, label="old cutoff"),
     Line2D([], [], color="grey", ls=":", label="1% of labeled cells")]
leg.legend(handles=h, loc="center", frameon=False, fontsize=21)
fig.tight_layout()
fig.savefig(HERE / "data_driven_thresholds.png", dpi=200)
