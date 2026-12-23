#!/usr/bin/env python3
"""Heatmap of sibling confusion (share of author type A's cells called B), deployed and all-reference average.

Reads confusion_pairs.tsv (merge_rule.py). Writes fig_confusion.png and manifest_fig.json.
Run: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python -I fig_confusion.py
"""
import datetime as dt
import hashlib
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
LINEAGE = {
    "excitatory": ["L2/3-6 IT", "L5 ET", "L5/6 NP", "L6 CT", "L6b"],
    "inhibitory": ["LAMP5", "VIP", "SNCG", "PAX6", "PVALB", "SST", "Chandelier"],
    "glia": ["Astrocyte", "Oligodendrocyte", "OPC"],
    "vascular": ["Endothelial", "Pericyte", "SMC", "VLMC", "Erythroid"],
    "immune": ["Microglia", "Macrophage", "Myeloid", "B Cell", "T Cell"],
}


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def main():
    c = pd.read_csv(f"{HERE}/confusion_pairs.tsv", sep="\t")
    c = c[c.B != "deep layer non-IT"]
    plt.rcParams.update({"font.size": 14, "font.family": "DejaVu Sans"})
    fig, axes = plt.subplots(1, 2, figsize=(26, 12.5), constrained_layout=True)
    titles = {"deployed": "Deployed (whole cortex reference)", "all_refs": "Average over 11 references"}
    for ax, setting in zip(axes, ["deployed", "all_refs"]):
        rows = [a for l in LINEAGE.values() for a in l
                if a in set(c[(c.setting == setting)].A)]
        d = c[c.setting == setting]
        M = np.full((len(rows), len(rows)), np.nan)
        S = {}
        for r in d.itertuples():
            if r.A in rows and r.B in rows:
                M[rows.index(r.A), rows.index(r.B)] = 100 * r.rate
                S[r.A] = int(r.n_studies)
        im = ax.imshow(M, cmap="Blues", vmin=0, vmax=100)
        ax.set_facecolor("#e6e6e6")
        for i in range(len(rows)):
            for j in range(len(rows)):
                v = M[i, j]
                if not np.isnan(v) and (v >= 5 or i == j):
                    ax.text(j, i, f"{v:.0f}", ha="center", va="center", fontsize=12,
                            color="white" if v > 55 else "black", fontweight="bold" if i != j and v >= 15 else None)
        # lineage blocks
        k = 0
        for l, ts in LINEAGE.items():
            n = sum(t in rows for t in ts)
            if n:
                ax.add_patch(plt.Rectangle((k - .5, k - .5), n, n, fill=False, lw=2.5, ec="#B64342"))
            k += n
        ax.set_xticks(range(len(rows)), rows, rotation=60, ha="right", fontsize=14)
        ax.set_yticks(range(len(rows)), [f"{r} ({S.get(r, 0)})" for r in rows], fontsize=14)
        ax.set_xlabel("Predicted subclass", fontsize=16)
        ax.set_ylabel("Author subclass (studies)", fontsize=16)
        ax.set_title(titles[setting], fontsize=18)
    cb = fig.colorbar(im, ax=axes, shrink=0.6, pad=0.01)
    cb.set_label("% of author cells (per sample, per study, across studies)", fontsize=15)
    cb.ax.tick_params(labelsize=14)
    for ax, letter in zip(axes, "AB"):
        ax.text(-0.18, 1.02, letter, transform=ax.transAxes, fontsize=24, fontweight="bold")
    out = f"{HERE}/fig_confusion.png"
    fig.savefig(out, dpi=150)
    json.dump({"script": os.path.abspath(__file__), "script_sha256": sha(os.path.abspath(__file__)),
               "inputs_sha256": {f"{HERE}/confusion_pairs.tsv": sha(f"{HERE}/confusion_pairs.tsv")},
               "outputs_sha256": {out: sha(out)},
               "timestamp": dt.datetime.now().astimezone().isoformat(timespec="seconds")},
              open(f"{HERE}/manifest_fig.json", "w"), indent=1)


if __name__ == "__main__":
    main()
