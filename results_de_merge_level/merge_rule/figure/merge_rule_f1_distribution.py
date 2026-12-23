#!/usr/bin/env python3
"""F1-distribution merge rule with the noise floor (Rachel, 2026-12-13: "please make a figure").
A human, B mouse: one row per type with author cells, sorted by deployed F1 (lowest on top); dot = F1 coloured by
family, line = per-type 95% bootstrap interval; shaded band = 95% bootstrap interval of the median F1 across types,
solid line = median, band lower bound = cutoff. Types below the cutoff: partner and pairwise confusion at right and a
black tick at the F1 of the final merged label. Reads ../f1_distribution/*.tsv and manifest.json only.
Fixed path, overwritten on every redraw. Run: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python -I <this file>
"""
import hashlib
import json
import os
import sys

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
MR = os.path.dirname(HERE)
sys.path.insert(0, os.path.dirname(os.path.dirname(MR)))
import figstyle as fs  # noqa: E402
import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

D = f"{MR}/f1_distribution"
TYPES, MERGES, MAN = f"{D}/f1_distribution_types.tsv", f"{D}/f1_distribution_merges.tsv", f"{D}/manifest.json"
OUT = f"{HERE}/merge_rule_f1_distribution.png"
T, A, L = 14, 16, 18
FAM = {"glutamatergic neuron": "Glutamatergic", "GABAergic interneuron": "GABAergic", "astrocyte": "Astrocyte",
       "oligodendrocyte": "Oligodendrocyte", "oligodendrocyte precursor cell": "OPC",
       "brain vascular cell": "Vascular", "microglial cell": "Microglia", "immune": "Immune",
       "central nervous system macrophage": "CNS macrophage", "neural stem cell": "Neural stem cell"}
GREY, BAND = "#757575", "#D9D9D9"
plt.rcParams.update({"font.size": T, "xtick.labelsize": T, "ytick.labelsize": T, "axes.labelsize": A,
                     "axes.titlesize": A, "legend.fontsize": T, "axes.linewidth": 1.0})


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def main():
    t = pd.read_csv(TYPES, sep="\t")
    m = pd.read_csv(MERGES, sep="\t")
    W, ROW, TOP, BOT = 15.0, 0.42, 1.0, 0.85
    n = {o: (t.organism == o).sum() for o in ("human", "mouse")}
    H = TOP + BOT + ROW * max(n.values())
    fig = plt.figure(figsize=(W, H), dpi=300)
    lefts = {"human": 1.85, "mouse": 9.35}  # inches; axes 3.0 in wide, then ~2.6 in for text
    AXW = 3.0
    fams = []
    for org, letter, title in (("human", "A", "Human"), ("mouse", "B", "Mouse")):
        d = t[t.organism == org].sort_values(["f1", "type"]).reset_index(drop=True)
        h = ROW * len(d)
        ax = fig.add_axes([lefts[org] / W, (H - TOP - h) / H, AXW / W, h / H])
        cu = json.load(open(MAN))["cutoffs"][org]  # unrounded
        med, lo, hi = cu["median"], cu["lo"], cu["hi"]
        assert abs(lo - d.cutoff[0]) < 1e-3
        ax.axvspan(lo, hi, color=BAND, lw=0, zorder=0)
        ax.axvline(med, color="black", lw=1.8, zorder=1)
        ax.text(lo - 0.015, -0.75, f"cutoff {lo:.2f}", ha="right", va="bottom", fontsize=T)
        ax.text(med + 0.015, -0.75, f"median {med:.2f}", ha="left", va="bottom", fontsize=T)
        for k, r in d.iterrows():
            col = fs.color(FAM[r.family_cell_type], "family")
            fams.append(r.family_cell_type)
            ax.plot([r.f1_lo, r.f1_hi], [k, k], color=col, lw=2.5, zorder=2, solid_capstyle="butt")
            ax.scatter(r.f1, k, s=150, color=col, edgecolor="white", lw=1.0, zorder=4)
            if not r.below_cutoff:
                continue
            s = m[(m.organism == org) & (m.label == r.type)].iloc[0]
            if s.merged:
                ax.scatter(r.final_label_f1, k, s=350, color="black", marker="|", lw=3.0, zorder=5)
                txt, c = f"→ {s.partner} ({100 * s.pair_confusion_max:.0f}%)", "black"
            else:
                txt, c = "no family partner", GREY
            ax.text(1.04, k, txt, transform=ax.get_yaxis_transform(), ha="left", va="center", color=c,
                    fontsize=T, clip_on=False)
        ax.set_yticks(range(len(d)), [fs.display(x) for x in d.type])
        ax.set_ylim(len(d) - 0.4, -1.0)
        ax.set_xlim(-0.03, 1.03)
        ax.set_xticks([0, 0.25, 0.5, 0.75, 1.0], ["0", "0.25", "0.5", "0.75", "1"])
        ax.set_xlabel("Deployed F1")
        ax.set_title(title, fontsize=A, loc="left", pad=34)
        ax.spines[["top", "right"]].set_visible(False)
        ax.tick_params(axis="y", length=0)
        fig.text((lefts[org] - 1.75) / W, (H - 0.12) / H, letter, fontsize=L, fontweight="bold", va="top")
    order = [f for f in FAM if f in fams]
    h = [Line2D([], [], color=fs.color(FAM[f], "family"), marker="o", ms=11, lw=2.5) for f in order]
    lab = [fs.display(FAM[f]) for f in order]
    h += [Line2D([], [], color="black", marker="|", ms=16, mew=3.0, ls=""), Patch(color=BAND),
          Line2D([], [], color="black", lw=1.8)]
    lab += ["F1 of merged label", "95% CI of median", "Median F1 of types"]
    fig.legend(h, lab, loc="lower left", ncol=2, frameon=False, bbox_to_anchor=((lefts["mouse"] - 1.75) / W, BOT / H),
               fontsize=T, handlelength=1.6, columnspacing=1.2, labelspacing=0.7)
    fig.savefig(OUT, dpi=300, facecolor="white")
    json.dump({"script": os.path.abspath(__file__), "script_sha256": sha(os.path.abspath(__file__)),
               "inputs_sha256": {p: sha(p) for p in (TYPES, MERGES, MAN)}, "output": OUT, "output_sha256": sha(OUT),
               "data_version": json.load(open(MAN))["data_version"]},
              open(f"{HERE}/merge_rule_f1_distribution_manifest.json", "w"), indent=1)


if __name__ == "__main__":
    main()
