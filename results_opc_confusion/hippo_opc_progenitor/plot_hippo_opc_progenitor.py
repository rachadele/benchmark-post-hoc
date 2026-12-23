#!/usr/bin/env python
"""Draw hippo_opc_progenitor.png from per_study.tsv and reference_per_donor.tsv, and add its sha256 to manifest.json.

Run after hippo_opc_progenitor.py: $CONDA_ENVS/scanpyenv/bin/python -I plot_hippo_opc_progenitor.py
"""
import json, sys
from datetime import datetime
from pathlib import Path
import numpy as np, pandas as pd

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent.parent), str(HERE)]
import figstyle as fs  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
from hippo_opc_progenitor import GENES, PROG, sha256  # noqa: E402

plt = fs.plt
C_NSC, C_OPC, C_AST = fs.color("Neural stem cell", "family"), fs.color("OPC", "family"), fs.color("Astrocyte", "family")
MIN_REF_CELLS = 5


def boxes(ax, groups, width):
    """groups: list of (frame with one row per dot, colour, filled)"""
    n = len(groups)
    for j, (d, col, filled) in enumerate(groups):
        for i, g in enumerate(GENES):
            v = np.log1p(d[f"cp10k_{g}"].to_numpy())
            x = i + (j - (n - 1) / 2) * width
            b = ax.boxplot([v], positions=[x], widths=width * 0.85, showfliers=False, patch_artist=True, manage_ticks=False,
                           medianprops=dict(color="black", lw=1.2), whiskerprops=dict(lw=0.7), capprops=dict(lw=0.7))
            b["boxes"][0].set(facecolor=col if filled else "white", edgecolor=col if not filled else "black", lw=1.4 if not filled else 0.7)
            off = np.linspace(-0.25, 0.25, len(v)) * width if len(v) > 1 else np.zeros(1)
            ax.scatter(x + off, v, s=9, color="black", linewidths=0, zorder=3)
    ax.set_xlim(-0.55, len(GENES) - 0.45)
    ax.axvline(len(PROG) - 0.5, color="0.6", lw=0.8, ls="--")
    ax.set_xticks(range(len(GENES)), GENES, fontstyle="italic")
    ax.set_ylabel("Mean expression\n[ln(CP10k + 1)]")
    ax.set_ylim(bottom=-0.03)


s = pd.read_csv(HERE / "per_study.tsv", sep="\t")
r = pd.read_csv(HERE / "reference_per_donor.tsv", sep="\t")
r = r[r.n_cells >= MIN_REF_CELLS]
sel = lambda reg, grp: s[(s.region == reg) & (s.group == grp)]
A = [(sel("hippocampus", "author OPC, called progenitor"), C_NSC, True), (sel("cortex", "author OPC, called progenitor"), C_NSC, False),
     (sel("hippocampus", "author OPC, called OPC"), C_OPC, True), (sel("cortex", "author OPC, called OPC"), C_OPC, False)]
B = [(r[r.group == "Prog/IP"], C_NSC, True), (r[r.group == "OPC"], C_OPC, True), (r[r.group == "Astrocyte"], C_AST, True)]
fig, ax = plt.subplots(2, 1, figsize=(fs.FULL_W, 7.4))
fig.subplots_adjust(left=0.115, right=0.99, top=0.885, bottom=0.05, hspace=0.52)
boxes(ax[0], A, 0.21)
boxes(ax[1], B, 0.26)
lab = [f"{a} ({len(g[0])})" for a, g in zip(["Hippocampus, called progenitor", "Cortex, called progenitor", "Hippocampus, called OPC", "Cortex, called OPC"], A)]
ax[0].legend(handles=[Patch(facecolor=c if f else "white", edgecolor="black" if f else c, lw=1.2, label=l) for (_, c, f), l in zip(A, lab)],
             ncol=2, loc="lower center", bbox_to_anchor=(0.5, 1.06), title="Query cells labelled OPC by authors (number of studies)", columnspacing=1.2)
ax[1].legend(handles=[Patch(facecolor=c, edgecolor="black", lw=0.7, label=f"{l} ({len(g)} donors)") for (g, c, _), l in zip(B, ["Prog/IP", "OPC", "Astrocyte"])],
             ncol=3, loc="lower center", bbox_to_anchor=(0.5, 1.06), title="Motor Cortex Atlas reference cells")
for a in ax:
    a.text(2, 1.0, "progenitor markers", transform=a.get_xaxis_transform(), ha="center", va="bottom")
    a.text(6, 1.0, "OPC markers", transform=a.get_xaxis_transform(), ha="center", va="bottom")
fs.letter(fig, 0.03, 7.37, "a")
fs.letter(fig, 0.03, 3.62, "b")
print(fs.save(fig, HERE / "hippo_opc_progenitor.png", dpi=300))
m = json.load(open(HERE / "manifest.json"))
m["plot_script"], m["plot_script_sha256"] = str(Path(__file__).resolve()), sha256(__file__)
m["figure_timestamp"] = datetime.now().astimezone().isoformat(timespec="seconds")
m["outputs_sha256"][str(HERE / "hippo_opc_progenitor.png")] = sha256(HERE / "hippo_opc_progenitor.png")
json.dump(m, open(HERE / "manifest.json", "w"), indent=1)
