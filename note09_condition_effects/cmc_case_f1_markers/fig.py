"""Figure: per-sample share of cells whose reference markers favour the classifier label (v2, subclass pairs)."""
import sys
from pathlib import Path
import numpy as np, pandas as pd
HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE.parent.parent))
import figstyle as fs
import matplotlib.pyplot as plt
rng = np.random.default_rng(0)
COL = {0: "#9A9A9A", 1: "#D55E00"}; NAME = {0: "control", 1: "case"}
COLS = [("baseA", "agree,\nauthor\ntype"), ("cls", "disagree"), ("baseB", "agree,\nclassifier\ntype")]
fig, axes = plt.subplots(1, 2, figsize=(fs.FULL_W, 95*fs.MM), sharey=True)
for ax, (kind, title) in zip(axes, (("ovr20", "one-vs-rest markers (20 genes)"), ("pw", "pairwise markers (20 + 20 genes)"))):
    d = pd.read_csv(HERE/f"per_sample_v2_subclass_pairs_{kind}.tsv", sep="\t")
    for j, (col, _) in enumerate(COLS):
        for g, off in ((0, -0.18), (1, 0.18)):
            v = d.loc[d.case == g, col].dropna()
            ax.scatter(j+off+rng.uniform(-0.07, 0.07, len(v)), 100*v, s=10, color=COL[g], alpha=0.6, lw=0, label=NAME[g] if j == 0 else None)
            ax.plot([j+off-0.13, j+off+0.13], [100*v.mean()]*2, color="black", lw=2)
    ax.set_xticks(range(3)); ax.set_xticklabels([c[1] for c in COLS]); ax.set_title(title); ax.set_ylim(-5, 105)
axes[0].set_ylabel("cells where classifier-label\nmarkers score higher (%)")
axes[0].legend(loc="center left", bbox_to_anchor=(0.0, 0.62), handletextpad=0.2, markerscale=1.8)
fig.tight_layout(rect=(0.02, 0, 1, 0.97))
fs.letter(fig, 1*fs.MM, 92*fs.MM, "A"); fs.letter(fig, 94*fs.MM, 92*fs.MM, "B")
print(fs.save(fig, HERE/"cmc_case_f1_markers.png", HERE/"fig_layout_qa.json", title_axes=list(axes)))
