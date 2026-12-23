#!/usr/bin/env python
"""Human studies behind Figure S4, current group vs. the group with unknown-mapped cells. Reads results/ tables only."""
import sys, json, datetime
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from common import *
sys.path.insert(0, str(WS / "benchmark-post-hoc"))
import figstyle as fs
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
R = OUT / "results"; H = "homo_sapiens"; src = [R / "confidence_per_study.tsv", R / H / "mad_per_study.tsv", R / H / "configuration_flags_per_study.tsv"]
C, M, F = (pd.read_csv(need(p), sep="\t") for p in src)
C = C[(C.organism == H) & (C.grouping == "new")]; M = M[M.grouping == "new"]
F = F[(F.grouping == "new") & (F.sample_aggregation == "median") & (F.rule == "full_mask") & F.in_s4]
S = sorted(C.study.unique()); ADD = {"GSE144136", "GSE180928.1"}
col = {s: fs.PALETTE["study"][str(i + 1)] for i, s in enumerate(S)}
A = [(fs.METHOD_NAMES[m], C[C.method == m].set_index("study").auc_study) for m in ("scvi_rf", "scvi_knn", "seurat")] + \
    [("Combined\nMAD", M[M.metric == "combined"].set_index("study").auc), ("Doublet\nscore", M[M.metric == "doublet_score"].set_index("study").auc)]
B = [(g.capitalize(), F[F.group == g].set_index("study").pct) for g in ("unlabeled", "labeled")]
fig, ax = plt.subplots(1, 2, figsize=(fs.FULL_W, 100 * fs.MM), gridspec_kw={"width_ratios": [2.5, 1]})
fig.subplots_adjust(left=0.10, right=0.99, bottom=0.36, top=0.93, wspace=0.32)
def draw(a, items, agg):
    for x, (lab, v) in enumerate(items):
        for i, s in enumerate(S): a.plot(x - 0.25 + 0.1 * i, v[s], "D" if s in ADD else "o", color=col[s], mec="black", mew=0.6, ms=7, zorder=3)
        o = v[[s for s in S if s not in ADD]]
        a.hlines(getattr(o, agg)(), x - 0.36, x + 0.36, color="#888888", lw=2, ls=(0, (2, 1))); a.hlines(getattr(v[S], agg)(), x - 0.36, x + 0.36, color="black", lw=2)
    a.set_xticks(range(len(items))); a.set_xticklabels([l for l, _ in items]); a.set_xlim(-0.5, len(items) - 0.5)
draw(ax[0], A, "mean"); ax[0].axhline(0.5, color="#888888", lw=0.8, ls=":"); ax[0].set_ylim(0.3, 1.0); ax[0].set_ylabel("AUC, unlabeled vs. labeled")
draw(ax[1], B, "median"); ax[1].set_ylim(0, 100); ax[1].set_ylabel("Cells flagged by the\nconfiguration mask (%)")
h = [Line2D([], [], marker="D" if s in ADD else "o", ls="", color=col[s], mec="black", mew=0.6, ms=7, label=s + (" (added)" if s in ADD else "")) for s in S]
h += [Line2D([], [], color="#888888", lw=2, ls=(0, (2, 1)), label="Current, 4 studies"), Line2D([], [], color="black", lw=2, label="Variant, 6 studies")]
fig.legend(handles=h, loc="lower center", ncol=3, bbox_to_anchor=(0.53, 0.0), columnspacing=1.5, handletextpad=0.5)
ht = 100 * fs.MM; fs.letter(fig, 0.05, ht - 0.03, "A"); fs.letter(fig, 5.0, ht - 0.03, "B")
p = OUT / "figures/unlabeled_plus_unknown_human.png"; p.parent.mkdir(exist_ok=True); fs.save(fig, str(p))
cap = """Human author-unlabeled cells with unknown-mapped cells added to the group.
What it is: (A) the AUC separating unlabeled from labeled cells, per study, for classifier confidence (cells pooled within study), the combined MAD distance and the Scrublet doublet score. (B) The median percentage of each sample's cells flagged by the configuration mask.
How to read it: one point per study. Diamonds mark the two studies in which every unlabeled cell is unknown-mapped. Dashed grey lines give the mean (A) or median (B) of the four current studies; black lines give that of all six. The dotted line in A marks chance.
What it shows: """
json.dump({"timestamp": datetime.datetime.now().astimezone().isoformat(timespec="seconds"), "script_sha256": sha(__file__), "figure_sha256": sha(p), "inputs": {str(q): sha(q) for q in src}}, open(OUT / "figures/manifest.json", "w"), indent=1)
(OUT / "figures/caption_stub.txt").write_text(cap)
