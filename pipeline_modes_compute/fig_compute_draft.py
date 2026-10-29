#!/usr/bin/env python
"""DRAFT figure: sc-annotation-pipeline compute cost by classifier, mode and reference size.

Reads compute_summary.tsv (run compute_summary.py first) and uses every finished
ref_50, ref_100 and ref_500 run (pipeline queueSize 25). The queue-capped
ref_100_capped per-sample runs are left out. Writes, in this folder:
  fig_compute_draft.png        the figure (7.2 in wide; font sizes are print sizes)
  fig_compute_values.tsv       the plotted rows
  compute_fits.tsv             OLS fits of log10 metric on log10 cells
  fig_compute_layout_qa.json   text-size, clipping and overlap check

A: CPU hours vs input cells. B: peak memory of the largest task vs input cells.
Log-log; colour = classifier, filled marker + solid line = whole study, open marker +
dashed line = per sample, marker shape = reference cells per type; OLS lines in log
space per classifier x mode, pooled over reference sizes.
C: CPU hours and D: wall time by reference size (categorical x), boxes dodged by
classifier (colour) and mode (filled = whole study, open = per sample); points = studies.
"""
import itertools, json, os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import FixedLocator, FuncFormatter, NullFormatter

HERE = os.path.dirname(os.path.abspath(__file__))
import sys
sys.path.insert(0, os.path.dirname(HERE))
with matplotlib.rc_context():  # colours only; this script keeps its own rcParams
    from figstyle import PALETTE
CLF = ["rf", "knn", "seurat"]
CLF_LABEL = {"rf": "scVI RF", "knn": "scVI kNN", "seurat": "Seurat"}
COL = {k: PALETTE["classifier"][v] for k, v in CLF_LABEL.items()}  # benchmark-post-hoc/manuscript_palette.tsv
MODES = ["study", "sample"]
MODE_LABEL = {"study": "Whole study: filled, solid fit", "sample": "Per sample: open, dashed fit"}
LS = {"study": "-", "sample": "--"}
REFS = [50, 100, 500]
REF_MARK = {50: "v", 100: "o", 500: "s"}
TICKS = {"cpu_h": [0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 50, 100],
         "wall_h": [0.1, 0.2, 0.5, 1, 2, 5, 10],
         "peak_rss_gb": [1, 2, 5, 10, 20, 50, 100, 200]}
SLOT, WIDTH = 0.135, 0.11

plt.rcParams.update({"font.size": 10, "axes.labelsize": 12, "xtick.labelsize": 10,
                     "ytick.labelsize": 10, "legend.fontsize": 10,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "font.family": "DejaVu Sans"})

s = pd.read_csv(os.path.join(HERE, "compute_summary.tsv"), sep="\t")
s = s[~s.queue_capped & s.ref_n.isin(REFS)].copy()
s.to_csv(os.path.join(HERE, "fig_compute_values.tsv"), sep="\t", index=False)


def log_y(ax, y):
    ax.set_yscale("log")
    lo, hi = s[y].min(), s[y].max()
    ax.yaxis.set_major_locator(FixedLocator([t for t in TICKS[y] if lo / 2 <= t <= hi * 2]))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.set_ylim(lo / 1.4, hi * 1.4)
    ax.grid(True, axis="y", which="major", color="#e5e5e5", lw=0.6)
    ax.set_axisbelow(True)


def ols(x, y):
    x, y = np.log10(x), np.log10(y)
    b, a = np.polyfit(x, y, 1)
    return a, b, np.corrcoef(x, y)[0, 1] ** 2


fig = plt.figure(figsize=(7.2, 7.4))
gs = fig.add_gridspec(2, 2, hspace=0.42, wspace=0.38)
axA, axB = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1])
axC, axD = fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[1, 1])

# A, B: scatter vs input cells
fits = []
for ax, y, ylab in [(axA, "cpu_h", "CPU hours per run"),
                    (axB, "peak_rss_gb", "Peak memory (GB)")]:
    for c in CLF:
        for m in MODES:
            d = s[(s.classifier == c) & (s["mode"] == m)]
            for r in REFS:
                dr = d[d.ref_n == r]
                ax.scatter(dr.n_cells, dr[y], marker=REF_MARK[r], s=26, lw=1.0, zorder=3,
                           edgecolor=COL[c], facecolor=COL[c] if m == "study" else "white")
                if dr.n_cells.nunique() >= 3:
                    a, b, r2 = ols(dr.n_cells, dr[y])
                    fits.append({"metric": y, "classifier": c, "mode": m, "ref_n": r,
                                 "n_runs": len(dr), "slope": b, "intercept": a, "r2": r2})
            if d.n_cells.nunique() >= 3:
                a, b, r2 = ols(d.n_cells, d[y])
                fits.append({"metric": y, "classifier": c, "mode": m, "ref_n": "pooled",
                             "n_runs": len(d), "slope": b, "intercept": a, "r2": r2})
                xs = np.logspace(np.log10(d.n_cells.min()), np.log10(d.n_cells.max()), 50)
                ax.plot(xs, 10 ** (a + b * np.log10(xs)), ls=LS[m], color=COL[c], lw=1.3)
    ax.set_xscale("log")
    xlo, xhi = s.n_cells.min() / 1.25, s.n_cells.max() * 1.25
    ax.set_xlim(xlo, xhi)
    ax.xaxis.set_major_locator(FixedLocator([v for v in [1e4, 3e4, 1e5, 3e5, 1e6]
                                             if xlo <= v <= xhi]))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v/1e3:g}k"))
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.set_xlabel("Input cells per study")
    ax.set_ylabel(ylab)
    log_y(ax, y)
    ax.grid(True, axis="x", which="major", color="#e5e5e5", lw=0.6)

# C, D: dodged boxes by reference size
rng = np.random.default_rng(0)
offsets = {(c, m): (i - 2.5) * SLOT for i, (c, m) in enumerate(itertools.product(CLF, MODES))}
for ax, y, ylab in [(axC, "cpu_h", "CPU hours per run"),
                    (axD, "wall_h", "Wall time per run (h)")]:
    for gi, r in enumerate(REFS):
        for c in CLF:
            for m in MODES:
                v = s[(s.ref_n == r) & (s.classifier == c) & (s["mode"] == m)][y]
                if not len(v):
                    continue
                x = gi + offsets[(c, m)]
                bp = ax.boxplot(v, positions=[x], widths=WIDTH, patch_artist=True,
                                showfliers=False,
                                medianprops={"color": "white" if m == "study" else "k",
                                             "lw": 1.4})
                for b in bp["boxes"]:
                    b.set(facecolor=COL[c] if m == "study" else "white",
                          edgecolor=COL[c], lw=1.2)
                for w in bp["whiskers"] + bp["caps"]:
                    w.set(color=COL[c], lw=1.0)
                ax.scatter(x + rng.uniform(-0.03, 0.03, len(v)), v, s=10, zorder=3,
                           marker=REF_MARK[r], lw=0.5,
                           facecolor="white" if m == "study" else COL[c],
                           edgecolor="k" if m == "study" else COL[c])
    log_y(ax, y)
    ax.set_ylabel(ylab)
    for gi in range(len(REFS) - 1):
        ax.axvline(gi + 0.5, color="#cccccc", lw=0.8)
    ax.set_xticks(range(len(REFS)))
    ax.set_xticklabels([str(r) for r in REFS])
    ax.set_xlim(-0.5, len(REFS) - 0.5)
axC.set_xlabel("Reference cells per type")
axD.set_xlabel("Reference cells per type")

for a, L in zip([axA, axB, axC, axD], "ABCD"):
    a.text(-0.27, 1.02, L, transform=a.transAxes,
           fontsize=14, fontweight="bold", va="bottom")

h = [Patch(facecolor=COL[c], edgecolor=COL[c], label=CLF_LABEL[c]) for c in CLF]
h += [Line2D([], [], color="black", ls=LS[m], lw=1.3, marker="o", ms=5,
             markerfacecolor="black" if m == "study" else "white", label=MODE_LABEL[m])
      for m in MODES]
h += [Line2D([], [], marker=REF_MARK[r], ls="", color="black", markerfacecolor="white",
             ms=6, label=f"{r} reference cells per type") for r in REFS]
h += [Patch(facecolor="white", edgecolor="white",
            label="A, B: point = run; C, D: point = study")]
fig.legend(handles=h, loc="upper center", ncol=3, frameon=False,
           bbox_to_anchor=(0.5, 1.0), handlelength=2.2, columnspacing=1.0)
fig.subplots_adjust(top=0.84, bottom=0.08, left=0.11, right=0.98)
fig.savefig(os.path.join(HERE, "fig_compute_draft.png"), dpi=300)

# layout QA: text >= 10 pt, nothing off the canvas, no overlapping text
fig.canvas.draw()
rend = fig.canvas.get_renderer()
texts = [t for t in fig.findobj(matplotlib.text.Text)
         if t.get_visible() and t.get_text().strip()]
W, H = fig.bbox.width, fig.bbox.height
issues = []
for t in texts:
    if t.get_fontsize() < 10:
        issues.append(f"small text {t.get_fontsize()} pt: {t.get_text()!r}")
    bb = t.get_window_extent(rend)
    if bb.x0 < -1 or bb.y0 < -1 or bb.x1 > W + 1 or bb.y1 > H + 1:
        issues.append(f"clipped: {t.get_text()!r}")
for a, b in itertools.combinations(texts, 2):
    if a.get_window_extent(rend).overlaps(b.get_window_extent(rend)):
        issues.append(f"overlap: {a.get_text()!r} / {b.get_text()!r}")
qa = {"figure_in": list(fig.get_size_inches()), "dpi": 300, "n_text": len(texts),
      "min_font_pt": min(t.get_fontsize() for t in texts), "issues": issues,
      "n_runs_plotted": len(s)}
with open(os.path.join(HERE, "fig_compute_layout_qa.json"), "w") as f:
    json.dump(qa, f, indent=1)
f = pd.DataFrame(fits)
f.to_csv(os.path.join(HERE, "compute_fits.tsv"), sep="\t", index=False, float_format="%.4g")
print(json.dumps(qa, indent=1))
if len(f):
    print(f[f.ref_n == "pooled"].round(3).to_string(index=False))
