#!/usr/bin/env python
"""Manuscript Figure S7: sc-annotation-pipeline compute cost by classifier, mode and reference size.

Reads compute_summary.tsv (run compute_summary.py first) and uses every finished
ref_50, ref_100 and ref_500 run (pipeline's own queueSize). The queue-capped
ref_100_capped per-sample runs are left out. Writes, in this folder:
  fig_compute.png              the figure (7.2 in wide; font sizes are print sizes)
  fig_compute_values.tsv       the runs behind the figure
  compute_fits.tsv             OLS fits of log10 metric on log10 cells
  fig_compute_layout_qa.json   text-size, clipping and overlap check

Encodings: colour = classifier; filled marker / filled box / solid fit = whole study,
open marker / open box / dashed fit = per sample.
A: CPU hours and B: peak memory of the largest task vs input cells, log-log. One point per
study x classifier x mode: the geometric mean over the three reference sizes. Input cells
are the same at every size, so the OLS line on these means equals the pooled OLS fit over
all 21 runs (compute_fits.tsv, ref_n == "pooled").
C: CPU hours and D: wall time per run by reference size; boxes by classifier and mode,
grey points = studies.
"""
import itertools, json, os, sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import FixedLocator, FuncFormatter, NullFormatter, NullLocator

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
with matplotlib.rc_context():  # colours only; this script keeps its own rcParams
    from figstyle import PALETTE
CLF = ["rf", "knn", "seurat"]
CLF_LABEL = {"rf": "scVI RF", "knn": "scVI kNN", "seurat": "Seurat"}
COL = {k: PALETTE["classifier"][v] for k, v in CLF_LABEL.items()}  # manuscript_palette.tsv
MODES = ["study", "sample"]
LS = {"study": "-", "sample": (0, (4, 2))}
REFS = [50, 100, 500]
TICKS = {"cpu_h": [0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 50],
         "wall_h": [0.1, 0.2, 0.5, 1, 2, 5],
         "peak_rss_gb": [2, 5, 10, 20, 50, 100]}
SLOT, WIDTH = 0.145, 0.115

plt.rcParams.update({"font.size": 10, "axes.labelsize": 12, "xtick.labelsize": 10,
                     "ytick.labelsize": 10, "legend.fontsize": 10,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "font.family": "DejaVu Sans"})

s = pd.read_csv(os.path.join(HERE, "compute_summary.tsv"), sep="\t")
s = s[~s.queue_capped & s.ref_n.isin(REFS)].copy()
s.to_csv(os.path.join(HERE, "fig_compute_values.tsv"), sep="\t", index=False)
# geometric mean over reference sizes, one row per study x classifier x mode (panels A, B)
g = (s.assign(**{k: np.log10(s[k]) for k in ["cpu_h", "peak_rss_gb"]})
       .groupby(["study", "classifier", "mode", "n_cells"])[["cpu_h", "peak_rss_gb"]]
       .mean().pipe(lambda d: 10 ** d).reset_index())


def log_y(ax, vals, y):
    ax.set_yscale("log")
    lo, hi = vals.min(), vals.max()
    ax.yaxis.set_major_locator(FixedLocator([t for t in TICKS[y] if lo / 1.6 <= t <= hi * 1.6]))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    ax.yaxis.set_minor_locator(NullLocator())
    ax.set_ylim(lo / 1.5, hi * 1.5)
    ax.grid(True, axis="y", which="major", color="#ebebeb", lw=0.6)
    ax.set_axisbelow(True)


def ols(x, y):
    x, y = np.log10(x), np.log10(y)
    b, a = np.polyfit(x, y, 1)
    return a, b, np.corrcoef(x, y)[0, 1] ** 2


fig = plt.figure(figsize=(7.2, 7.6))
gs = fig.add_gridspec(2, 2, hspace=0.45, wspace=0.34)
axA, axB = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1])
axC, axD = fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[1, 1])

# fits: per reference size and pooled over sizes (the pooled ones are drawn)
fits = []
for y in ["cpu_h", "peak_rss_gb"]:
    for c in CLF:
        for m in MODES:
            d = s[(s.classifier == c) & (s["mode"] == m)]
            for r in REFS + ["pooled"]:
                dr = d if r == "pooled" else d[d.ref_n == r]
                a, b, r2 = ols(dr.n_cells, dr[y])
                fits.append({"metric": y, "classifier": c, "mode": m, "ref_n": r,
                             "n_runs": len(dr), "slope": b, "intercept": a, "r2": r2})
fits = pd.DataFrame(fits)

# A, B: one point per study x classifier x mode vs input cells
xlo, xhi = s.n_cells.min() / 1.3, s.n_cells.max() * 1.3
for ax, y, ylab in [(axA, "cpu_h", "CPU hours per run"),
                    (axB, "peak_rss_gb", "Peak memory (GB)")]:
    for c in CLF:
        for m in MODES:
            d = g[(g.classifier == c) & (g["mode"] == m)]
            ax.scatter(d.n_cells, d[y], marker="o", s=30, lw=1.2, zorder=3,
                       edgecolor=COL[c], facecolor=COL[c] if m == "study" else "white")
            f = fits[(fits.metric == y) & (fits.classifier == c) & (fits["mode"] == m)
                     & (fits.ref_n == "pooled")].iloc[0]
            xs = np.logspace(np.log10(d.n_cells.min()), np.log10(d.n_cells.max()), 50)
            ax.plot(xs, 10 ** (f.intercept + f.slope * np.log10(xs)), ls=LS[m],
                    color=COL[c], lw=1.4, zorder=2)
    ax.set_xscale("log")
    ax.set_xlim(xlo, xhi)
    ax.xaxis.set_major_locator(FixedLocator([1e4, 3e4, 1e5]))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v/1e3:g}k"))
    ax.xaxis.set_minor_locator(NullLocator())
    ax.set_xlabel("Input cells per study")
    ax.set_ylabel(ylab)
    log_y(ax, g[y], y)
    ax.grid(True, axis="x", which="major", color="#ebebeb", lw=0.6)

# C, D: boxes by reference size, classifier and mode; grey points = studies
rng = np.random.default_rng(0)
offsets = {(c, m): (i - 2.5) * SLOT for i, (c, m) in enumerate(itertools.product(CLF, MODES))}
for ax, y, ylab in [(axC, "cpu_h", "CPU hours per run"),
                    (axD, "wall_h", "Wall time per run (h)")]:
    for gi, r in enumerate(REFS):
        for c in CLF:
            for m in MODES:
                v = s[(s.ref_n == r) & (s.classifier == c) & (s["mode"] == m)][y]
                x = gi + offsets[(c, m)]
                bp = ax.boxplot(v, positions=[x], widths=WIDTH, patch_artist=True,
                                showfliers=False, whis=(0, 100),
                                medianprops={"color": "white" if m == "study" else COL[c],
                                             "lw": 1.6})
                for b in bp["boxes"]:
                    b.set(facecolor=COL[c] if m == "study" else "white",
                          edgecolor=COL[c], lw=1.2)
                for w in bp["whiskers"] + bp["caps"]:
                    w.set(color=COL[c], lw=1.0)
                ax.scatter(x + rng.uniform(-0.025, 0.025, len(v)), v, s=7, zorder=3,
                           marker="o", lw=0, facecolor="#555555", alpha=0.8)
    log_y(ax, s[y], y)
    ax.set_ylabel(ylab)
    for gi in range(len(REFS) - 1):
        ax.axvline(gi + 0.5, color="#d0d0d0", lw=0.8)
    ax.set_xticks(range(len(REFS)))
    ax.set_xticklabels([str(r) for r in REFS])
    ax.tick_params(axis="x", length=0)
    ax.set_xlim(-0.5, len(REFS) - 0.5)
    ax.set_xlabel("Reference cells per type")

for a, L in zip([axA, axB, axC, axD], "ABCD"):
    a.text(-0.25, 1.04, L, transform=a.transAxes,
           fontsize=14, fontweight="bold", va="bottom")

h = [Patch(facecolor=COL[c], edgecolor=COL[c], label=CLF_LABEL[c]) for c in CLF]
h += [Line2D([], [], color="#333333", ls=LS["study"], lw=1.4, marker="o", ms=6,
             markerfacecolor="#333333", label="Whole study"),
      Line2D([], [], color="#333333", ls=LS["sample"], lw=1.4, marker="o", ms=6,
             markerfacecolor="white", label="Per sample")]
fig.legend(handles=h, loc="upper center", ncol=5, frameon=False,
           bbox_to_anchor=(0.5, 0.995), handlelength=2.4, columnspacing=1.3,
           handletextpad=0.5)
fig.subplots_adjust(top=0.90, bottom=0.08, left=0.11, right=0.98)
fig.savefig(os.path.join(HERE, "fig_compute.png"), dpi=300)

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
    if a.get_window_extent(rend).padded(2).overlaps(b.get_window_extent(rend).padded(2)):
        issues.append(f"overlap: {a.get_text()!r} / {b.get_text()!r}")
qa = {"figure_in": list(fig.get_size_inches()), "dpi": 300, "n_text": len(texts),
      "min_font_pt": min(t.get_fontsize() for t in texts), "issues": issues,
      "n_runs_plotted": len(s), "n_points_AB": len(g)}
with open(os.path.join(HERE, "fig_compute_layout_qa.json"), "w") as f:
    json.dump(qa, f, indent=1)
fits.to_csv(os.path.join(HERE, "compute_fits.tsv"), sep="\t", index=False, float_format="%.4g")
print(json.dumps(qa, indent=1))
print(fits[fits.ref_n == "pooled"].round(3).to_string(index=False))
