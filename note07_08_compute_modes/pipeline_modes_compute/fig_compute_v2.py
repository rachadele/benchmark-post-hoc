#!/usr/bin/env python
"""Supplementary Figure S6 (pipeline compute), version 2: redrawn for legibility at 176 mm.

Reads compute_summary.tsv (written by compute_summary.py) and draws the same runs as
fig_compute.py (ref_50, ref_100 and ref_500; the queue-capped ref_100 runs are left out).
Writes, in this folder (fig_compute.png and compute_fits.tsv are left untouched):
  pipeline_compute_v2.png            the figure, 176 mm wide (letter page, 2 cm margins)
  pipeline_compute_v2_fits.tsv       OLS fits of log10 metric on log10 cells (same method as fig_compute.py)
  pipeline_compute_v2_ranges.tsv     median and range over studies behind panels C and D
  pipeline_compute_v2_layout_qa.json text-size, page-bound and overlap check (figstyle.check_layout)
  manifest_pipeline_compute_v2.json  input and output sha256, data_version, timestamps

Layout. Colour = classifier; filled marker and solid line = whole study; open marker and
dashed line = per sample. A: CPU hours and B: peak memory of the largest task against input
cells, one small panel per classifier, log-log. Each point is one study, the geometric mean over
the three reference sizes; the line is the pooled OLS fit over all 21 runs of that classifier
and mode (identical to the OLS fit on the means, since input cells do not change with reference
size), and its slope is printed in the panel. C: CPU hours and D: wall time per run by reference
size, median over the seven studies with a bar from the smallest to the largest study.
"""
import datetime as dt
import hashlib
import json
import os
import subprocess
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
import figstyle  # noqa: E402  (sets rcParams)
from figstyle import PALETTE, MM, check_layout, PALETTE_TSV  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator  # noqa: E402

CLF = ["rf", "knn", "seurat"]
CLF_LABEL = {"rf": "scVI RF", "knn": "scVI kNN", "seurat": "Seurat"}
COL = {k: PALETTE["classifier"][v] for k, v in CLF_LABEL.items()}
MODES = ["study", "sample"]
MODE_LABEL = {"study": "Whole study", "sample": "Per sample"}
LS = {"study": "-", "sample": (0, (3.5, 2))}
REFS = [50, 100, 500]
TICKS = [0.05, 0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 50, 100, 200]

SUMMARY = os.path.join(HERE, "compute_summary.tsv")
UPSTREAM_MANIFEST = os.path.join(HERE, "manifest_compute.json")
OUT_PNG = os.path.join(HERE, "pipeline_compute_v2.png")
OUT_FITS = os.path.join(HERE, "pipeline_compute_v2_fits.tsv")
OUT_RANGES = os.path.join(HERE, "pipeline_compute_v2_ranges.tsv")
OUT_QA = os.path.join(HERE, "pipeline_compute_v2_layout_qa.json")
OUT_MANIFEST = os.path.join(HERE, "manifest_pipeline_compute_v2.json")

s = pd.read_csv(SUMMARY, sep="\t")
s = s[~s.queue_capped & s.ref_n.isin(REFS)].copy()
g = (s.assign(**{k: np.log10(s[k]) for k in ["cpu_h", "peak_rss_gb"]})
       .groupby(["study", "classifier", "mode", "n_cells"])[["cpu_h", "peak_rss_gb"]]
       .mean().pipe(lambda d: 10 ** d).reset_index())


def ols(x, y):
    """Same as fig_compute.py: OLS of log10 y on log10 x; returns intercept, slope, r2."""
    x, y = np.log10(x), np.log10(y)
    b, a = np.polyfit(x, y, 1)
    return a, b, np.corrcoef(x, y)[0, 1] ** 2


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

ranges = (s.groupby(["classifier", "mode", "ref_n"])[["cpu_h", "wall_h"]]
            .agg(["median", "min", "max", "count"]))
ranges.columns = [f"{a}_{b}" for a, b in ranges.columns]
ranges = ranges.reset_index()


def log_y(ax, lo, hi):
    ax.set_yscale("log")
    ax.set_ylim(lo / 1.5, hi * 1.5)
    ax.yaxis.set_major_locator(FixedLocator([t for t in TICKS if lo / 1.5 <= t <= hi * 1.5]))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    ax.yaxis.set_minor_locator(NullLocator())
    ax.grid(True, axis="y", color="#ebebeb", lw=0.6)
    ax.set_axisbelow(True)


W, H = 176 * MM, 215 * MM
fig = plt.figure(figsize=(W, H))
L, R = 0.105, 0.985
gs_top = fig.add_gridspec(2, 3, left=L, right=R, top=0.915, bottom=0.42, hspace=0.42, wspace=0.10)
gs_bot = fig.add_gridspec(1, 2, left=L, right=R, top=0.30, bottom=0.075, wspace=0.30)

# A, B: one row per metric, one small panel per classifier
xlo, xhi = s.n_cells.min() / 1.4, s.n_cells.max() * 1.4
rows = {}
for ri, (y, ylab) in enumerate([("cpu_h", "CPU hours per run"),
                                ("peak_rss_gb", "Peak memory (GB)")]):
    axes = []
    for ci, c in enumerate(CLF):
        ax = fig.add_subplot(gs_top[ri, ci], sharey=axes[0] if axes else None)
        axes.append(ax)
        handles = []
        for m in MODES:
            d = g[(g.classifier == c) & (g["mode"] == m)]
            ax.scatter(d.n_cells, d[y], marker="o", s=34, lw=1.3, zorder=3, edgecolor=COL[c],
                       facecolor=COL[c] if m == "study" else "white")
            f = fits[(fits.metric == y) & (fits.classifier == c) & (fits["mode"] == m)
                     & (fits.ref_n == "pooled")].iloc[0]
            xs = np.logspace(np.log10(d.n_cells.min()), np.log10(d.n_cells.max()), 50)
            ax.plot(xs, 10 ** (f.intercept + f.slope * np.log10(xs)), ls=LS[m],
                    color=COL[c], lw=1.5, zorder=2)
            handles.append(Line2D([], [], color=COL[c], ls=LS[m], lw=1.5,
                                  label=f"{f.slope:.2f}"))
        ax.legend(handles=handles, title="Slope", loc="upper left", handlelength=2.0,
                  handletextpad=0.4, borderaxespad=0.2, labelspacing=0.2,
                  alignment="left")
        ax.set_xscale("log")
        ax.set_xlim(xlo, xhi)
        ax.xaxis.set_major_locator(FixedLocator([1e4, 3e4, 1e5]))
        ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v/1e3:g}k"))
        ax.xaxis.set_minor_locator(NullLocator())
        ax.grid(True, axis="x", color="#ebebeb", lw=0.6)
        if ri == 0:
            ax.set_title(CLF_LABEL[c], fontsize=figstyle.AX, color=COL[c], pad=4)
        if ci > 0:
            ax.tick_params(labelleft=False)
        if ci == 1:
            ax.set_xlabel("Input cells per study")
    pf = fits[(fits.metric == y) & (fits.ref_n == "pooled")]
    ends = [10 ** (pf.intercept + pf.slope * np.log10(v)) for v in (g.n_cells.min(), g.n_cells.max())]
    lo, hi = min(g[y].min(), *[e.min() for e in ends]), max(g[y].max(), *[e.max() for e in ends])
    log_y(axes[0], lo, hi * 2.2)  # headroom for the slope legend
    axes[0].set_ylabel(ylab)
    rows[y] = axes

# C, D: median over studies with min-max bar, by reference size, classifier and mode
axC, axD = fig.add_subplot(gs_bot[0, 0]), fig.add_subplot(gs_bot[0, 1])
order = [(c, m) for c in CLF for m in MODES]
off = {k: (i - (len(order) - 1) / 2) * 0.13 for i, k in enumerate(order)}
for ax, y, ylab in [(axC, "cpu_h", "CPU hours per run"),
                    (axD, "wall_h", "Wall time per run (h)")]:
    for gi, r in enumerate(REFS):
        for c, m in order:
            q = ranges[(ranges.classifier == c) & (ranges["mode"] == m) & (ranges.ref_n == r)].iloc[0]
            x = gi + off[(c, m)]
            ax.plot([x, x], [q[f"{y}_min"], q[f"{y}_max"]], color=COL[c], lw=1.4,
                    ls="-" if m == "study" else (0, (2, 1.2)), zorder=2)
            ax.scatter([x], [q[f"{y}_median"]], s=38, lw=1.3, zorder=3, edgecolor=COL[c],
                       facecolor=COL[c] if m == "study" else "white")
    log_y(ax, s[y].min(), s[y].max())
    for gi in range(len(REFS) - 1):
        ax.axvline(gi + 0.5, color="#d0d0d0", lw=0.8)
    ax.set_xticks(range(len(REFS)))
    ax.set_xticklabels([str(r) for r in REFS])
    ax.tick_params(axis="x", length=0)
    ax.set_xlim(-0.5, len(REFS) - 0.5)
    ax.set_xlabel("Reference cells per type")
    ax.set_ylabel(ylab)

# panel letters, aligned on the left edge of the y-axis labels
for ax, Lt in [(rows["cpu_h"][0], "A"), (rows["peak_rss_gb"][0], "B"), (axC, "C"), (axD, "D")]:
    bb = ax.get_position()
    fig.text(bb.x0 - (0.095 if Lt != "D" else 0.085), bb.y1 + 0.012, Lt,
             fontsize=figstyle.LET, fontweight="bold", va="bottom", ha="left")

h = [Line2D([], [], color=COL[c], marker="o", ls="", ms=7, label=CLF_LABEL[c]) for c in CLF]
h += [Line2D([], [], color="#333333", ls=LS[m], lw=1.5, marker="o", ms=6,
             markerfacecolor="#333333" if m == "study" else "white", label=MODE_LABEL[m])
      for m in MODES]
fig.legend(handles=h, loc="upper center", ncol=5, frameon=False, bbox_to_anchor=(0.53, 0.997),
           handlelength=2.2, columnspacing=1.1, handletextpad=0.4)

qa = check_layout(fig)
json.dump(qa, open(OUT_QA, "w"), indent=2)
if qa["failures"]:
    raise RuntimeError("Figure QA failed: " + "; ".join(qa["failures"]))
fig.savefig(OUT_PNG, dpi=600, facecolor="white")
plt.close(fig)

fits.to_csv(OUT_FITS, sep="\t", index=False, float_format="%.4g")
ranges.to_csv(OUT_RANGES, sep="\t", index=False, float_format="%.4g")


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


up = json.load(open(UPSTREAM_MANIFEST))
try:
    commit = subprocess.check_output(["git", "-C", HERE, "rev-parse", "HEAD"], text=True).strip()
except Exception:
    commit = None
inputs = [SUMMARY, UPSTREAM_MANIFEST, os.path.join(os.path.dirname(os.path.dirname(HERE)), "figstyle.py"),
          PALETTE_TSV, os.path.abspath(__file__)]
manifest = {
    "script": os.path.abspath(__file__),
    "git_commit_at_run": commit,
    "data_version": up.get("data_version"),
    "upstream_summary_run_at": up.get("run_at"),
    "inputs": {p: {"sha256": sha(p),
                   "mtime": dt.datetime.fromtimestamp(os.path.getmtime(p)).astimezone().isoformat()}
               for p in inputs},
    "n_runs_plotted": int(len(s)), "n_points_AB": int(len(g)),
    "outputs": {p: sha(p) for p in [OUT_PNG, OUT_FITS, OUT_RANGES, OUT_QA]},
    "figure_mm": [qa["width_mm"], qa["height_mm"]], "dpi": 600,
    "run_at": dt.datetime.now().astimezone().isoformat(timespec="seconds"),
}
json.dump(manifest, open(OUT_MANIFEST, "w"), indent=1)
print(json.dumps(qa, indent=1))
print(fits[fits.ref_n == "pooled"].round(3).to_string(index=False))
