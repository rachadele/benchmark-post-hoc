#!/usr/bin/env python
"""Simplified Supplementary Figure S6 draft (pipeline compute): panels A, B and F of v5 only, F relettered C.

Inputs (read only; written by ../compute_summary.py from the Nextflow trace files):
  ../compute_summary.tsv   one row per run (cpu_h, wall_h, peak_rss_gb = largest task, n_cells)
  ../manifest_compute.json data_version and run_at of the upstream summary
Run set as fig_compute_v5.py: queue-capped runs and runs that reused cached tasks (n_cached > 0) left out.

Aggregation (study first, no pooling of runs or cells). In per-sample mode the pipeline ran each sample
as its own task; the run's CPU hours are the sum over its sample tasks, its wall time the elapsed time
and its peak memory the largest task. Each run therefore gives one value per study for one classifier,
mode and reference size. Boxes show those study values (one dot per study); medians are taken across
studies (never across pooled runs).

Panels (colour = classifier, filled box = whole study, open box = per sample, log y):
  A CPU hours per run, 50 and 500 reference cells per type (shows the Seurat slope)
  B wall time per run, 500 reference cells per type
  C peak memory per run vs input cells per study, 500 reference cells per type: one small panel per
    classifier, aligned with the classifier columns of A, shared log y; one dot per study and mode,
    a thin line joins each mode's studies in order of study size
Writes (fixed paths, overwritten on rerun), in this folder unless --out is given for the PNG:
  pipeline_compute_simple_draft.png
  pipeline_compute_simple_draft_values.tsv   one row per study value drawn
  pipeline_compute_simple_draft_medians.tsv  median across studies for every box
  pipeline_compute_simple_draft_layout_qa.json
  manifest_pipeline_compute_simple_draft.json
Usage: python fig_compute_simple_draft.py [--out PNG_PATH]
"""
import argparse
import datetime as dt
import hashlib
import json
import os
import subprocess
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
PMC = os.path.dirname(HERE)
ROOT = os.path.dirname(os.path.dirname(PMC))
sys.path.insert(0, ROOT)
import figstyle  # noqa: E402  (sets rcParams)
from figstyle import PALETTE, MM, PALETTE_TSV, check_layout  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
from matplotlib.legend_handler import HandlerTuple  # noqa: E402
from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("--out", default=os.path.join(HERE, "pipeline_compute_simple_draft.png"))
args = ap.parse_args()

CLF = ["rf", "knn", "seurat"]
CLF_LABEL = {"rf": "scVI RF", "knn": "scVI kNN", "seurat": "Seurat"}
COL = {k: PALETTE["classifier"][v] for k, v in CLF_LABEL.items()}
MODES = ["study", "sample"]
MODE_LABEL = {"study": "Whole study", "sample": "Per sample"}
REFS_A, REF = [50, 500], 500
TEXT, AXIS = "#333333", "#666666"
TICKS = [0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 50, 100, 200, 500]

SUMMARY = os.path.join(PMC, "compute_summary.tsv")
UPSTREAM_MANIFEST = os.path.join(PMC, "manifest_compute.json")
P = lambda x: os.path.join(HERE, f"pipeline_compute_simple_draft{x}")  # noqa: E731
OUT_PNG = os.path.abspath(args.out)
OUT_VALUES, OUT_MED, OUT_QA = P("_values.tsv"), P("_medians.tsv"), P("_layout_qa.json")
OUT_MANIFEST = os.path.join(HERE, "manifest_pipeline_compute_simple_draft.json")
KEY = ["study", "classifier", "mode", "ref_n"]

s = pd.read_csv(SUMMARY, sep="\t")
s = s[~s.queue_capped & s.ref_n.isin([50, 100, 500])].copy()
excluded = s[s.n_cached > 0].copy()
s = s[s.n_cached == 0].copy()
assert not s.duplicated(KEY).any(), "more than one run per study x classifier x mode x reference size"
assert (s.groupby("study").n_cells.nunique() == 1).all()
d = s[s.ref_n.isin(REFS_A)][KEY + ["n_cells", "n_samples", "cpu_h", "wall_h", "peak_rss_gb"]].rename(
    columns={"peak_rss_gb": "peak_mem_gb"}).sort_values(KEY).reset_index(drop=True)

# Values drawn, one row per study value and panel.
rows = []
for c in CLF:
    for m in MODES:
        for ref in REFS_A:
            for _, r in d[(d.classifier == c) & (d["mode"] == m) & (d.ref_n == ref)].iterrows():
                rows.append(dict(panel="A", metric="cpu_h", **{k: r[k] for k in KEY}, n_cells=r.n_cells,
                                 value=r.cpu_h))
        for _, r in d[(d.classifier == c) & (d["mode"] == m) & (d.ref_n == REF)].iterrows():
            rows.append(dict(panel="B", metric="wall_h", **{k: r[k] for k in KEY}, n_cells=r.n_cells,
                             value=r.wall_h))
            rows.append(dict(panel="C", metric="peak_mem_gb", **{k: r[k] for k in KEY}, n_cells=r.n_cells,
                             value=r.peak_mem_gb))
vals = pd.DataFrame(rows)
vals.to_csv(OUT_VALUES, sep="\t", index=False)
med = (vals.groupby(["panel", "metric", "classifier", "mode", "ref_n"])
       .value.agg(median_across_studies="median", min="min", max="max", n_studies="size").reset_index())
assert (med.n_studies == vals.study.nunique()).all(), "a box is missing a study"
med.to_csv(OUT_MED, sep="\t", index=False, float_format="%.4g")
print(med.to_string(index=False))

# Layout: A across the top; B (left) with the legend to its right; C (three small panels) at the bottom,
# each small panel under its classifier column of A. 183 mm wide.
W_MM, H_MM = 183, 200
fig = plt.figure(figsize=(W_MM * MM, H_MM * MM))
gs = fig.add_gridspec(3, 2, left=0.105, right=0.975, top=1 - 9 / H_MM, bottom=17 / H_MM,
                      hspace=0.62, wspace=0.38, width_ratios=[1, 1.15])
axA = fig.add_subplot(gs[0, :])
axB = fig.add_subplot(gs[1, 0])
axLeg = fig.add_subplot(gs[1, 1])
axLeg.axis("off")
rng = np.random.default_rng(42)
OFF, W = 0.24, 0.4


def draw_box(ax, x, v, c, filled, w=W):
    ax.boxplot(v, positions=[x], widths=w, whis=(0, 100), showfliers=False, patch_artist=True,
               manage_ticks=False,
               boxprops=dict(facecolor=c if filled else "white", edgecolor=c, lw=1.1),
               medianprops=dict(color="white" if filled else c, lw=1.6),
               whiskerprops=dict(color=c, lw=1.1), capprops=dict(color=c, lw=1.1), zorder=2)
    jit = rng.uniform(-w * 0.28, w * 0.28, len(v))
    ax.scatter(x + jit, v, s=10, zorder=3, linewidths=0.6,
               facecolors=TEXT if filled else "white", edgecolors=TEXT if filled else c)


def log_y(ax, lo, hi, pad=1.35):
    ax.set_yscale("log")
    ax.set_ylim(lo / pad, hi * pad)
    ax.yaxis.set_major_locator(FixedLocator([t for t in TICKS if lo / pad <= t <= hi * pad]))
    ax.yaxis.set_minor_locator(NullLocator())
    ax.yaxis.set_major_formatter(FuncFormatter(lambda y, _: f"{y:g}"))


def style(ax, ylab, xlab, letter, lx=-0.21):
    ax.set_ylabel(ylab, color=TEXT)
    ax.set_xlabel(xlab, color=TEXT, labelpad=3)
    ax.tick_params(colors=AXIS, labelcolor=TEXT)
    for sp in ax.spines.values():
        sp.set_color(AXIS)
    ax.grid(axis="y", color="0.92", lw=0.6)
    ax.set_axisbelow(True)
    ax.text(lx, 1.02, letter, transform=ax.transAxes, fontsize=figstyle.LET,
            fontweight="bold", color="black", va="bottom", ha="left")


def headers(ax, centers):
    for c, x in zip(CLF, centers):
        ax.text(x, 1.01, CLF_LABEL[c], color=COL[c], ha="center", va="bottom", fontsize=figstyle.TXT,
                fontweight="bold", transform=ax.get_xaxis_transform())


def panel_vals(panel, c, m, ref):
    return vals[(vals.panel == panel) & (vals.classifier == c) & (vals["mode"] == m)
                & (vals.ref_n == ref)].value.to_numpy()


# A: CPU hours, classifier x reference size (50, 500), two modes per position.
RP, GP = 1.3, 3.2
ticks, tl, centers = [], [], []
for i, c in enumerate(CLF):
    for r, ref in enumerate(REFS_A):
        xr = i * GP + r * RP
        ticks.append(xr)
        tl.append(str(ref))
        for j, m in enumerate(MODES):
            draw_box(axA, xr + (-OFF if j == 0 else OFF), panel_vals("A", c, m, ref), COL[c], m == "study")
    centers.append(i * GP + RP / 2)
    if i:
        axA.axvline(i * GP - (GP - RP) / 2, color="0.88", lw=0.8, zorder=0)
headers(axA, centers)
a = vals[vals.panel == "A"].value
log_y(axA, a.min(), a.max())
axA.set_xticks(ticks)
axA.set_xticklabels(tl)
axA.set_xlim(-(GP - RP) / 2, 2 * GP + RP + (GP - RP) / 2)
style(axA, "CPU hours per run", "Reference cells per type", "A", lx=-0.09)

# B: wall time at 500, classifier x mode.
ticks, centers = [], []
for i, c in enumerate(CLF):
    for j, m in enumerate(MODES):
        draw_box(axB, i + (-OFF if j == 0 else OFF), panel_vals("B", c, m, REF), COL[c], m == "study")
    centers.append(i)
b = vals[vals.panel == "B"].value
log_y(axB, b.min(), b.max())
axB.set_xticks(range(len(CLF)))
axB.set_xticklabels([CLF_LABEL[c] for c in CLF])
axB.set_xlim(-0.6, len(CLF) - 0.4)
style(axB, "Wall time\nper run (h)", "Classifier", "B")
axB.set_title(f"{REF} reference cells per type", color=TEXT, pad=6)

# C: peak memory vs input cells at 500, one small panel per classifier, placed under A's columns.
f = vals[vals.panel == "C"]
pA, pRow = axA.get_position(), gs[2, :].get_position(fig)
x0A, x1A = axA.get_xlim()
to_fig = lambda x: pA.x0 + (x - x0A) / (x1A - x0A) * pA.width  # noqa: E731
PAD = 0.32   # data units of A left empty at each side of a column, so tick labels do not touch
axC = []
for i, c in enumerate(CLF):
    lo, hi = to_fig(i * GP - (GP - RP) / 2 + PAD), to_fig((i + 1) * GP - (GP - RP) / 2 - PAD)
    ax = fig.add_axes([lo, pRow.y0, hi - lo, pRow.height], sharey=axC[0] if axC else None)
    for m in MODES:
        g = f[(f.classifier == c) & (f["mode"] == m)].sort_values("n_cells")
        filled = m == "study"
        ax.plot(g.n_cells, g.value, color=COL[c], lw=0.8, zorder=2)
        # open rings slightly larger, hollow and drawn over the filled dots, so a study whose two modes
        # coincide shows as a filled dot inside a visible ring instead of one hiding the other
        ax.scatter(g.n_cells, g.value, s=26 if filled else 80, zorder=4 if filled else 5, linewidths=1.1,
                   facecolors=COL[c] if filled else "none", edgecolors=COL[c])
    ax.set_xscale("log")
    ax.xaxis.set_major_locator(FixedLocator([10000, 30000, 100000]))
    ax.xaxis.set_minor_locator(NullLocator())
    ax.xaxis.set_major_formatter(FuncFormatter(lambda x, _: f"{x / 1000:g}k"))
    ax.set_xlim(f.n_cells.min() / 1.3, f.n_cells.max() * 1.3)
    if i == 0:
        log_y(ax, f.value.min(), f.value.max())
    ax.tick_params(colors=AXIS, labelcolor=TEXT)
    for sp in ax.spines.values():
        sp.set_color(AXIS)
    ax.grid(axis="y", color="0.92", lw=0.6)
    ax.set_axisbelow(True)
    ax.text(0.5, 1.02, CLF_LABEL[c], color=COL[c], ha="center", va="bottom", fontsize=figstyle.TXT,
            fontweight="bold", transform=ax.transAxes)
    if i:
        ax.tick_params(labelleft=False)
    axC.append(ax)
axC[0].set_ylabel("Peak memory\nper run (GB)", color=TEXT)
axC[1].set_xlabel("Input cells per study", color=TEXT, labelpad=3)
yT = pRow.y1 + 0.03
fig.text(pA.x0 - 0.09 * pA.width, yT, "C", fontsize=figstyle.LET, fontweight="bold", color="black",
         va="bottom", ha="left")
fig.text(0.5 * (pA.x0 + pA.x1), yT, f"{REF} reference cells per type", color=TEXT,
         ha="center", va="bottom", fontsize=figstyle.TXT)

# Legend beside B: classifier colours, then filled vs open (box and dot) for mode.
h = [Patch(facecolor=COL[c], edgecolor=COL[c], label=CLF_LABEL[c]) for c in CLF]
dot = lambda filled: Line2D([], [], ls="", marker="o", ms=6, mew=1.1, mec=TEXT,  # noqa: E731
                            mfc=TEXT if filled else "white")
h += [(Patch(facecolor=TEXT, edgecolor=TEXT), dot(True)), (Patch(facecolor="white", edgecolor=TEXT), dot(False))]
lab = [CLF_LABEL[c] for c in CLF] + [MODE_LABEL["study"], MODE_LABEL["sample"]]
axLeg.legend(h, lab, loc="center", ncol=1, frameon=False, handlelength=2.4, handletextpad=0.7,
             labelspacing=0.8, labelcolor=TEXT, handler_map={tuple: HandlerTuple(ndivide=None, pad=0.4)})

qa = check_layout(fig)
json.dump(qa, open(OUT_QA, "w"), indent=2)
if qa["failures"]:
    raise RuntimeError("Figure QA failed: " + "; ".join(qa["failures"]))
os.makedirs(os.path.dirname(OUT_PNG), exist_ok=True)
fig.savefig(OUT_PNG, dpi=600, facecolor="white")
plt.close(fig)


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


up = json.load(open(UPSTREAM_MANIFEST))
try:
    commit = subprocess.check_output(["git", "-C", HERE, "rev-parse", "HEAD"], text=True).strip()
except Exception:
    commit = None
inputs = [SUMMARY, UPSTREAM_MANIFEST, os.path.join(ROOT, "figstyle.py"), PALETTE_TSV, os.path.abspath(__file__)]
manifest = {
    "script": os.path.abspath(__file__),
    "git_commit_at_run": commit,
    "data_version": up.get("data_version"),
    "upstream_summary_run_at": up.get("run_at"),
    "aggregation": "one value per study per classifier x mode x reference size (per-sample runs summed "
                   "over sample tasks); medians across studies; runs and cells never pooled",
    "inputs": {p: {"sha256": sha(p),
                   "mtime": dt.datetime.fromtimestamp(os.path.getmtime(p)).astimezone().isoformat()}
               for p in inputs},
    "n_studies": int(vals.study.nunique()),
    "excluded_runs": excluded[KEY + ["n_cached", "n_tasks"]].to_dict("records"),
    "outputs": {p: sha(p) for p in [OUT_PNG, OUT_VALUES, OUT_MED, OUT_QA]},
    "figure_mm": [qa["width_mm"], qa["height_mm"]], "dpi": 600,
    "run_at": dt.datetime.now().astimezone().isoformat(timespec="seconds"),
}
json.dump(manifest, open(OUT_MANIFEST, "w"), indent=1)
print(json.dumps(qa, indent=1))
