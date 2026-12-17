#!/usr/bin/env python
"""Supplementary Figure S6 (pipeline compute): panels matched to Supplementary Note 7.

Inputs (all on disk, written by compute_summary.py from the Nextflow trace files):
  compute_summary.tsv   one row per run (cpu_h, wall_h, peak_rss_gb = largest task peak_rss, n_cells)
  compute_by_stage.tsv  one row per run x pipeline step (classification cpu_h and peak_rss_gb)
  manifest_compute.json data_version and the sha256 of every trace file compute_summary.py read
Run set as v4: ref_50, ref_100 and ref_500; queue-capped ref_100 runs and runs that reused cached
tasks (n_cached > 0) are left out (listed in the manifest). 123 runs.

Panels (one dot per study on every box; box = quartiles, whiskers = min to max; filled box and solid
whiskers = whole study, open box and dashed whiskers = per sample; log y):
  A CPU hours per run by classifier and reference cells per type (50, 100, 500)
  B wall time per run; gray lines = median of all runs in each mode
  C peak memory per run (largest task); gray lines = median of all runs in each mode
  D CPU hours of the classification step; label above each Seurat per-sample box = median Seurat /
    median scVI RF (per sample) at that reference size
  E peak memory of the classification step; same label
  A to E share the x layout (classifier x 50, 100, 500 reference cells per type); the x title is
  printed once per column, under E (left) and D (right).
  F peak memory vs input cells per study (log-log); one dot per study and mode = median over that
    study's runs (3 classifiers x 3 reference sizes); gray lines = median of all runs in each mode;
    the largest whole-study value is labelled.
Every number drawn as text, or quoted in the caption notes (figure_S6_caption_notes.md), is computed
here and written to pipeline_compute_v5_labels.tsv; its shown_in column says where each one appears.
The figure carries no explanatory note: box, whisker, dot and median-line meanings and the D, E ratio
numbers are explained in the caption (figure_S6_caption_notes.md). Only the mode legend stays.

Writes, in this folder (one fixed path each, overwritten on rerun):
  pipeline_compute_v5.png              the figure, 183 mm wide
  pipeline_compute_v5_values.tsv       one row per run, the plotted values
  pipeline_compute_v5_by_study.tsv     panel F: per study x mode median peak memory and input cells
  pipeline_compute_v5_labels.tsv       every number printed in the figure, with the rows behind it
  pipeline_compute_v5_layout_qa.json   figstyle.check_layout result
  figure_S6_caption_notes.md           caption wording (legend meanings, median and ratio values)
  manifest_pipeline_compute_v5.json    input/output sha256, data_version, timestamps, git commit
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
sys.path.insert(0, os.path.dirname(HERE))
import figstyle  # noqa: E402  (sets rcParams)
from figstyle import PALETTE, MM, PALETTE_TSV  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator  # noqa: E402

CLF = ["rf", "knn", "seurat"]
CLF_LABEL = {"rf": "scVI RF", "knn": "scVI kNN", "seurat": "Seurat"}
COL = {k: PALETTE["classifier"][v] for k, v in CLF_LABEL.items()}
MODES = ["study", "sample"]
MODE_LABEL = {"study": "Whole study", "sample": "Per sample"}
REFS = [50, 100, 500]
TEXT, AXIS, MED = "#333333", "#666666", "#9a9a9a"   # text, axes, median marks
TICKS = [0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 50, 100, 200, 500]

SUMMARY = os.path.join(HERE, "compute_summary.tsv")
BY_STAGE = os.path.join(HERE, "compute_by_stage.tsv")
UPSTREAM_MANIFEST = os.path.join(HERE, "manifest_compute.json")
P = lambda x: os.path.join(HERE, f"pipeline_compute_v5{x}")  # noqa: E731
OUT_PNG, OUT_VALUES, OUT_QA = P(".png"), P("_values.tsv"), P("_layout_qa.json")
OUT_STUDY, OUT_LABELS = P("_by_study.tsv"), P("_labels.tsv")
OUT_MANIFEST = os.path.join(HERE, "manifest_pipeline_compute_v5.json")
KEY = ["study", "classifier", "mode", "ref_n"]

s = pd.read_csv(SUMMARY, sep="\t")
s = s[~s.queue_capped & s.ref_n.isin(REFS)].copy()
excluded = s[s.n_cached > 0].copy()
s = s[s.n_cached == 0].copy()
st = pd.read_csv(BY_STAGE, sep="\t")
st = st[~st.queue_capped & (st.stage == "classification")][KEY + ["cpu_h", "peak_rss_gb"]]
st = st.rename(columns={"cpu_h": "classify_cpu_h", "peak_rss_gb": "classify_peak_mem_gb"})
d = s[KEY + ["n_cells", "n_samples", "cpu_h", "wall_h", "peak_rss_gb"]].rename(
    columns={"peak_rss_gb": "peak_mem_gb"}).merge(st, on=KEY, how="left", validate="1:1")
VALS = ["cpu_h", "wall_h", "peak_mem_gb", "classify_cpu_h", "classify_peak_mem_gb"]
assert d[VALS].notna().all().all(), "missing classification step"
d = d.sort_values(KEY).reset_index(drop=True)
d.to_csv(OUT_VALUES, sep="\t", index=False)
print(d.groupby(["classifier", "mode", "ref_n"]).size().unstack())

# Panel F: per study, then per mode (median over the study's 9 runs; runs are not pooled across studies).
bys = (d.groupby(["study", "mode"]).agg(n_cells=("n_cells", "first"), n_runs=("peak_mem_gb", "size"),
                                        median_peak_mem_gb=("peak_mem_gb", "median"))
       .reset_index().sort_values(["mode", "n_cells"]))
assert (d.groupby("study").n_cells.nunique() == 1).all()
bys.to_csv(OUT_STUDY, sep="\t", index=False)

# Every number printed on the figure.
labels = []


def lab(name, value, rows, detail, shown_in="not shown"):
    labels.append(dict(label=name, value=value, n_runs=int(len(rows)), detail=detail, shown_in=shown_in))
    return value


mode_med = {}
for m in MODES:
    r = d[d["mode"] == m]
    mode_med[("wall_h", m)] = lab(f"median_wall_h_{m}", r.wall_h.median(), r, "all runs, all reference sizes",
                                  "B gray dashed line (unlabelled); value in caption")
    mode_med[("peak_mem_gb", m)] = lab(f"median_peak_mem_gb_{m}", r.peak_mem_gb.median(), r,
                                       "all runs, all reference sizes",
                                       "C gray dashed line, F labelled line; value in caption")
ratio = {}
for col in ["classify_cpu_h", "classify_peak_mem_gb"]:
    for m in MODES:
        for ref in REFS + ["all"]:
            r = d[d["mode"] == m] if ref == "all" else d[(d["mode"] == m) & (d.ref_n == ref)]
            a, b = r[r.classifier == "seurat"][col], r[r.classifier == "rf"][col]
            where = "pooled over reference sizes 50, 100, 500" if ref == "all" else f"ref {ref}"
            ratio[(col, m, ref)] = lab(f"ratio_{col}_seurat_over_rf_{m}_ref{ref}", a.median() / b.median(),
                                       pd.concat([a, b]), f"median Seurat / median scVI RF over studies, "
                                       f"{MODE_LABEL[m].lower()}, {where}",
                                       f"{'D' if col == 'classify_cpu_h' else 'E'} number above Seurat {ref}"
                                       if (m == "sample" and ref != "all") else "not shown")
top = bys[bys["mode"] == "study"].sort_values("median_peak_mem_gb").iloc[-1]
lab("max_study_median_peak_mem_gb_whole_study", top.median_peak_mem_gb,
    d[(d.study == top.study) & (d["mode"] == "study")], f"{top.study}, {top.n_cells} cells", "F label")
pd.DataFrame(labels).to_csv(OUT_LABELS, sep="\t", index=False)

# Layout: 2 columns x 3 rows at 183 mm, one-row legend strip below. Margins are set in mm so the
# panels keep the size they had at 240 mm (top 10.1 mm, panel block 187.9 mm); the bottom margin holds
# the x titles (11 mm) and the legend row.
W_MM, H_MM = 183, 223
LEG_MM, XT_MM = 12, 13            # legend row height; space for x tick labels and title above it
fig = plt.figure(figsize=(W_MM * MM, H_MM * MM))
gs = fig.add_gridspec(3, 2, left=0.105, right=0.975, top=1 - 10.08 / H_MM,
                      bottom=(LEG_MM + XT_MM) / H_MM,
                      hspace=0.5, wspace=0.36)
axes = [fig.add_subplot(gs[i // 2, i % 2]) for i in range(6)]
rng = np.random.default_rng(42)
OFF, W = 0.24, 0.4


def draw_box(ax, x, v, c, filled, w=W):
    ls = "-" if filled else (0, (3, 1.6))
    ax.boxplot(v, positions=[x], widths=w, whis=(0, 100), showfliers=False, patch_artist=True,
               manage_ticks=False,
               boxprops=dict(facecolor=c if filled else "white", edgecolor=c, lw=1.1),
               medianprops=dict(color="white" if filled else c, lw=1.6),
               whiskerprops=dict(color=c, lw=1.1, ls=ls), capprops=dict(color=c, lw=1.1), zorder=2)
    jit = rng.uniform(-w * 0.28, w * 0.28, len(v))
    ax.scatter(x + jit, v, s=9, zorder=3, linewidths=0.6,
               facecolors=TEXT if filled else "white", edgecolors=TEXT if filled else c)


def log_y(ax, lo, hi, pad=1.35, top=1.35):
    ax.set_yscale("log")
    ax.set_ylim(lo / pad, hi * top)
    ax.yaxis.set_major_locator(FixedLocator([t for t in TICKS if lo / pad <= t <= hi * top]))
    ax.yaxis.set_minor_locator(NullLocator())
    ax.yaxis.set_major_formatter(FuncFormatter(lambda y, _: f"{y:g}"))


def style(ax, ylab, xlab, letter):
    ax.set_ylabel(ylab, color=TEXT)
    ax.set_xlabel(xlab, color=TEXT, labelpad=3)
    ax.tick_params(colors=AXIS, labelcolor=TEXT)
    for sp in ax.spines.values():
        sp.set_color(AXIS)
    ax.grid(axis="y", color="0.92", lw=0.6)
    ax.set_axisbelow(True)
    ax.text(-0.22, 1.01, letter, transform=ax.transAxes, fontsize=figstyle.LET,
            fontweight="bold", color="black", va="bottom", ha="left")


def hline(ax, y, text, va, x, ha):
    """Gray dashed median line with a short value label at data x (keeps clear of boxes and dots)."""
    ax.axhline(y, color=MED, lw=0.9, ls=(0, (4, 2)), zorder=1)
    ax.text(x, y * (1.07 if va == "bottom" else 1 / 1.07), text, color=AXIS, ha=ha, va=va,
            fontsize=figstyle.TXT, zorder=4)


# A to E: x = classifier x reference cells per type; two boxes (modes) per position.
PANELS = [("cpu_h", "CPU hours per run"),
          ("wall_h", "Wall time per run (h)"),
          ("peak_mem_gb", "Peak memory\nper run (GB)"),
          ("classify_cpu_h", "Classification CPU\nhours per run"),
          ("classify_peak_mem_gb", "Classification peak\nmemory per run (GB)")]
RP, GP = 1.3, 3.9   # pitch between reference sizes and between classifiers
XL = -(GP - 2 * RP) / 2
XR = 2 * GP + 2 * RP - XL
MEDLINE = ("wall_h", "peak_mem_gb")
for k, (col, ylab) in enumerate(PANELS):
    ax = axes[k]
    ticks, tl = [], []
    for i, c in enumerate(CLF):
        for r, ref in enumerate(REFS):
            xr = i * GP + r * RP
            ticks.append(xr)
            tl.append(str(ref))
            for j, m in enumerate(MODES):
                v = d[(d.classifier == c) & (d["mode"] == m) & (d.ref_n == ref)][col].to_numpy()
                draw_box(ax, xr + (-OFF if j == 0 else OFF), v, COL[c], m == "study")
        ax.text(i * GP + RP, 1.01, CLF_LABEL[c], color=TEXT, ha="center", va="bottom",
                fontsize=figstyle.TXT, fontweight="bold", transform=ax.get_xaxis_transform())
        if i:
            ax.axvline(i * GP + XL, color="0.88", lw=0.8, zorder=0)
    lo, hi = d[col].min(), d[col].max()
    if col in MEDLINE:
        lo = min(lo, mode_med[(col, "sample")])
        for m in MODES:   # values given in the caption (no free x range for an in-panel label)
            ax.axhline(mode_med[(col, m)], color=MED, lw=0.9, ls=(0, (4, 2)), zorder=1)
    log_y(ax, lo, hi, top=3.0 if col.startswith("classify") else 1.35)
    if col.startswith("classify"):
        # Seurat / scVI RF median ratio, per sample, at each reference size, in a row above the Seurat boxes.
        for r, ref in enumerate(REFS):
            ax.text(2 * GP + r * RP, 0.95, f"{ratio[(col, 'sample', ref)]:.0f}", color=COL["seurat"],
                    ha="center", va="top", fontsize=figstyle.TXT, transform=ax.get_xaxis_transform())
    ax.set_xticks(ticks)
    ax.set_xticklabels(tl)
    ax.set_xlim(XL, XR)
    # One x title per column, under the lowest boxplot panel of that column (E left, D right).
    style(ax, ylab, "Reference cells per type" if k in (3, 4) else "", "ABCDE"[k])

# F: peak memory vs input cells, one dot per study and mode.
ax = axes[5]
for m in MODES:
    b = bys[bys["mode"] == m]
    filled = m == "study"
    ax.scatter(b.n_cells, b.median_peak_mem_gb, s=30, zorder=3, linewidths=1.1,
               facecolors=TEXT if filled else "white", edgecolors=TEXT)
ax.set_xscale("log")
xs = [10000, 20000, 50000, 100000, 200000]
ax.xaxis.set_major_locator(FixedLocator(xs))
ax.xaxis.set_minor_locator(NullLocator())
ax.xaxis.set_major_formatter(FuncFormatter(lambda x, _: f"{x / 1000:g}k"))
ax.set_xlim(bys.n_cells.min() / 1.4, bys.n_cells.max() * 1.4)
log_y(ax, min(bys.median_peak_mem_gb.min(), mode_med[("peak_mem_gb", "sample")]),
      bys.median_peak_mem_gb.max(), top=1.6)
ax.yaxis.set_major_locator(FixedLocator([t for t in [2, 5, 10, 20, 50, 100]
                                         if ax.get_ylim()[0] <= t <= ax.get_ylim()[1]]))
XLAB = np.sqrt(bys.n_cells.min() * bys.n_cells.max()) * 1.8   # empty band between the mid-size and largest studies
for m, va in [("study", "top"), ("sample", "bottom")]:
    v = mode_med[("peak_mem_gb", m)]
    hline(ax, v, f"{v:.1f} GB", va, XLAB, "center")
ax.annotate(f"{top.median_peak_mem_gb:.1f} GB", (top.n_cells, top.median_peak_mem_gb),
            xytext=(-8, 0), textcoords="offset points", ha="right", va="center",
            color=TEXT, fontsize=figstyle.TXT)
style(ax, "Peak memory per run,\nstudy median (GB)", "Input cells per study", "F")

# Legend row below the panels: one glyph per mode, centered.
lax = fig.add_axes([0, 0, 1, LEG_MM / H_MM])
lax.set_xlim(0, W_MM)
lax.set_ylim(0, LEG_MM)
lax.axis("off")
for m, x0 in [("study", 26), ("sample", 106)]:
    filled = m == "study"
    v = LEG_MM / 2 + np.array([-4.6, -2.2, 0, 1.6, 4.6])
    lax.boxplot(v, positions=[x0], widths=4.6, whis=(0, 100), showfliers=False,
                patch_artist=True, manage_ticks=False,
                boxprops=dict(facecolor="#7f7f7f" if filled else "white", edgecolor="#7f7f7f", lw=1.1),
                medianprops=dict(color="white" if filled else "#7f7f7f", lw=1.6),
                whiskerprops=dict(color="#7f7f7f", lw=1.1, ls="-" if filled else (0, (3, 1.6))),
                capprops=dict(color="#7f7f7f", lw=1.1))
    lax.scatter([x0 - 0.9, x0 + 0.9], [LEG_MM / 2 - 1.1, LEG_MM / 2 + 0.8], s=9, linewidths=0.6, zorder=3,
                facecolors=TEXT if filled else "white", edgecolors=TEXT if filled else "#7f7f7f")
    t = lax.text(x0 + 4.5, LEG_MM / 2, MODE_LABEL[m], color=TEXT, fontsize=figstyle.AX, va="center")
    lax.annotate("  (filled, solid whiskers)" if filled else "  (open, dashed whiskers)",
                 xy=(1, 0.5), xycoords=t, va="center", ha="left", color=AXIS, fontsize=figstyle.TXT)

# Caption notes: the wording that used to sit in the figure, with numbers from this run.
OUT_CAPTION = os.path.join(HERE, "figure_S6_caption_notes.md")
with open(OUT_CAPTION, "w") as fh:
    fh.write(
        "# Figure S6 caption notes\n\n"
        "Written by fig_compute_v5.py; numbers come from pipeline_compute_v5_labels.tsv. This text was "
        "removed from the figure and belongs in the caption.\n\n"
        "- Boxes show quartiles, whiskers show the range, and dots show one study each.\n"
        "- Filled boxes with solid whiskers show whole-study runs; open boxes with dashed whiskers show "
        "per-sample runs (panel F: filled dots whole study, open dots per sample).\n"
        "- Gray dashed lines show the median of all runs in each mode, over all classifiers and reference "
        "sizes: B, {:.2f} h per sample and {:.2f} h whole study; C and F, {:.1f} GB per sample and {:.1f} GB "
        "whole study.\n"
        "- Numbers above the Seurat boxes in D and E give the median Seurat / median scVI RF ratio per "
        "sample at each reference size (D: {}; E: {} for 50, 100, 500 cells per type).\n"
        "- Panel F shows one dot per study and mode: the median over that study's runs (three classifiers "
        "x three reference sizes). The labelled point is the largest whole-study median ({}, "
        "{:.1f} GB).\n".format(
            mode_med[("wall_h", "sample")], mode_med[("wall_h", "study")],
            mode_med[("peak_mem_gb", "sample")], mode_med[("peak_mem_gb", "study")],
            ", ".join(f"{ratio[('classify_cpu_h', 'sample', r)]:.0f}" for r in REFS),
            ", ".join(f"{ratio[('classify_peak_mem_gb', 'sample', r)]:.0f}" for r in REFS),
            top.study, top.median_peak_mem_gb))

fig.align_ylabels(axes[0::2])
fig.align_ylabels(axes[1::2])
qa = figstyle.save(fig, OUT_PNG, OUT_QA, title_axes=axes)
print("layout QA:", qa)
print(pd.DataFrame(labels))

sha = lambda p: hashlib.sha256(open(p, "rb").read()).hexdigest()  # noqa: E731
try:
    commit = subprocess.check_output(["git", "-C", HERE, "rev-parse", "HEAD"], text=True).strip()
    dirty = subprocess.check_output(["git", "-C", HERE, "status", "--porcelain", "--",
                                     os.path.basename(__file__)], text=True).strip() != ""
except Exception:
    commit, dirty = "unknown", None
up = json.load(open(UPSTREAM_MANIFEST))
inputs = [SUMMARY, BY_STAGE, UPSTREAM_MANIFEST, os.path.join(os.path.dirname(HERE), "figstyle.py"),
          PALETTE_TSV, os.path.abspath(__file__)]
json.dump({
    "script": os.path.relpath(os.path.abspath(__file__), os.path.dirname(HERE)),
    "git_commit_at_run": commit,
    "script_uncommitted_at_run": dirty,
    "data_version": up["data_version"],
    "upstream_summary_run_at": up["run_at"],
    "n_runs_plotted": int(len(d)),
    "excluded_runs": excluded[KEY].to_dict("records"),
    "excluded_runs_reason": "queue-capped ref_100 runs left out (as v4); runs that reused cached "
                            "tasks (n_cached > 0) dropped because their traces are incomplete (as v4)",
    "inputs": {os.path.relpath(p, os.path.dirname(HERE)): sha(p) for p in inputs},
    "outputs": {os.path.relpath(p, os.path.dirname(HERE)): sha(p)
                for p in [OUT_PNG, OUT_VALUES, OUT_STUDY, OUT_LABELS, OUT_QA, OUT_CAPTION]},
    "figure_mm": [W_MM, H_MM], "dpi": 600,
    "run_at": dt.datetime.now(dt.timezone.utc).astimezone().isoformat(timespec="seconds"),
}, open(OUT_MANIFEST, "w"), indent=1)
print("wrote", OUT_PNG)
