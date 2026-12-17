#!/usr/bin/env python
"""Supplementary Figure S6 (pipeline compute), version 5: boxplots over the seven studies.

Replaces the scatter-and-fit layout of v4 with one box per classifier x reference size x mode,
drafted in sc-manuscript (documents/compute_audit/fig_compute_simple.py, commit 93b7359).

Inputs (all on disk, written by compute_summary.py from the Nextflow trace files):
  compute_summary.tsv   one row per run (cpu_h, wall_h, peak_rss_gb = largest task peak_rss)
  compute_by_stage.tsv  one row per run x pipeline step (classification cpu_h and peak_rss_gb)
  manifest_compute.json data_version and the sha256 of every trace file compute_summary.py read
Same runs as v4: ref_50, ref_100 and ref_500; queue-capped ref_100 runs and runs that reused
cached tasks (n_cached > 0) are left out (listed in the manifest).

Writes, in this folder (one fixed path each, overwritten on rerun):
  pipeline_compute_v5.png              the figure, 183 mm wide
  pipeline_compute_v5_values.tsv       one row per run, the five plotted values
  pipeline_compute_v5_layout_qa.json   figstyle.check_layout result
  manifest_pipeline_compute_v5.json    input/output sha256, data_version, timestamps, git commit

Layout. x = classifier (colour) x reference cells per type; per group two boxes, filled with solid
whiskers = whole study, open with dashed whiskers = per sample. Box = quartiles, line = median,
whiskers = min to max, dots = one per study (seven). Log y. A CPU hours per run, B wall time per run,
C peak memory per run, D CPU hours of the classification step, E peak memory of the classification
step. Mode legend in the sixth slot.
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
TEXT, AXIS = "#333333", "#666666"   # neutral grays for text and axes
TICKS = [0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 50, 100, 200, 500]
PANELS = [("cpu_h", "CPU hours per run"),
          ("wall_h", "Wall time per run (h)"),
          ("peak_mem_gb", "Peak memory\nper run (GB)"),
          ("classify_cpu_h", "Classification\nCPU hours"),
          ("classify_peak_mem_gb", "Classification peak\nmemory (GB)")]

SUMMARY = os.path.join(HERE, "compute_summary.tsv")
BY_STAGE = os.path.join(HERE, "compute_by_stage.tsv")
UPSTREAM_MANIFEST = os.path.join(HERE, "manifest_compute.json")
P = lambda x: os.path.join(HERE, f"pipeline_compute_v5{x}")  # noqa: E731
OUT_PNG, OUT_VALUES, OUT_QA = P(".png"), P("_values.tsv"), P("_layout_qa.json")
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
assert d[[c for c, _ in PANELS]].notna().all().all(), "missing classification step"
d = d.sort_values(KEY).reset_index(drop=True)
d.to_csv(OUT_VALUES, sep="\t", index=False)
print(d.groupby(["classifier", "mode", "ref_n"]).size().unstack())

# Layout: 2 columns x 3 rows at 183 mm, so each panel has room for 18 boxes and unrotated labels.
fig = plt.figure(figsize=(183 * MM, 215 * MM))
gs = fig.add_gridspec(3, 2, left=0.105, right=0.985, top=0.95, bottom=0.065,
                      hspace=0.5, wspace=0.36)
axes = [fig.add_subplot(gs[i // 2, i % 2]) for i in range(5)]
rng = np.random.default_rng(42)
OFF, W = 0.24, 0.4
RP, GP = 1.3, 3.9   # pitch between reference sizes and between classifiers


def draw_box(ax, x, v, c, filled):
    ls = "-" if filled else (0, (3, 1.6))
    ax.boxplot(v, positions=[x], widths=W, whis=(0, 100), showfliers=False, patch_artist=True,
               boxprops=dict(facecolor=c if filled else "white", edgecolor=c, lw=1.1,
                             alpha=1),
               medianprops=dict(color="white" if filled else c, lw=1.6),
               whiskerprops=dict(color=c, lw=1.1, ls=ls), capprops=dict(color=c, lw=1.1),
               zorder=2)
    jit = rng.uniform(-W * 0.28, W * 0.28, len(v))
    ax.scatter(x + jit, v, s=9, zorder=3, linewidths=0.6,
               facecolors=TEXT if filled else "white", edgecolors=TEXT if filled else c)


for k, (ax, (col, lab)) in enumerate(zip(axes, PANELS)):
    ticks, tlabels = [], []
    for i, c in enumerate(CLF):
        for r, ref in enumerate(REFS):
            xr = i * GP + r * RP
            ticks.append(xr)
            tlabels.append(str(ref))
            for j, m in enumerate(MODES):
                v = d[(d.classifier == c) & (d["mode"] == m) & (d.ref_n == ref)][col].to_numpy()
                draw_box(ax, xr + (-OFF if j == 0 else OFF), v, COL[c], m == "study")
        ax.text(i * GP + RP, 1.01, CLF_LABEL[c], color=TEXT, ha="center", va="bottom",
                fontsize=figstyle.TXT, fontweight="bold", transform=ax.get_xaxis_transform())
        if i:
            ax.axvline(i * GP - (GP - 2 * RP) / 2, color="0.88", lw=0.8, zorder=0)
    ax.set_yscale("log")
    lo, hi = d[col].min(), d[col].max()
    ax.set_ylim(lo / 1.35, hi * 1.35)
    yt = [t for t in TICKS if lo / 1.35 <= t <= hi * 1.35]
    ax.yaxis.set_major_locator(FixedLocator(yt))
    ax.yaxis.set_minor_locator(NullLocator())
    ax.yaxis.set_major_formatter(FuncFormatter(lambda y, _: f"{y:g}"))
    ax.set_xticks(ticks)
    ax.set_xticklabels(tlabels)
    ax.set_xlim(-(GP - 2 * RP) / 2, 2 * GP + 2 * RP + (GP - 2 * RP) / 2)
    ax.set_ylabel(lab, color=TEXT)
    ax.set_xlabel("Reference cells per type", color=TEXT, labelpad=3)
    ax.tick_params(colors=AXIS, labelcolor=TEXT)
    for sp in ax.spines.values():
        sp.set_color(AXIS)
    ax.grid(axis="y", color="0.92", lw=0.6)
    ax.set_axisbelow(True)
    ax.text(-0.22, 1.01, "ABCDE"[k], transform=ax.transAxes, fontsize=figstyle.LET,
            fontweight="bold", color="black", va="bottom", ha="left")

# Sixth slot: legend drawn as two miniature boxes so box fill, median and whisker style all show.
lax = fig.add_subplot(gs[2, 1])
lax.set_xlim(0, 10)
lax.set_ylim(0, 10)
lax.axis("off")
lax.text(0.4, 9.3, "Mode", color=TEXT, fontsize=figstyle.AX, fontweight="bold", va="center")
for row, (m, y0) in enumerate([("study", 6.6), ("sample", 3.4)]):
    filled = m == "study"
    v = y0 + np.array([-1.6, -0.6, 0, 0.5, 1.6])
    lax.boxplot(v, positions=[1.2], widths=0.9, vert=True, whis=(0, 100), showfliers=False,
                patch_artist=True, manage_ticks=False,
                boxprops=dict(facecolor="#7f7f7f" if filled else "white", edgecolor="#7f7f7f", lw=1.1),
                medianprops=dict(color="white" if filled else "#7f7f7f", lw=1.6),
                whiskerprops=dict(color="#7f7f7f", lw=1.1, ls="-" if filled else (0, (3, 1.6))),
                capprops=dict(color="#7f7f7f", lw=1.1))
    lax.scatter([1.05, 1.35], [y0 - 0.3, y0 + 0.25], s=9, linewidths=0.6, zorder=3,
                facecolors=TEXT if filled else "white", edgecolors=TEXT if filled else "#7f7f7f")
    lax.text(2.2, y0 + 0.5, MODE_LABEL[m], color=TEXT, fontsize=figstyle.TXT, va="center")
    lax.text(2.2, y0 - 0.6, "filled box, solid whiskers" if filled else "open box, dashed whiskers",
             color=AXIS, fontsize=figstyle.TXT, va="center")
lax.text(0.4, -0.4, "Box: quartiles; whiskers: range;\ndots: one per study (7)",
         color=AXIS, fontsize=figstyle.TXT, va="bottom")

fig.align_ylabels(axes)
qa = figstyle.save(fig, OUT_PNG, OUT_QA, title_axes=axes)
print("layout QA:", qa)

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
    "outputs": {os.path.relpath(p, os.path.dirname(HERE)): sha(p) for p in [OUT_PNG, OUT_VALUES, OUT_QA]},
    "figure_mm": [183, 215], "dpi": 600,
    "run_at": dt.datetime.now(dt.timezone.utc).astimezone().isoformat(timespec="seconds"),
}, open(OUT_MANIFEST, "w"), indent=1)
print("wrote", OUT_PNG)
