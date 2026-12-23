#!/usr/bin/env python
"""Supplementary Figure S6 (pipeline compute), version 4: v3 without runs that reused cached tasks, classifiers dodged in D.

Inputs (all on disk, written by compute_summary.py from the Nextflow trace files):
  compute_summary.tsv   one row per run; peak_rss_gb = largest peak_rss of any task in the run
  compute_by_stage.tsv  one row per run x pipeline step; peak_rss_gb = largest task peak_rss in that step
  manifest_compute.json data_version and the sha256 of every trace file compute_summary.py read
Same runs as fig_compute.py and v2: ref_50, ref_100 and ref_500; queue-capped ref_100 runs left out,
and (new in v4) any run that reused cached tasks is dropped (listed in the manifest).

Writes, in this folder (v1 to v3 outputs are left untouched):
  pipeline_compute_v4.png              the figure, 176 mm wide
  pipeline_compute_v3_fits.tsv         OLS fits of log10 metric on log10 cells (method of fig_compute.py)
  pipeline_compute_v3_claims.tsv       the Supplementary Note 7 quantities as computed here
  pipeline_compute_v3_stage_memory.tsv data behind panel D
  pipeline_compute_v3_layout_qa.json   figstyle.check_layout result
  manifest_pipeline_compute_v4.json    input/output sha256, data_version, timestamps, fit choice

Layout. Color = classifier; filled marker / solid line = whole study, open marker / dashed line =
per sample; marker shape = reference cells per type (triangle 50, circle 100, square 500).
A: CPU hours and B: peak memory against input cells, one small panel per classifier, every run
plotted. Lines are OLS fits on all runs of each classifier and mode (log-log): 21 per sample,
20 whole study after the exclusion. C: wall time per run by reference size, median over the seven studies with a
min-max bar; gray lines = median over all runs of each mode. D: peak memory per run in each
pipeline step, box (median, quartiles, min-max whiskers) plus one dot per run.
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
MARK = {50: "^", 100: "o", 500: "s"}
STAGES = ["qc_report", "query", "reference", "classification"]
STAGE_LABEL = {"qc_report": "QC", "query": "Query", "reference": "Reference",
               "classification": "Classify"}
GRAY = "#7f7f7f"
TICKS = [0.05, 0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 50, 100, 200]

SUMMARY = os.path.join(HERE, "compute_summary.tsv")
BY_STAGE = os.path.join(HERE, "compute_by_stage.tsv")
UPSTREAM_MANIFEST = os.path.join(HERE, "manifest_compute.json")
P = lambda x: os.path.join(HERE, f"pipeline_compute_v4{x}")  # noqa: E731
OUT_PNG, OUT_FITS, OUT_CLAIMS = P(".png"), P("_fits.tsv"), P("_claims.tsv")
OUT_STAGE, OUT_QA = P("_stage_memory.tsv"), P("_layout_qa.json")
OUT_MANIFEST = os.path.join(HERE, "manifest_pipeline_compute_v4.json")

s = pd.read_csv(SUMMARY, sep="\t")
s = s[~s.queue_capped & s.ref_n.isin(REFS)].copy()
KEY = ["study", "classifier", "mode", "ref_n"]
# Runs that reused cached tasks report only the tasks that reran (Methods: cached tasks excluded),
# so the whole run is dropped from every panel and fit.
excluded = s[s.n_cached > 0].copy()
s = s[s.n_cached == 0].copy()
st = pd.read_csv(BY_STAGE, sep="\t")
st = st[~st.queue_capped & st.ref_n.isin(REFS)].copy()
st = st.merge(s[KEY], on=KEY, how="inner")
assert len(st.drop_duplicates(["study", "classifier", "mode", "ref_n"])) == len(s)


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

ranges = s.groupby(["classifier", "mode", "ref_n"]).wall_h.agg(["median", "min", "max"]).reset_index()
pooled_wall = s.groupby("mode").wall_h.median()

# Supplementary Note 7 claims, as computed from the same runs
claims = []
for m in MODES:
    d = s[s["mode"] == m]
    top = d.loc[d.peak_rss_gb.idxmax()]
    claims += [
        {"claim": "median_peak_rss_gb", "mode": m, "value": d.peak_rss_gb.median(), "detail": f"{len(d)} runs"},
        {"claim": "max_peak_rss_gb", "mode": m, "value": top.peak_rss_gb,
         "detail": f"{top.study} {top.classifier} ref_{top.ref_n} {top.peak_rss_process} ({top.n_cells} cells)"},
        {"claim": "median_wall_h", "mode": m, "value": d.wall_h.median(), "detail": f"{len(d)} runs"},
        {"claim": "runs_whose_peak_task_is_PROCESS_QC", "mode": m,
         "value": int((d.peak_rss_process == "PROCESS_QC").sum()), "detail": f"of {len(d)} runs"},
    ]
    for stg in STAGES:
        v = st[(st["mode"] == m) & (st.stage == stg)].peak_rss_gb
        claims.append({"claim": f"median_peak_rss_gb_{stg}", "mode": m, "value": v.median(),
                       "detail": f"max {v.max():g}; {v.notna().sum()} runs"})
claims = pd.DataFrame(claims)


def log_y(ax, lo, hi, pad=1.5):
    ax.set_yscale("log")
    ax.set_ylim(lo / pad, hi * pad)
    ax.yaxis.set_major_locator(FixedLocator([t for t in TICKS if lo / pad <= t <= hi * pad]))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    ax.yaxis.set_minor_locator(NullLocator())
    ax.grid(True, axis="y", color="#ebebeb", lw=0.6)
    ax.set_axisbelow(True)


W, H = 176 * MM, 225 * MM
fig = plt.figure(figsize=(W, H))
L, R = 0.105, 0.985
gs_top = fig.add_gridspec(2, 3, left=L, right=R, top=0.875, bottom=0.42, hspace=0.42, wspace=0.10)
gs_bot = fig.add_gridspec(1, 2, left=L, right=R, top=0.30, bottom=0.085, wspace=0.30,
                          width_ratios=[1, 1.15])

# A, B: every run, one small panel per classifier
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
            d = s[(s.classifier == c) & (s["mode"] == m)]
            for r in REFS:
                dr = d[d.ref_n == r]
                ax.scatter(dr.n_cells, dr[y], marker=MARK[r], s=26, lw=1.0, zorder=3,
                           edgecolor=COL[c], facecolor=COL[c] if m == "study" else "white",
                           alpha=0.9)
            f = fits[(fits.metric == y) & (fits.classifier == c) & (fits["mode"] == m)
                     & (fits.ref_n == "pooled")].iloc[0]
            xs = np.logspace(np.log10(d.n_cells.min()), np.log10(d.n_cells.max()), 50)
            ax.plot(xs, 10 ** (f.intercept + f.slope * np.log10(xs)), ls=LS[m],
                    color=COL[c], lw=1.5, zorder=2)
            handles.append(Line2D([], [], color=COL[c], ls=LS[m], lw=1.5, label=f"{f.slope:.2f}"))
        ax.legend(handles=handles, title="Slope", loc="upper left", handlelength=2.0,
                  handletextpad=0.4, borderaxespad=0.2, labelspacing=0.2, alignment="left")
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
    ends = [10 ** (pf.intercept + pf.slope * np.log10(v)) for v in (s.n_cells.min(), s.n_cells.max())]
    lo = min(s[y].min(), *[e.min() for e in ends])
    hi = max(s[y].max(), *[e.max() for e in ends])
    log_y(axes[0], lo, hi * 2.6)  # headroom for the slope legend
    axes[0].set_ylabel(ylab)
    rows[y] = axes

# C: wall time, median over studies with min-max bar; gray lines = pooled median per mode
axC, axD = fig.add_subplot(gs_bot[0, 0]), fig.add_subplot(gs_bot[0, 1])
order = [(c, m) for c in CLF for m in MODES]
off = {k: (i - (len(order) - 1) / 2) * 0.13 for i, k in enumerate(order)}
for m in MODES:
    axC.axhline(pooled_wall[m], color=GRAY, lw=1.2, ls=LS[m], zorder=1)
for gi, r in enumerate(REFS):
    for c, m in order:
        q = ranges[(ranges.classifier == c) & (ranges["mode"] == m) & (ranges.ref_n == r)].iloc[0]
        x = gi + off[(c, m)]
        axC.plot([x, x], [q["min"], q["max"]], color=COL[c], lw=1.4,
                 ls="-" if m == "study" else (0, (2, 1.2)), zorder=2)
        axC.scatter([x], [q["median"]], marker=MARK[r], s=38, lw=1.3, zorder=3, edgecolor=COL[c],
                    facecolor=COL[c] if m == "study" else "white")
log_y(axC, s.wall_h.min(), s.wall_h.max() * 3.5)
axC.legend(handles=[Line2D([], [], color=GRAY, ls=LS[m], lw=1.2,
                           label=f"{pooled_wall[m]:.2f} h") for m in MODES],
           title="Median, all runs", loc="upper left", ncol=2, handlelength=2.0,
           handletextpad=0.4, columnspacing=0.8, borderaxespad=0.2, alignment="left")
for gi in range(len(REFS) - 1):
    axC.axvline(gi + 0.5, color="#d0d0d0", lw=0.8)
axC.set_xticks(range(len(REFS)))
axC.set_xticklabels([str(r) for r in REFS])
axC.tick_params(axis="x", length=0)
axC.set_xlim(-0.5, len(REFS) - 0.5)
axC.set_xlabel("Reference cells per type")
axC.set_ylabel("Wall time per run (h)")

# D: peak memory by pipeline step, box per step x mode, dot per run colored by classifier
rng = np.random.default_rng(0)
stage_rows = []
for si, stg in enumerate(STAGES):
    for mi, m in enumerate(MODES):
        d = st[(st.stage == stg) & (st["mode"] == m)].dropna(subset=["peak_rss_gb"])
        x = si + (mi - 0.5) * 0.38
        axD.boxplot(d.peak_rss_gb, positions=[x], widths=0.30, patch_artist=True,
                    showfliers=False, whis=(0, 100),
                    boxprops={"facecolor": "#d9d9d9" if m == "study" else "white",
                              "edgecolor": "#333333", "lw": 1.0,
                              "linestyle": "-" if m == "study" else (0, (3, 1.5))},
                    medianprops={"color": "#000000", "lw": 1.6},
                    whiskerprops={"color": "#333333", "lw": 1.0},
                    capprops={"color": "#333333", "lw": 1.0})
        for ki, c in enumerate(CLF):  # dodged by classifier so shared steps do not hide RF
            dc = d[d.classifier == c]
            axD.scatter(x + (ki - 1) * 0.095 + rng.uniform(-0.025, 0.025, len(dc)), dc.peak_rss_gb, s=9, lw=0.6,
                        zorder=3, edgecolor=COL[c], facecolor=COL[c] if m == "study" else "white",
                        alpha=0.85)
        stage_rows.append({"stage": stg, "mode": m, "n_runs": len(d),
                           "median": d.peak_rss_gb.median(), "q1": d.peak_rss_gb.quantile(0.25),
                           "q3": d.peak_rss_gb.quantile(0.75), "min": d.peak_rss_gb.min(),
                           "max": d.peak_rss_gb.max()})
log_y(axD, st.peak_rss_gb[st.peak_rss_gb > 0].min(), st.peak_rss_gb.max(), pad=1.4)
for si in range(len(STAGES) - 1):
    axD.axvline(si + 0.5, color="#d0d0d0", lw=0.8)
axD.set_xticks(range(len(STAGES)))
axD.set_xticklabels([STAGE_LABEL[x] for x in STAGES])
axD.tick_params(axis="x", length=0)
axD.set_xlim(-0.5, len(STAGES) - 0.5)
axD.set_xlabel("Pipeline step")
axD.set_ylabel("Peak memory (GB)")

for ax, Lt in [(rows["cpu_h"][0], "A"), (rows["peak_rss_gb"][0], "B"), (axC, "C"), (axD, "D")]:
    bb = ax.get_position()
    fig.text(bb.x0 - (0.095 if Lt != "D" else 0.085), bb.y1 + 0.012, Lt,
             fontsize=figstyle.LET, fontweight="bold", va="bottom", ha="left")

h = [Line2D([], [], color=COL[c], marker="o", ls="", ms=7, label=CLF_LABEL[c]) for c in CLF]
h += [Line2D([], [], color="#333333", ls=LS[m], lw=1.5, marker="o", ms=6,
             markerfacecolor="#333333" if m == "study" else "white", label=MODE_LABEL[m])
      for m in MODES]
fig.legend(handles=h, loc="upper center", ncol=5, frameon=False, bbox_to_anchor=(0.53, 0.998),
           handlelength=2.2, columnspacing=1.1, handletextpad=0.4)
h2 = [Line2D([], [], ls="", marker="", label="Reference cells per type:")]
h2 += [Line2D([], [], color="#333333", marker=MARK[r], ls="", ms=7, markerfacecolor="#333333",
              label=str(r)) for r in REFS]
fig.legend(handles=h2, loc="upper center", ncol=4, frameon=False, bbox_to_anchor=(0.53, 0.962),
           handlelength=1.0, handletextpad=0.3, columnspacing=1.2)

qa = check_layout(fig)
json.dump(qa, open(OUT_QA, "w"), indent=2)
if qa["failures"]:
    raise RuntimeError("Figure QA failed: " + "; ".join(qa["failures"]))
fig.savefig(OUT_PNG, dpi=600, facecolor="white")
plt.close(fig)

fits.to_csv(OUT_FITS, sep="\t", index=False, float_format="%.4g")
claims.to_csv(OUT_CLAIMS, sep="\t", index=False, float_format="%.4g")
pd.DataFrame(stage_rows).to_csv(OUT_STAGE, sep="\t", index=False, float_format="%.4g")


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


up = json.load(open(UPSTREAM_MANIFEST))
traces = {p: h for p, h in up["inputs"].items() if p.endswith("trace.txt")}
trace_mismatch = [p for p, h in traces.items() if not os.path.exists(p) or sha(p) != h]
try:
    commit = subprocess.check_output(["git", "-C", HERE, "rev-parse", "HEAD"], text=True).strip()
except Exception:
    commit = None
inputs = [SUMMARY, BY_STAGE, UPSTREAM_MANIFEST, os.path.join(os.path.dirname(os.path.dirname(HERE)), "figstyle.py"),
          PALETTE_TSV, os.path.abspath(__file__)]
manifest = {
    "script": os.path.abspath(__file__),
    "git_commit_at_run": commit,
    "data_version": up.get("data_version"),
    "upstream_summary_run_at": up.get("run_at"),
    "fits": "OLS of log10(metric) on log10(input cells) over all runs of each classifier x mode "
            "(7 studies x 3 reference sizes = 21 runs; 20 for whole study after the exclusion); n_runs per fit in the fits TSV",
    "inputs": {p: {"sha256": sha(p),
                   "mtime": dt.datetime.fromtimestamp(os.path.getmtime(p)).astimezone().isoformat()}
               for p in inputs},
    "trace_files_checked": len(traces), "trace_files_changed_since_summary": trace_mismatch,
    "n_runs_plotted": int(len(s)),
    "excluded_runs": excluded[KEY + ["n_cached", "n_tasks"]].to_dict("records"),
    "excluded_runs_reason": "run reused cached tasks (n_cached > 0); only the tasks that reran are in "
        "the trace, so CPU, wall time and step memory are incomplete. Dropped from every panel and fit "
        "(Methods: cached tasks excluded). v1 to v3 kept them.",
    "outputs": {p: sha(p) for p in [OUT_PNG, OUT_FITS, OUT_CLAIMS, OUT_STAGE, OUT_QA]},
    "figure_mm": [qa["width_mm"], qa["height_mm"]], "dpi": 600,
    "run_at": dt.datetime.now().astimezone().isoformat(timespec="seconds"),
}
json.dump(manifest, open(OUT_MANIFEST, "w"), indent=1)
print(json.dumps(qa, indent=1))
print(claims.to_string(index=False))
print("trace files checked", len(traces), "changed", len(trace_mismatch))
