#!/usr/bin/env python3
"""Figure: per-sample subclass F1, baseline vs it5n reference balancing, per author cell type, mouse (cutoff 0),
at 100 and 500 query cells per sample.

Reads per_sample_metrics.tsv.gz (100 query cells per sample, written by it5n_all_types.py) and
per_sample_metrics_querycells.tsv.gz (500 query cells per sample, written by it5n_all_types_querycells.py);
no metrics recomputed. Per-sample F1 is averaged over the three references within each sample, the same
reference averaging as metrics_base_vs_it5n*.tsv (mean_of_refs); the script checks that the sample means
reproduce both tables. N = 500 reference cells only, the sc-annotation-pipeline subsample_ref default.
Paired Wilcoxon signed-rank per row and query size (BH q within each query size) in
it5n_vs_base_by_type_wilcoxon.tsv (query_cells column). One facet per classifier; rows are author cell types.

Run: /usr/bin/python3 it5n_vs_base_by_type.py
"""
import argparse
import hashlib
import json
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import Patch
from scipy.stats import wilcoxon

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent.parent.parent))
import figstyle as fs  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("--N", type=int, default=500)  # sc-annotation-pipeline-rachel-dev/nextflow.config subsample_ref
args = ap.parse_args()
N = args.N
METHODS = ["scvi_knn", "scvi_rf", "seurat"]
STUDIES = {"GSE124952": "PFC", "GSE185454": "Hippocampus"}
SCHEMES = ["baseline", "it5n"]
QSIZES = [100, 500]
SHORT = {"Cortical glutamatergic": "Cortical glut.", "Oligodendrocyte": "Oligodendro."}
SRC = {100: dict(per_sample=HERE / "per_sample_metrics.tsv.gz", metrics=HERE / "metrics_base_vs_it5n.tsv",
                 upstream=HERE / "manifest.json"),
       500: dict(per_sample=HERE / "per_sample_metrics_querycells.tsv.gz",
                 metrics=HERE / "metrics_base_vs_it5n_querycells.tsv", upstream=HERE / "manifest_querycells.json")}
PALETTE_TSV = HERE.parent.parent.parent / "manuscript_palette.tsv"
INPUTS = [SRC[q][k] for q in QSIZES for k in ("per_sample", "metrics")] + [PALETTE_TSV]
UPSTREAMS = [SRC[q]["upstream"] for q in QSIZES]
PNG = HERE / "it5n_vs_base_by_type.png"
QA = HERE / "it5n_vs_base_by_type_layout_qa.json"
TESTS = HERE / "it5n_vs_base_by_type_wilcoxon.tsv"
MANIFEST = HERE / "manifest_it5n_vs_base_by_type.json"


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


smps, cells, nsamp, max_dev = [], {}, {}, {}
for qc in QSIZES:
    ps = pd.read_csv(SRC[qc]["per_sample"], sep="\t")
    ps = ps[(ps.key == "subclass") & (ps.N == N)]
    g = ["scheme", "method", "study", "query", "cell_type"]
    smp = ps.groupby(g).f1.mean().reset_index()  # mean over references within sample
    # check: mean over samples reproduces the metrics table (mean_of_refs)
    met = pd.read_csv(SRC[qc]["metrics"], sep="\t")
    met = met[(met.reference == "mean_of_refs") & (met.key == "subclass") & (met.N == N)]
    chk = smp.groupby(["scheme", "method", "study", "cell_type"]).f1.mean().unstack("scheme")
    ref = met.set_index(["method", "study", "cell_type"])[["f1_baseline", "f1_it5n"]]
    j = chk.join(ref, how="inner")
    max_dev[qc] = float(np.nanmax(np.abs(j[["baseline", "it5n"]].values - j[["f1_baseline", "f1_it5n"]].values)))
    assert max_dev[qc] < 1e-3, (qc, max_dev[qc])
    smp["query_cells"] = qc
    smps.append(smp)
    cells[qc] = (ps[ps.scheme == "baseline"].drop_duplicates(["study", "query", "cell_type"])
                 .groupby(["study", "cell_type"]).support.mean())
    nsamp[qc] = ps.groupby("study")["query"].nunique()
smp = pd.concat(smps, ignore_index=True)
# types scored under both schemes at both query sizes (drops Hippocampal glutamatergic, no it5n score)
both = smp.dropna(subset=["f1"]).groupby(["study", "cell_type"])[["scheme", "query_cells"]].nunique()
keep = both[(both.scheme == 2) & (both.query_cells == 2)].index
smp = smp.set_index(["study", "cell_type"]).loc[keep].reset_index()
assert nsamp[100].equals(nsamp[500])

rows = []
for st in STUDIES:
    types = sorted(smp[smp.study == st].cell_type.unique(), key=lambda t: -cells[500][(st, t)])
    rows += [(st, t) for t in types]

# paired Wilcoxon signed-rank per cell type x classifier x query size (pairs = samples);
# BH across the tests of each query size
tests = []
for qc in QSIZES:
    tq = []
    for m in METHODS:
        for st, t in rows:
            w = (smp[(smp.query_cells == qc) & (smp.method == m) & (smp.study == st) & (smp.cell_type == t)]
                 .pivot(index="query", columns="scheme", values="f1").dropna())
            d = w.it5n - w.baseline
            p = 1.0 if (d == 0).all() else float(wilcoxon(w.it5n, w.baseline).pvalue)
            tq.append(dict(query_cells=qc, method=m, study=st, cell_type=t, n=len(w),
                           median_baseline=w.baseline.median(), median_it5n=w.it5n.median(),
                           median_diff=d.median(), p=p))
    tq = pd.DataFrame(tq)
    o = np.argsort(tq.p.values)
    q = tq.p.values[o] * len(tq) / np.arange(1, len(tq) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1].clip(max=1)
    tq.loc[tq.index[o], "q"] = q
    tests.append(tq)
tests = pd.concat(tests, ignore_index=True)
tests["stars"] = np.select([tests.q < 0.001, tests.q < 0.01, tests.q < 0.05], ["***", "**", "*"], "")
tests.to_csv(TESTS, sep="\t", index=False, float_format="%.4g")
star = tests.set_index(["query_cells", "method", "study", "cell_type"]).stars

fig, axes = plt.subplots(1, 3, figsize=(fs.FULL_W, 235 * fs.MM), sharey=True)
TOP, BOT = 0.875, 0.075
fig.subplots_adjust(left=0.25, right=0.985, bottom=BOT, top=TOP, wspace=0.08)
rng = np.random.default_rng(0)
# box order within a row: 100 baseline, 100 it5n, 500 baseline, 500 it5n
off = {(100, "baseline"): -0.33, (100, "it5n"): -0.11, (500, "baseline"): 0.11, (500, "it5n"): 0.33}
HATCH = {100: "////", 500: None}


def box_style(c, qc, s):
    filled = s == "it5n"
    face = (c if qc == 500 else fs.mpl.colors.to_rgba(c, 0.35)) if filled else "white"
    return dict(facecolor=face, edgecolor=c, lw=1, hatch=HATCH[qc])


for ax, m in zip(axes, METHODS):
    c = fs.METHOD_COLORS[m]
    for i, (st, t) in enumerate(rows):
        for qc in QSIZES:
            for s in SCHEMES:
                v = smp[(smp.query_cells == qc) & (smp.method == m) & (smp.study == st) & (smp.cell_type == t)
                        & (smp.scheme == s)].f1.dropna()
                if v.empty:
                    continue
                y = i + off[(qc, s)]
                ax.boxplot(v, positions=[y], vert=False, widths=0.19, showfliers=False, patch_artist=True,
                           boxprops=box_style(c, qc, s),
                           medianprops=dict(color="black" if s == "it5n" else c, lw=1.4),
                           whiskerprops=dict(color=c, lw=1), capprops=dict(color=c, lw=1))
                ax.scatter(v, y + rng.uniform(-0.05, 0.05, len(v)), s=5, color="#404040", lw=0, zorder=3,
                           alpha=0.8)
            if star[(qc, m, st, t)]:
                ax.text(1.04, i + (-0.22 if qc == 100 else 0.22), star[(qc, m, st, t)], ha="left", va="center",
                        fontsize=fs.TXT, fontweight="bold")
    for i in range(1, len(rows)):
        ax.axhline(i - 0.5, color="#D9D9D9", lw=0.5, zorder=0)
    ax.axhline(sum(st == "GSE124952" for st, _ in rows) - 0.5, color="black", lw=0.8)
    ax.set_title(fs.METHOD_NAMES[m], color=c, fontweight="bold", fontsize=fs.AX)
    ax.set_xlim(-0.03, 1.2)
    ax.set_xticks([0, 0.5, 1])
    ax.set_xticklabels(["0", "0.5", "1"])
    ax.grid(axis="x", color="#E6E6E6", lw=0.6)
    ax.set_axisbelow(True)
    ax.tick_params(axis="y", length=0)
axes[1].set_xlabel(f"Per-sample F1 (N = {N} reference cells)")
axes[0].set_yticks(range(len(rows)))
axes[0].set_yticklabels([f"{SHORT.get(t, t)}\n({cells[100][(st, t)]:.0f} / {cells[500][(st, t)]:.0f})"
                         for st, t in rows])
axes[0].set_ylim(len(rows) - 0.5, -0.5)
nb = sum(st == "GSE124952" for st, _ in rows)
for k, st in enumerate(STUDIES):
    y0, y1 = (0, nb) if k == 0 else (nb, len(rows))
    yc = TOP - (TOP - BOT) * ((y0 + y1) / 2 / len(rows))
    fig.text(0.008, yc, f"{st} {STUDIES[st]}\n{nsamp[500][st]} samples", rotation=90, ha="left", va="center",
             fontsize=fs.TXT)
g_ = "#606060"
fig.legend(handles=[Patch(facecolor="white", edgecolor=g_, hatch="////", label="baseline, 100 query cells"),
                    Patch(facecolor=fs.mpl.colors.to_rgba(g_, 0.35), edgecolor=g_, hatch="////",
                          label="it5n, 100 query cells"),
                    Patch(facecolor="white", edgecolor=g_, label="baseline, 500 query cells"),
                    Patch(facecolor=g_, edgecolor=g_, label="it5n, 500 query cells")],
           loc="upper center", bbox_to_anchor=(0.6, 1.0), ncol=2, columnspacing=1.2, handleheight=1.2,
           title="it5n = L2/3-6 IT at 5N", title_fontsize=fs.TXT)
qa = fs.save(fig, PNG, qa_json=QA, title_axes=list(axes))

ups = {str(u): json.loads(u.read_text()) for u in UPSTREAMS}
man = {"generated": datetime.now(timezone.utc).isoformat(),
       "script": {str(Path(__file__).resolve()): sha(__file__), str(HERE.parent.parent.parent / "figstyle.py"):
                  sha(HERE.parent.parent.parent / "figstyle.py")},
       "data_version": {f"query_cells_{qc}": ups[str(SRC[qc]["upstream"])]["data_version"] for qc in QSIZES},
       "ingest_timestamps": {str(p): datetime.fromtimestamp(p.stat().st_mtime, timezone.utc).isoformat()
                             for p in INPUTS + UPSTREAMS},
       "inputs_sha256": {str(p): sha(p) for p in INPUTS},
       "upstream_manifests_sha256": {str(u): sha(u) for u in UPSTREAMS},
       "params": {"N": N, "query_cells": QSIZES, "key": "subclass",
                  "reference_averaging": "mean over 3 references within sample",
                  "n_samples": {k: int(v) for k, v in nsamp[500].items()},
                  "max_dev_vs_metrics_table": {str(k): v for k, v in max_dev.items()},
                  "row_label_counts": "mean cells per sample at 100 / 500 query cells (baseline support)",
                  "test": "scipy.stats.wilcoxon paired by sample, two-sided, default zero_method; "
                          "BH within each query size"},
       "outputs": {str(PNG): sha(PNG), str(QA): sha(QA), str(TESTS): sha(TESTS)},
       "layout_qa": qa}
MANIFEST.write_text(json.dumps(man, indent=1))
print(json.dumps(qa), max_dev)
print(tests[tests.stars != ""].to_string())
