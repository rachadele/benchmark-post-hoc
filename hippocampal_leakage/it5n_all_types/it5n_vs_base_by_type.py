#!/usr/bin/env python3
"""Figure: per-sample subclass F1, baseline vs it5n reference balancing, per author cell type, mouse (cutoff 0).

Reads per_sample_metrics.tsv.gz (written by it5n_all_types.py; no metrics recomputed). Per-sample F1 is averaged
over the three references within each sample, the same reference averaging as metrics_base_vs_it5n.tsv
(mean_of_refs); the script checks that the sample means reproduce that table. N = 500 only, the
sc-annotation-pipeline subsample_ref default. Paired Wilcoxon signed-rank per row (BH q) in it5n_vs_base_by_type_wilcoxon.tsv. One facet per classifier; rows are author cell types by query.

Run: PYTHONNOUSERSITE=1 /home/rschwartz/anaconda3/envs/scanpyenv/bin/python it5n_vs_base_by_type.py
500-query-cells rerun: add --per_sample per_sample_metrics_querycells.tsv.gz --metrics metrics_base_vs_it5n_querycells.tsv
  --upstream_manifest manifest_querycells.json --suffix _querycells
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
sys.path.insert(0, str(HERE.parent.parent))
import figstyle as fs  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("--per_sample", default=str(HERE / "per_sample_metrics.tsv.gz"))
ap.add_argument("--metrics", default=str(HERE / "metrics_base_vs_it5n.tsv"))
ap.add_argument("--upstream_manifest", default=str(HERE / "manifest.json"))
ap.add_argument("--suffix", default="", help="appended to every output file name")
ap.add_argument("--N", type=int, default=500)  # sc-annotation-pipeline-rachel-dev/nextflow.config subsample_ref
args = ap.parse_args()
N = args.N
METHODS = ["scvi_knn", "scvi_rf", "seurat"]
STUDIES = {"GSE124952": "PFC", "GSE185454": "Hippocampus"}
SCHEMES = ["baseline", "it5n"]
SHORT = {"Cortical glutamatergic": "Cortical glut.", "Oligodendrocyte": "Oligodendro."}
INPUTS = [Path(args.per_sample), Path(args.metrics), HERE.parent.parent / "manuscript_palette.tsv"]
UPSTREAM = Path(args.upstream_manifest)
PNG = HERE / f"it5n_vs_base_by_type{args.suffix}.png"
QA = HERE / f"it5n_vs_base_by_type{args.suffix}_layout_qa.json"
TESTS = HERE / f"it5n_vs_base_by_type{args.suffix}_wilcoxon.tsv"
MANIFEST = HERE / f"manifest_it5n_vs_base_by_type{args.suffix}.json"


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


ps = pd.read_csv(INPUTS[0], sep="\t")
ps = ps[(ps.key == "subclass") & (ps.N == N)]
g = ["scheme", "method", "study", "query", "cell_type"]
smp = ps.groupby(g).f1.mean().reset_index()  # mean over references within sample
# types scored under both schemes (drops Hippocampal glutamatergic, which has no it5n score)
both = smp.dropna(subset=["f1"]).groupby(["study", "cell_type"]).scheme.nunique()
smp = smp.set_index(["study", "cell_type"]).loc[both[both == 2].index].reset_index()

# check: mean over samples reproduces metrics_base_vs_it5n.tsv (mean_of_refs)
met = pd.read_csv(INPUTS[1], sep="\t")
met = met[(met.reference == "mean_of_refs") & (met.key == "subclass") & (met.N == N)]
chk = smp.groupby(["scheme", "method", "study", "cell_type"]).f1.mean().unstack("scheme")
ref = met.set_index(["method", "study", "cell_type"])[["f1_baseline", "f1_it5n"]]
j = chk.join(ref, how="inner")
max_dev = float(np.nanmax(np.abs(j[["baseline", "it5n"]].values - j[["f1_baseline", "f1_it5n"]].values)))
assert max_dev < 1e-3, max_dev

cells = (ps[ps.scheme == "baseline"].drop_duplicates(["study", "query", "cell_type"])
         .groupby(["study", "cell_type"]).support.mean())
nsamp = ps.groupby("study")["query"].nunique()
rows = []
for st in STUDIES:
    types = sorted(smp[smp.study == st].cell_type.unique(), key=lambda t: -cells[(st, t)])
    rows += [(st, t) for t in types]

# paired Wilcoxon signed-rank per cell type x classifier (pairs = samples), BH across all tests in the figure
tests = []
for m in METHODS:
    for st, t in rows:
        w = (smp[(smp.method == m) & (smp.study == st) & (smp.cell_type == t)]
             .pivot(index="query", columns="scheme", values="f1").dropna())
        d = w.it5n - w.baseline
        p = 1.0 if (d == 0).all() else float(wilcoxon(w.it5n, w.baseline).pvalue)
        tests.append(dict(method=m, study=st, cell_type=t, n=len(w), median_baseline=w.baseline.median(),
                          median_it5n=w.it5n.median(), median_diff=d.median(), p=p))
tests = pd.DataFrame(tests)
o = np.argsort(tests.p.values)
q = tests.p.values[o] * len(tests) / np.arange(1, len(tests) + 1)
q = np.minimum.accumulate(q[::-1])[::-1].clip(max=1)
tests.loc[tests.index[o], "q"] = q
tests["stars"] = np.select([tests.q < 0.001, tests.q < 0.01, tests.q < 0.05], ["***", "**", "*"], "")
tests.to_csv(TESTS, sep="\t", index=False, float_format="%.4g")
star = tests.set_index(["method", "study", "cell_type"]).stars

fig, axes = plt.subplots(1, 3, figsize=(fs.FULL_W, 175 * fs.MM), sharey=True)
fig.subplots_adjust(left=0.235, right=0.985, bottom=0.12, top=0.90, wspace=0.08)
rng = np.random.default_rng(0)
off = {"baseline": -0.19, "it5n": 0.19}
for ax, m in zip(axes, METHODS):
    c = fs.METHOD_COLORS[m]
    for i, (st, t) in enumerate(rows):
        for s in SCHEMES:
            v = smp[(smp.method == m) & (smp.study == st) & (smp.cell_type == t) & (smp.scheme == s)].f1.dropna()
            if v.empty:
                continue
            y = i + off[s]
            ax.boxplot(v, positions=[y], vert=False, widths=0.32, showfliers=False, patch_artist=True,
                       boxprops=dict(facecolor=c if s == "it5n" else "white", edgecolor=c, lw=1),
                       medianprops=dict(color="black" if s == "it5n" else c, lw=1.4),
                       whiskerprops=dict(color=c, lw=1), capprops=dict(color=c, lw=1))
            ax.scatter(v, y + rng.uniform(-0.1, 0.1, len(v)), s=6, color="#404040", lw=0, zorder=3, alpha=0.8)
    for i, (st, t) in enumerate(rows):
        if star[(m, st, t)]:
            ax.text(1.06, i, star[(m, st, t)], ha="left", va="center", fontsize=fs.AX, fontweight="bold")
    ax.axhline(sum(st == "GSE124952" for st, _ in rows) - 0.5, color="black", lw=0.8)
    ax.set_title(fs.METHOD_NAMES[m], color=c, fontweight="bold", fontsize=fs.AX)
    ax.set_xlim(-0.03, 1.2)
    ax.set_xticks([0, 0.5, 1])
    ax.set_xticklabels(["0", "0.5", "1"])
    ax.grid(axis="x", color="#E6E6E6", lw=0.6)
    ax.set_axisbelow(True)
    ax.tick_params(axis="y", length=0)
axes[1].set_xlabel(f"Per-sample F1 (N = {N})")
axes[0].set_yticks(range(len(rows)))
axes[0].set_yticklabels([f"{SHORT.get(t, t)} ({cells[(st, t)]:.0f})" for st, t in rows])
axes[0].set_ylim(len(rows) - 0.5, -0.5)
nb = sum(st == "GSE124952" for st, _ in rows)
for k, st in enumerate(STUDIES):
    y0, y1 = (0, nb) if k == 0 else (nb, len(rows))
    yc = 0.90 - (0.90 - 0.12) * ((y0 + y1) / 2 / len(rows))
    fig.text(0.008, yc, f"{st} {STUDIES[st]}\n{nsamp[st]} samples", rotation=90, ha="left", va="center",
             fontsize=fs.TXT)
fig.legend(handles=[Patch(facecolor="white", edgecolor="#404040", label="baseline"),
                    Patch(facecolor="#808080", edgecolor="#404040", label="it5n (L2/3-6 IT at 5N)")],
           loc="upper center", bbox_to_anchor=(0.6, 1.0), ncol=2, columnspacing=1.2)
qa = fs.save(fig, PNG, qa_json=QA, title_axes=list(axes))

up = json.loads(UPSTREAM.read_text())
man = {"generated": datetime.now(timezone.utc).isoformat(),
       "script": {str(Path(__file__).resolve()): sha(__file__), str(HERE.parent.parent / "figstyle.py"):
                  sha(HERE.parent.parent / "figstyle.py")},
       "data_version": up["data_version"],
       "ingest_timestamps": {str(p): datetime.fromtimestamp(p.stat().st_mtime, timezone.utc).isoformat()
                             for p in INPUTS},
       "inputs_sha256": {str(p): sha(p) for p in INPUTS},
       "upstream_manifest": str(UPSTREAM), "upstream_manifest_sha256": sha(UPSTREAM),
       "params": {"N": N, "key": "subclass", "reference_averaging": "mean over 3 references within sample",
                  "n_samples": {k: int(v) for k, v in nsamp.items()},
                  "max_dev_vs_metrics_table": max_dev,
                  "test": "scipy.stats.wilcoxon paired by sample, two-sided, default zero_method; BH over all tests"},
       "outputs": {str(PNG): sha(PNG), str(QA): sha(QA), str(TESTS): sha(TESTS)},
       "layout_qa": qa}
MANIFEST.write_text(json.dumps(man, indent=1))
print(json.dumps(qa), max_dev)
print(tests.sort_values("q").to_string())
