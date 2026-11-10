#!/usr/bin/env python3
"""Figure: it5n vs baseline reference balancing, per author cell type, mouse (cutoff 0).

Panel A, change in subclass F1 (it5n minus baseline) per author cell type x classifier x N, reference-averaged
per-sample means (metrics_base_vs_it5n.tsv, reference == mean_of_refs). Panel B, share of each type's cells
predicted as L2/3-6 IT at N = 500 (the sc-annotation-pipeline subsample_ref default), baseline vs it5n
(destinations_base_vs_it5n.tsv). Row labels give mean cells per sample (per_sample_metrics.tsv.gz support).
Reads only the tables written by it5n_all_types.py; computes no metrics.

Run: PYTHONNOUSERSITE=1 /home/rschwartz/anaconda3/envs/scanpyenv/bin/python it5n_vs_base_by_type.py
"""
import hashlib
import json
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.colors import TwoSlopeNorm
from matplotlib.lines import Line2D

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent.parent))
import figstyle as fs  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

N_DEPLOYED = 500  # sc-annotation-pipeline-rachel-dev/nextflow.config subsample_ref
NS = [50, 100, 500]
METHODS = ["scvi_knn", "scvi_rf", "seurat"]
STUDIES = {"GSE124952": "GSE124952 PFC", "GSE185454": "GSE185454 hippocampus"}
IT = "L2/3-6 IT"
SHORT = {"Cortical glutamatergic": "Cortical glut.", "Hippocampal glutamatergic": "Hippo. glut.",
         "Oligodendrocyte": "Oligodendro."}
INPUTS = [HERE / "metrics_base_vs_it5n.tsv", HERE / "destinations_base_vs_it5n.tsv",
          HERE / "per_sample_metrics.tsv.gz", HERE.parent.parent / "manuscript_palette.tsv"]
PNG = HERE / "it5n_vs_base_by_type.png"
QA = HERE / "it5n_vs_base_by_type_layout_qa.json"
MANIFEST = HERE / "manifest_it5n_vs_base_by_type.json"


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


met = pd.read_csv(INPUTS[0], sep="\t")
met = met[(met.reference == "mean_of_refs") & (met.key == "subclass")]
dest = pd.read_csv(INPUTS[1], sep="\t")
dest = dest[(dest.reference == "mean_of_refs") & (dest.N == N_DEPLOYED)]
ps = pd.read_csv(INPUTS[2], sep="\t")
ps = ps[(ps.key == "subclass") & (ps.scheme == "baseline")]
# support is the same author count for every method/reference/N; take the mean over samples of one copy
cells = (ps.drop_duplicates(["study", "query", "cell_type"]).groupby(["study", "cell_type"]).support.mean())
nsamp = ps.groupby("study")["query"].nunique()

# rows: study, then cell type ordered by mean cells per sample (largest first)
rows = []
for st in STUDIES:
    types = sorted(met[met.study == st].cell_type.unique(), key=lambda t: -cells.get((st, t), 0))
    rows += [(st, t) for t in types]
cols = [(m, n) for m in METHODS for n in NS]

D = np.full((len(rows), len(cols)), np.nan)
idx = met.set_index(["study", "cell_type", "method", "N"]).d_f1
for i, (st, t) in enumerate(rows):
    for j, (m, n) in enumerate(cols):
        D[i, j] = idx.get((st, t, m, n), np.nan)

sh = dest[dest.raw_label == IT].set_index(["study", "author_subclass", "method"])
SB = np.zeros((len(rows), len(METHODS)))
SI = np.zeros_like(SB)
for i, (st, t) in enumerate(rows):
    for k, m in enumerate(METHODS):
        if (st, t, m) in sh.index:
            SB[i, k], SI[i, k] = sh.loc[(st, t, m), ["share_baseline", "share_it5n"]]

# ---- figure ----
fig = plt.figure(figsize=(fs.FULL_W, 165 * fs.MM))
L, R, B, T = 0.25, 0.985, 0.215, 0.89
wA = 0.47
axA = fig.add_axes([L, B, wA, T - B])
axB = fig.add_axes([L + wA + 0.035, B, R - (L + wA + 0.035), T - B], sharey=axA)

lim = np.nanmax(np.abs(D))
norm = TwoSlopeNorm(vcenter=0, vmin=-lim, vmax=lim)
cmap = plt.get_cmap("RdBu").copy()
cmap.set_bad("#E6E6E6")
im = axA.imshow(np.ma.masked_invalid(D), cmap=cmap, norm=norm, aspect="auto",
                extent=(-0.5, len(cols) - 0.5, len(rows) - 0.5, -0.5))
for i in range(len(rows)):
    for j in range(len(cols)):
        v = D[i, j]
        if np.isnan(v):
            axA.text(j, i, "n/a", ha="center", va="center", fontsize=fs.TXT, color="#737373")
        elif abs(v) >= 0.05:
            axA.text(j, i, f"{v:+.2f}".replace("+0.", "+.").replace("-0.", "-."), ha="center", va="center",
                     fontsize=fs.TXT, color="white" if abs(v) > 0.6 * lim else "black")
for j in (2.5, 5.5):
    axA.axvline(j, color="white", lw=3)
nb = sum(1 for st, _ in rows if st == list(STUDIES)[0])
for ax in (axA, axB):
    ax.axhline(nb - 0.5, color="black", lw=1)
axA.set_xticks(range(len(cols)))
axA.set_xticklabels([str(n) for _, n in cols])
axA.set_xlabel("Reference cells per label (N)")
for k, m in enumerate(METHODS):
    axA.text(3 * k + 1, -0.75, fs.METHOD_NAMES[m], ha="center", va="bottom", fontsize=fs.TXT,
             color=fs.METHOD_COLORS[m], fontweight="bold")
axA.set_yticks(range(len(rows)))
axA.set_yticklabels([f"{SHORT.get(t, fs.display(t))} ({cells[(st, t)]:.0f})" for st, t in rows])
axA.tick_params(axis="y", length=0)
for s in axA.spines.values():
    s.set_visible(False)
for k, st in enumerate(STUDIES):
    y0 = 0 if k == 0 else nb
    y1 = nb if k == 0 else len(rows)
    fig.text(0.01, B + (T - B) * (1 - (y0 + y1) / 2 / len(rows)),
             f"{STUDIES[st]}\n{nsamp[st]} samples", rotation=90, ha="left", va="center", fontsize=fs.TXT)
cax = fig.add_axes([L + 0.06, 0.085, wA - 0.12, 0.018])
cb = fig.colorbar(im, cax=cax, orientation="horizontal")
cb.set_label("ΔF1 (it5n − baseline)", fontsize=fs.TXT)
cb.ax.tick_params(labelsize=fs.TXT)

# panel B: dodged rows, hollow = baseline, filled = it5n
off = {m: d for m, d in zip(METHODS, (-0.25, 0, 0.25))}
for i in range(len(rows)):
    for k, m in enumerate(METHODS):
        y, c = i + off[m], fs.METHOD_COLORS[m]
        axB.plot([SB[i, k], SI[i, k]], [y, y], color=c, lw=1.2, zorder=1)
        axB.scatter(SB[i, k], y, s=22, facecolor="white", edgecolor=c, lw=1.2, zorder=2)
        axB.scatter(SI[i, k], y, s=22, facecolor=c, edgecolor=c, lw=1.2, zorder=3)
axB.set_xlim(-0.03, 1.0)
axB.set_xticks([0, 0.5, 1])
axB.set_xticklabels(["0", "0.5", "1"])
axB.set_xlabel(f"Share called {IT}\n(N = {N_DEPLOYED})")
axB.tick_params(axis="y", left=False, labelleft=False)
axB.spines["left"].set_visible(False)
axB.grid(axis="x", color="#E6E6E6", lw=0.6)
axB.set_axisbelow(True)
axA.set_ylim(len(rows) - 0.5, -0.5)
h = [Line2D([], [], ls="", marker="o", mfc="white", mec="#404040", label="baseline"),
     Line2D([], [], ls="", marker="o", mfc="#404040", mec="#404040", label="it5n")]
axB.legend(handles=h, loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2, handletextpad=0.2,
           columnspacing=0.6, borderaxespad=0.2)

fs.letter(fig, 0.02 / 25.4 * 25.4, fig.get_size_inches()[1] - 0.02, "A")
fs.letter(fig, (L + wA + 0.01) * fs.FULL_W, fig.get_size_inches()[1] - 0.02, "B")
qa = fs.save(fig, PNG, qa_json=QA, title_axes=[axA, axB])

up = json.loads((HERE / "manifest.json").read_text())
man = {"generated": datetime.now(timezone.utc).isoformat(),
       "script": {str(Path(__file__).resolve()): sha(__file__), str(HERE.parent.parent / "figstyle.py"):
                  sha(HERE.parent.parent / "figstyle.py")},
       "data_version": up["data_version"],
       "ingest_timestamps": {str(p): datetime.fromtimestamp(p.stat().st_mtime, timezone.utc).isoformat()
                             for p in INPUTS},
       "inputs_sha256": {str(p): sha(p) for p in INPUTS},
       "upstream_manifest_sha256": sha(HERE / "manifest.json"),
       "params": {"reference": "mean_of_refs", "key": "subclass", "panel_B_N": N_DEPLOYED,
                  "n_samples": {k: int(v) for k, v in nsamp.items()}},
       "outputs": {str(PNG): sha(PNG), str(QA): sha(QA)},
       "layout_qa": qa}
MANIFEST.write_text(json.dumps(man, indent=1))
print(json.dumps(qa), "\n", MANIFEST)
