#!/usr/bin/env python3
"""Figure: non-hippocampal mouse query cells predicted as hippocampal subclasses (cutoff 0, ref_100).

Panel A, hemoglobin fraction of leaked vs. other cells; B, QC flags; C, author label -> predicted
label for leaked cells, by study. QC metrics come from the scVI prediction files (Seurat files lack them).

Usage: leakage_qc_figure.py [--plot_only] [results_dir] [out_dir]
"""
import sys as _sys, pathlib as _pl; _sys.path.insert(0, str(_pl.Path(__file__).resolve().parents[2] / "lib"))
from bph_paths import NF_RESULTS  # noqa: E402  (config/paths.env)
import glob
import hashlib
import json
import os
import sys
from datetime import datetime, timezone

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import figstyle as fs  # noqa: E402  (sc-manuscript Figure 4 style: 183 mm, >= 10 pt, layout QA)

PLOT_ONLY = "--plot_only" in sys.argv  # redraw from leakage_cell_qc.tsv and leakage_transitions.tsv
sys.argv = [a for a in sys.argv if a != "--plot_only"]
LEAK, OTHER = "#E69F00", "#8C8C8C"
STUDY_COLS = ["#0072B2", "#56B4E9", "#009E73", "#CC79A7", "#000000", "#D55E00"]

RES = sys.argv[1] if len(sys.argv) > 1 else (
    f"{NF_RESULTS}/census-map-fixes/2024-07-01/mus_musculus/"
    "100/dataset_id/SCT/gap_false/ref_100/cutoff_0")
OUT = sys.argv[2] if len(sys.argv) > 2 else os.path.dirname(os.path.abspath(__file__))

HIPPO_SUB = {"CA1-ProS", "CA2-IG-FC", "CA3", "DG", "SUB-ProS"}
HIPPO_STUDIES = {"GSE185454", "GSE247339.1"}  # hippocampal tissue, excluded
COLS = ["cell_id", "subclass", "predicted_subclass", "predicted_class", "pct_counts_hb", "hb_outlier",
        "non_outlier", "predicted_doublet"]

if PLOT_ONLY:
    cell = pd.read_csv(os.path.join(OUT, "leakage_cell_qc.tsv"), sep="\t")
    trans = pd.read_csv(os.path.join(OUT, "leakage_transitions.tsv"), sep="\t", index_col=0)
else:
    files = [f for f in glob.glob(os.path.join(RES, "*", "*", "*", "*", "predicted_meta", "*.tsv.gz"))
             if "atlas_of_mouse" not in f]  # the motor cortex reference has no hippocampal types
    rows = []
    for f in files:
        parts = os.path.relpath(f, RES).split(os.sep)
        method, study = parts[0], parts[1]
        if study in HIPPO_STUDIES:
            continue
        d = pd.read_csv(f, sep="\t", usecols=lambda c: c in COLS)
        d["method"], d["study"] = method, study
        rows.append(d)
    D = pd.concat(rows)
    D["leak"] = D.predicted_subclass.isin(HIPPO_SUB) | (D.predicted_class == "Hippocampal neuron")

    # one row per cell: leaked if any method/reference called it hippocampal; QC from scVI files
    qc = D[D.method.str.startswith("scvi")].drop_duplicates(["study", "cell_id"]).set_index(["study", "cell_id"])
    cell = D.groupby(["study", "cell_id"]).leak.max().to_frame().join(
        qc[["subclass", "pct_counts_hb", "hb_outlier", "non_outlier", "predicted_doublet"]])
    cell = cell.dropna(subset=["pct_counts_hb"])
    cell.reset_index().to_csv(os.path.join(OUT, "leakage_cell_qc.tsv"), sep="\t", index=False)

    trans = (D[D.leak].drop_duplicates(["study", "cell_id", "predicted_subclass"])
             .assign(pair=lambda x: x.subclass + " → " + x.predicted_subclass.where(
                 x.predicted_subclass.isin(HIPPO_SUB), x.predicted_class))
             .groupby(["pair", "study"]).size().unstack(fill_value=0))
    trans = trans.loc[trans.sum(axis=1).sort_values().index]
    trans.to_csv(os.path.join(OUT, "leakage_transitions.tsv"), sep="\t")

W, H = fs.FULL_W, 128 * fs.MM
fig = plt.figure(figsize=(W, H))
axA = fig.add_axes([0.75 / W, 2.95 / H, 2.1 / W, 1.85 / H])
axB = fig.add_axes([3.95 / W, 2.95 / H, 2.95 / W, 1.85 / H])
axC = fig.add_axes([2.7 / W, 0.5 / H, 2.9 / W, 1.75 / H])

ax = axA
groups = [cell[~cell.leak].pct_counts_hb, cell[cell.leak].pct_counts_hb]
labels = [f"Other\n(n = {len(groups[0]):,})", f"Hippocampal\n(n = {len(groups[1])})"]
ax.boxplot([np.log10(g + 0.01) for g in groups], showfliers=False, widths=0.5,
           medianprops=dict(color="black", lw=1.2), boxprops=dict(lw=0.8), whiskerprops=dict(lw=0.8),
           capprops=dict(lw=0.8))
rng = np.random.default_rng(0)
for i, g in enumerate(groups):
    y = np.log10(g + 0.01)
    ax.scatter(np.full(len(y), i + 1) + rng.uniform(-0.18, 0.18, len(y)), y, s=2 if i == 0 else 9,
               alpha=0.25 if i == 0 else 0.9, color=OTHER if i == 0 else LEAK, linewidths=0, zorder=3)
ax.set_xticks([1, 2], labels)
ax.set_yticks([-2, -1, 0, 1, 2], ["0.01", "0.1", "1", "10", "100"])
ax.set_ylabel("Hemoglobin reads (%)")

ax = axB
flags = {"Hemoglobin outlier": "hb_outlier", "Predicted doublet": "predicted_doublet", "Passed all QC": "non_outlier"}
x = np.arange(len(flags))
for j, (lab, col) in enumerate([("Other cells", False), ("Hippocampal call", True)]):
    vals = [cell[cell.leak == col][c].astype(float).mean() * 100 for c in flags.values()]
    ax.bar(x + (j - 0.5) * 0.38, vals, 0.38, label=lab, color=LEAK if col else OTHER)
ax.set_xticks(x, ["Hemoglobin\noutlier", "Predicted\ndoublet", "Passed\nall QC"])
ax.set_ylabel("Cells (%)")
ax.set_ylim(0, 100)
ax.legend(loc="upper left", bbox_to_anchor=(0.0, 1.12), ncol=2, borderaxespad=0, handlelength=1.0, columnspacing=1.0)

ax = axC
left = np.zeros(len(trans))
for k, s_ in enumerate(trans.columns):
    ax.barh(trans.index, trans[s_], left=left, label=s_, color=STUDY_COLS[k % len(STUDY_COLS)], height=0.7)
    left += trans[s_].values
ax.set_xlabel("Cells called hippocampal")
ax.set_ylabel("Author label → predicted label")
ax.yaxis.label.set_visible(False)
ax.legend(title="Study", loc="center left", bbox_to_anchor=(1.03, 0.5), borderaxespad=0, handlelength=1.0)
fs.letter(fig, 0.02, H - 0.05, "A"); fs.letter(fig, 3.25, H - 0.05, "B"); fs.letter(fig, 0.02, 2.55, "C")

png = os.path.join(OUT, "leakage_qc.png")
fs.save(fig, png, qa_json=os.path.join(OUT, "leakage_qc_layout_qa.json"), title_axes=[axA, axB, axC])
if PLOT_ONLY:
    print(png)
    sys.exit(0)

json.dump({"inputs_dir": RES, "n_files": len(files),
           "inputs_sha256": {f: hashlib.sha256(open(f, "rb").read()).hexdigest() for f in files},
           "data_version": "census-map-fixes / census 2024-07-01 / mus_musculus / ref_100 / cutoff 0",
           "run_at": datetime.now(timezone.utc).isoformat()},
          open(os.path.join(OUT, "manifest_leakage_qc.json"), "w"), indent=1)
print(cell.groupby("leak").agg(n=("subclass", "size"), hb=("pct_counts_hb", "median"),
                               hb_out=("hb_outlier", "mean"), ok=("non_outlier", "mean")).round(3))
print(trans.to_string())
print(png)
