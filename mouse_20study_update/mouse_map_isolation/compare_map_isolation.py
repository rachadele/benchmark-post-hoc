#!/usr/bin/env python3
"""Deployed macro F1 (whole cortex, ref 500, cutoff 0, use_gap false) for the 7 old mouse studies, from three score
outputs of the same stage 1 predictions: A (old map 7f62bc6), B (new map e18b729), and the stored run
(score_split_allcutoffs, map at c7422c6). Macro F1 is read per sample (one query = one sample), averaged per study,
then over studies. Cells are never pooled.
Usage: compare_map_isolation.py OUT_DIR"""
import glob, os, sys, json, hashlib, datetime
import pandas as pd

out = sys.argv[1]
RES = "/cosmos/data/nextflow-eval-pipeline/results"
RUNS = {
    "A_old_map_7f62bc6": f"{RES}/map_isolation_old_map_7f62bc6_2026-12-18/score/ref_500/cutoff_0",
    "B_new_map_e18b729": f"{RES}/map_isolation_new_map_e18b729_2026-12-18/score/ref_500/cutoff_0",
    "stored_c7422c6": f"{RES}/annotation-benchmark-mm-probs-2026-10-28/score_split_allcutoffs/ref_500/cutoff_0",
}
OLD7 = ["GSE124952", "GSE181021.2", "GSE185454", "GSE199460.2", "GSE214244.1", "GSE247339.1", "GSE247339.2"]
METHODS = ["scvi_rf", "scvi_knn", "seurat"]
rows = []
for run, d in RUNS.items():
    for m in METHODS:
        for s in OLD7:
            for f in glob.glob(f"{d}/{m}/{s}/whole_cortex/*/label_transfer_metrics/*summary.scores.tsv.gz"):
                t = pd.read_csv(f, sep="\t", usecols=["query", "key", "macro_f1"]).drop_duplicates(["query", "key"])
                t["run"], t["method"], t["study"] = run, m, s
                rows.append(t)
samp = pd.concat(rows, ignore_index=True)
samp.to_csv(f"{out}/per_sample_macro_f1.tsv", sep="\t", index=False)
study = samp.groupby(["run", "key", "method", "study"]).macro_f1.agg(["mean", "size"]).reset_index() \
    .rename(columns={"mean": "macro_f1", "size": "n_samples"})
study.to_csv(f"{out}/per_study_macro_f1.tsv", sep="\t", index=False)
summ = study.groupby(["run", "key", "method"]).agg(macro_f1=("macro_f1", "mean"), n_studies=("study", "nunique"),
                                                   n_samples=("n_samples", "sum")).reset_index()
summ.to_csv(f"{out}/study_mean_macro_f1.tsv", sep="\t", index=False)
wide = summ.pivot_table(index=["key", "method"], columns="run", values="macro_f1").reset_index()
for c in RUNS:
    if c not in wide: wide[c] = float("nan")   # lane not scored (see REPORT.md)
wide["B_minus_A"] = wide["B_new_map_e18b729"] - wide["A_old_map_7f62bc6"]
wide["stored_minus_A"] = wide["stored_c7422c6"] - wide["A_old_map_7f62bc6"]
wide.to_csv(f"{out}/study_mean_macro_f1_wide.tsv", sep="\t", index=False)
ps = study.pivot_table(index=["key", "method", "study"], columns="run", values="macro_f1").reset_index()
for c in RUNS:
    if c not in ps: ps[c] = float("nan")
ps["B_minus_A"] = ps["B_new_map_e18b729"] - ps["A_old_map_7f62bc6"]
ps["stored_minus_A"] = ps["stored_c7422c6"] - ps["A_old_map_7f62bc6"]
ps.to_csv(f"{out}/per_study_macro_f1_wide.tsv", sep="\t", index=False)
print(wide.to_string(index=False))
print(ps[(ps.B_minus_A.abs() > 1e-9) | (ps.stored_minus_A.abs() > 1e-9)].to_string(index=False))
