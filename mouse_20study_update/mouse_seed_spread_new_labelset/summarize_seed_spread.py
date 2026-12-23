#!/usr/bin/env python3
"""Seed spread of the deployed subclass macro F1 (whole cortex, ref 500, cutoff 0) over the 7 old mouse studies.
Glue only: reads the pipeline's label_transfer_metrics/*summary.scores.tsv.gz (score/main.nf output) for the stored old
run, the L4 RSP-ACA rerun and the five NEW-label-set (L4 RSP-ACA) seed runs. F1 is taken per sample (one query = one sample),
averaged per study, then over studies; cells are never pooled. Per-label F1 (OPC, Pericyte) uses samples where the
label has author support. Also checks reference draws (whole_cortex.obs.tsv) and query cell identity.
Usage: summarize_seed_spread.py OUT_DIR"""
import glob, os, sys
import pandas as pd

out = sys.argv[1]
RES = "/cosmos/data/nextflow-eval-pipeline/results"
CACHE = f"{RES}/cache/refs"
SUF = "mus_musculus/2024-07-01/brain/dataset_id/sub_500/refs"
SEEDS = [1, 2, 3, 4, 5]
RUNS = {"old_stored": f"{RES}/annotation-benchmark-mm-probs-2026-10-28/score_split_allcutoffs/ref_500/cutoff_0",
        "new_l4rspaca": f"{RES}/mus_musculus_l4rspaca_refs_20studies_cap100_2026-12-17/score_split_allcutoffs/ref_500/cutoff_0"}
REFS = {"old_stored": f"{CACHE}/census-map-fixes/{SUF}", "new_l4rspaca": f"{CACHE}/mouse_refs_l4rspaca_2026-12-17/{SUF}"}
PRED = {"old_stored": f"{RES}/annotation-benchmark-mm-probs-2026-10-28/predict_split/ref_500"}
for k in SEEDS:
    RUNS[f"seed{k}"] = f"{RES}/mus_musculus_new_labelset_seed{k}_ref500_2026-12-19/score/ref_500/cutoff_0"
    REFS[f"seed{k}"] = f"{CACHE}/mouse_refs_new_labelset_seed{k}_2026-12-19/{SUF}"
    PRED[f"seed{k}"] = f"{RES}/mus_musculus_new_labelset_seed{k}_ref500_2026-12-19/predict/ref_500"
OLD7 = ["GSE124952", "GSE181021.2", "GSE185454", "GSE199460.2", "GSE214244.1", "GSE247339.1", "GSE247339.2"]
METHODS = ["scvi_rf", "scvi_knn", "seurat"]
LABELS = ["OPC", "Pericyte"]
SEEDCOLS = [f"seed{k}" for k in SEEDS]

rows = []
for run, d in RUNS.items():
    for m in METHODS:
        for s in OLD7:
            for f in glob.glob(f"{d}/{m}/{s}/whole_cortex/*/label_transfer_metrics/*summary.scores.tsv.gz"):
                t = pd.read_csv(f, sep="\t", usecols=["query", "key", "label", "f1_score", "support", "macro_f1"])
                t = t[t.key == "subclass"]
                t["run"], t["method"], t["study"] = run, m, s
                rows.append(t)
lab = pd.concat(rows, ignore_index=True)

def spread(w):
    w["seed_min"], w["seed_max"], w["seed_mean"] = w[SEEDCOLS].min(axis=1), w[SEEDCOLS].max(axis=1), w[SEEDCOLS].mean(axis=1)
    w["seed_range"] = w.seed_max - w.seed_min
    w["old_minus_new"] = w.old_stored - w.new_l4rspaca
    w["old_in_seed_range"] = (w.old_stored >= w.seed_min) & (w.old_stored <= w.seed_max)
    w["new_in_seed_range"] = (w.new_l4rspaca >= w.seed_min) & (w.new_l4rspaca <= w.seed_max)
    w["drop_within_seed_range"] = w.old_minus_new.abs() <= w.seed_range
    return w[idx + ["old_stored", "new_l4rspaca"] + SEEDCOLS + ["seed_min", "seed_max", "seed_mean", "seed_range",
                                                                "old_minus_new", "old_in_seed_range", "new_in_seed_range", "drop_within_seed_range"]]

# macro F1: sample -> study -> 7 studies
samp = lab.drop_duplicates(["run", "method", "study", "query"])[["run", "method", "study", "query", "macro_f1"]]
samp.to_csv(f"{out}/per_sample_macro_f1.tsv", sep="\t", index=False)
study = samp.groupby(["run", "method", "study"]).macro_f1.agg(["mean", "size"]).reset_index().rename(columns={"mean": "macro_f1", "size": "n_samples"})
study.to_csv(f"{out}/per_study_macro_f1.tsv", sep="\t", index=False)
n = study.groupby(["run", "method"]).agg(n_studies=("study", "nunique"), n_samples=("n_samples", "sum")).reset_index()
n.to_csv(f"{out}/run_counts.tsv", sep="\t", index=False)
assert (n.n_studies == 7).all() and n.n_samples.nunique() == 1, n
idx = ["method"]
macro = spread(study.groupby(["run", "method"]).macro_f1.mean().unstack("run").reset_index())
macro.to_csv(f"{out}/old7_macro_f1_seed_spread.tsv", sep="\t", index=False)
idx = ["method", "study"]
spread(study.pivot_table(index=idx, columns="run", values="macro_f1").reset_index()).to_csv(f"{out}/per_study_macro_f1_seed_spread.tsv", sep="\t", index=False)

# per-label F1 (samples with author support), sample -> study -> studies with the label
l = lab[lab.label.isin(LABELS) & (lab.support > 0)]
ls = l.groupby(["run", "method", "label", "study"]).f1_score.agg(["mean", "size"]).reset_index().rename(columns={"mean": "f1", "size": "n_samples"})
ls.to_csv(f"{out}/per_study_label_f1.tsv", sep="\t", index=False)
idx = ["label", "method"]
label = spread(ls.groupby(["run", "label", "method"]).f1.mean().unstack("run").reset_index())
label.insert(2, "n_studies", ls[ls.run == "old_stored"].groupby(["label", "method"]).study.nunique().reindex(pd.MultiIndex.from_frame(label[idx])).values)
label.to_csv(f"{out}/old7_label_f1_seed_spread.tsv", sep="\t", index=False)

# checks: reference draws and label set; query cells identical to the stored old run
ref = {r: pd.read_csv(f"{p}/whole_cortex.obs.tsv", sep="\t", usecols=["soma_joinid", "subclass", "author_cell_type"], low_memory=False).set_index("soma_joinid") for r, p in REFS.items()}
chk = []
for r, o in ref.items():
    for sc_, g in o.groupby("subclass"):
        row = dict(run=r, subclass=sc_, n_ref=len(g), n_missing_author_label=int(g.author_cell_type.isna().sum()))
        for r2 in ("old_stored", "seed1"):
            row[f"shared_with_{r2}"] = len(g.index.intersection(ref[r2].index))
        chk.append(row)
chk = pd.DataFrame(chk)
chk.to_csv(f"{out}/ref_draw_check.tsv", sep="\t", index=False)
qrows = []
for r, p in PRED.items():
    for f in glob.glob(f"{p}/predictions/scvi_rf/*/whole_cortex/*/*.obs.relabel.tsv"):
        o = pd.read_csv(f, sep="\t", index_col=0)
        qrows.append(dict(run=r, query=os.path.basename(os.path.dirname(f)), n_cells=len(o), cells=frozenset(o.index),
                          truth=tuple(sorted(zip(o.index, o.subclass.astype(str))))))
q = pd.DataFrame(qrows).set_index(["query", "run"])
qc = q.n_cells.unstack("run")
for k in SEEDCOLS:
    qc[f"{k}_same_cells"] = [q.cells.get((x, k)) == q.cells.get((x, "old_stored")) for x in qc.index]
    qc[f"{k}_same_truth"] = [q.truth.get((x, k)) == q.truth.get((x, "old_stored")) for x in qc.index]
qc.reset_index().to_csv(f"{out}/query_identity_check.tsv", sep="\t", index=False)

pd.set_option("display.width", 250); pd.set_option("display.float_format", "{:.3f}".format)
print(macro.to_string(index=False)); print(label.to_string(index=False))
print("L4 RSP-ACA ref cells:", chk[chk.subclass == "L4 RSP-ACA"].groupby("run").n_ref.sum().to_dict())
print(chk[chk.subclass.isin(LABELS)].to_string(index=False))
tot = chk.groupby("run")[["n_ref", "n_missing_author_label", "shared_with_old_stored", "shared_with_seed1"]].sum()
tot["n_subclasses"] = chk.groupby("run").subclass.nunique()
tot.reset_index().to_csv(f"{out}/ref_draw_totals.tsv", sep="\t", index=False); print(tot)
same = [c for c in qc if c.endswith("_same_cells") or c.endswith("_same_truth")]
print("queries:", len(qc), "identical cells/truth per seed:", qc[same].sum().to_dict())
