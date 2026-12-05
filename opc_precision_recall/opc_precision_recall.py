#!/usr/bin/env python
"""Mouse OPC precision, recall and confusion (subclass, threshold 0).

Run: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python opc_precision_recall.py
Metrics come from the label_results.tsv.gz that Figure 3 uses (subclass key, author OPC support > 0, threshold 0).
Only the motor cortex atlas and the aggregated reference contain OPCs. The averaging matches the recall in the
Results text (kNN 0.745, RF 0.42, Seurat 0.46): a plain mean over every sample x reference x reference-size row,
with the SD across the same rows. Study-weighted means (samples -> studies -> mean) are given for comparison.
Precision is undefined when a sample has no OPC predictions; precision_skip drops those rows, precision_zero
counts them as 0. Settings: each classifier, all classifiers pooled, and deployed (scvi_rf, aggregated, 500).
Per-cell predictions give where author OPCs went (destinations) and what predicted OPCs were (purity).
metrics.tsv also gives author OPCs per sample and the share of rows with recall 0 or 1; recall_by_study.tsv
recall_by_reference.tsv and recall_by_size.tsv split recall by study, reference and reference size. Writes those, destinations.tsv, purity.tsv
and manifest.json.
"""
import sys as _sys, pathlib as _pl; _sys.path.insert(0, str(_pl.Path(__file__).resolve().parents[1] / "lib"))
from bph_paths import NF_RESULTS, WORKSPACE  # noqa: E402  (config/paths.env)
import hashlib, json
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
LR = Path(f"{WORKSPACE}/evaluation_summary.nf/2024-07-01/mus_musculus_split_taxonomy/100/"
          "dataset_id/SCT/gap_false/aggregated_results/files/label_results.tsv.gz")
PRED = Path(f"{NF_RESULTS}/annotation-benchmark-mm-probs-2026-10-28/score_split_allcutoffs")
REFS = {"whole_cortex": "Aggregated",
        "An_integrated_transcriptomic_and_epigenomic_atlas_of_mouse_primary_motor_cortex_cell_types": "Motor Cortex Atlas"}
DATA_VERSION = ("census 2024-07-01; subclass, cutoff 0; mus_musculus_split_taxonomy label_results; predictions "
                "annotation-benchmark-mm-probs-2026-10-28/score_split_allcutoffs")
M = ["precision_skip", "precision_zero", "recall", "f1_score"]


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def settings(x):
    yield from ((m, g) for m, g in x.groupby("method"))
    yield "all_classifiers", x
    yield "deployed_scvi_rf_aggregated_500", x[(x.method == "scvi_rf") & (x.reference_dir == "whole_cortex")
                                               & (x.subsample_ref == 500)]


def read_pred(path):
    p = path.parts
    x = pd.read_csv(path, sep="\t", usecols=["subclass", "predicted_subclass"])
    x = x[(x.subclass == "OPC") | (x.predicted_subclass == "OPC")]
    return x.assign(subsample_ref=int(p[-8].split("_")[1]), method=p[-6], study=p[-5], reference_dir=p[-4], query=p[-3])


def main():
    t = pd.read_csv(LR, sep="\t", usecols=["query", "study", "reference", "label", "f1_score", "precision", "recall",
                                           "support", "key", "cutoff", "method", "subsample_ref"])
    t = t[(t.key == "subclass") & (t.support > 0) & (t.cutoff == 0) & (t.label == "OPC")].dropna(subset=["f1_score"])
    t["reference_dir"] = t.reference.str.replace(" ", "_")
    assert set(t.reference_dir) == set(REFS), set(t.reference_dir)
    t["precision_skip"], t["precision_zero"] = t.precision, t.precision.fillna(0)
    rows, by_study, by_ref, by_size = [], [], [], []
    for name, x in settings(t):
        r = {"setting": name, "n_rows": len(x), "n_samples": x["query"].nunique(), "n_studies": x.study.nunique()}
        for m in M:
            st = x.groupby(["study", "query"])[m].mean().groupby("study").mean()
            r |= {f"{m}_mean": x[m].mean(), f"{m}_sd": x[m].std(), f"{m}_study_weighted": st.mean(),
                  f"{m}_sd_across_studies": st.std()}
        r["n_rows_no_opc_predictions"] = int(x.precision.isna().sum())
        sup = x.groupby("query").support.first()  # author OPCs per sample (same in every row of a sample)
        r |= {"opc_per_sample_min": sup.min(), "opc_per_sample_median": sup.median(), "opc_per_sample_max": sup.max(),
              "share_rows_recall_0": (x.recall == 0).mean(), "share_rows_recall_1": (x.recall == 1).mean()}
        st = x.groupby("study").recall.mean()  # plain mean over each study's rows
        r |= {"recall_study_rowmean_mean": st.mean(), "recall_study_rowmean_sd": st.std()}
        rows.append(r)
        by_study.append(x.groupby("study").agg(recall_mean=("recall", "mean"), recall_sd=("recall", "std"),
                                               n_rows=("recall", "size"), n_samples=("query", "nunique"),
                                               opc_per_sample_median=("support", "median"))
                        .reset_index().assign(setting=name))
        by_ref.append(x.groupby("reference_dir").agg(recall_mean=("recall", "mean"), recall_sd=("recall", "std"),
                                                     precision_skip_mean=("precision_skip", "mean"),
                                                     n_rows=("recall", "size"))
                      .reset_index().assign(setting=name, reference=lambda d: d.reference_dir.map(REFS))
                      .drop(columns="reference_dir"))
        by_size.append(x.groupby("subsample_ref").agg(recall_mean=("recall", "mean"), recall_sd=("recall", "std"),
                                                      share_rows_recall_0=("recall", lambda v: (v == 0).mean()),
                                                      n_rows=("recall", "size")).reset_index().assign(setting=name))
    pd.DataFrame(rows).round(4).to_csv(HERE / "metrics.tsv", sep="\t", index=False)
    pd.concat(by_size).round(4).to_csv(HERE / "recall_by_size.tsv", sep="\t", index=False)
    pd.concat(by_study).round(4).to_csv(HERE / "recall_by_study.tsv", sep="\t", index=False)
    pd.concat(by_ref).round(4).to_csv(HERE / "recall_by_reference.tsv", sep="\t", index=False)

    files = sorted(PRED.glob("ref_*/cutoff_0/*/*/*/*/predicted_meta/*.predictions.0.0.tsv.gz"))
    files = [f for f in files if f.parts[-4] in REFS]
    with ThreadPoolExecutor(8) as ex:
        c = pd.concat(ex.map(read_pred, files), ignore_index=True)
    # check: author OPC counts per row match label_results support
    n = c[c.subclass == "OPC"].groupby(["method", "reference_dir", "subsample_ref", "query"]).size()
    s = t.assign(query=t["query"].str.replace(" ", "_")).set_index(
        ["method", "reference_dir", "subsample_ref", "query"]).support
    assert (n.reindex(s.index).fillna(0).astype(int) == s.astype(int)).all(), "OPC counts do not match support"
    dest, pur = [], []
    for name, x in settings(c):
        a = x[x.subclass == "OPC"].predicted_subclass.value_counts()
        dest.append(pd.DataFrame({"setting": name, "predicted_label": a.index, "n_cells": a.values,
                                  "pct": 100 * a.values / a.sum()}))
        b = x[x.predicted_subclass == "OPC"].subclass.value_counts()
        pur.append(pd.DataFrame({"setting": name, "author_label": b.index, "n_cells": b.values,
                                 "pct": 100 * b.values / b.sum()}))
    pd.concat(dest).round(2).to_csv(HERE / "destinations.tsv", sep="\t", index=False)
    pd.concat(pur).round(2).to_csv(HERE / "purity.tsv", sep="\t", index=False)

    h = hashlib.sha256()
    for f in files:
        h.update(sha256(f).encode())
    me = Path(__file__).resolve()
    outs = [HERE / f for f in ("metrics.tsv", "recall_by_study.tsv", "recall_by_reference.tsv", "recall_by_size.tsv",
                              "destinations.tsv",
                              "purity.tsv")]
    json.dump({"script": str(me), "script_sha256": sha256(me), "data_version": DATA_VERSION,
               "timestamp": datetime.now().astimezone().isoformat(timespec="seconds"),
               "inputs_sha256": {str(LR): sha256(LR),
                                 f"{PRED} ({len(files)} predictions.0.0.tsv.gz files for {sorted(REFS.values())}; "
                                 "sha256 of their sha256s)": h.hexdigest()},
               "outputs_sha256": {str(o): sha256(o) for o in outs}}, open(HERE / "manifest.json", "w"), indent=1)


if __name__ == "__main__":
    main()
