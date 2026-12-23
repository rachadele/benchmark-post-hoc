#!/usr/bin/env python3
"""Offline control: refit the scVI RF and kNN classifiers on four whole-cortex 500 references to separate
(i) redrawn reference cells from (ii) the added L4 RSP-ACA class.

Arms: old (census-map-fixes cache), new (mouse_refs_l4rspaca_2026-12-17 cache), old_plus_l4 (old cells + the new
cache's L4 RSP-ACA cells; class added, no redraw), new_minus_l4 (new cells without L4 RSP-ACA; redraw, no class).
Classifier settings copy lib/utils.py rfc_pred/knn_pred (RF class_weight balanced, random_state 42; kNN k=15,
distance weights) on the Census scVI embedding. Queries: the MAP_QUERY outputs of the new run (identical query
processing in both runs). Predictions are argmax at cutoff 0, mapped to the query's label level as in
score/bin/utils.py map_valid_labels, and scored per sample, then per study, then over studies.
Validation: argmax of the stored pipeline probabilities, mapped the same way, must equal predicted_subclass in the
pipeline's predicted_meta; arms old and new must reproduce the stored probabilities.
"""
import os, glob, json, hashlib, datetime
import numpy as np, pandas as pd, anndata as ad
from sklearn.ensemble import RandomForestClassifier
from sklearn.neighbors import KNeighborsClassifier
from sklearn.metrics import precision_recall_fscore_support

OUT = os.path.dirname(os.path.abspath(__file__))
RES = "/cosmos/data/nextflow-eval-pipeline/results"
RUN = {"old": f"{RES}/annotation-benchmark-mm-probs-2026-10-28", "new": f"{RES}/mus_musculus_l4rspaca_refs_20studies_cap100_2026-12-17"}
REF = {"old": f"{RES}/cache/refs/census-map-fixes/mus_musculus/2024-07-01/brain/dataset_id/sub_500/refs/whole_cortex.h5ad",
       "new": f"{RES}/cache/refs/mouse_refs_l4rspaca_2026-12-17/mus_musculus/2024-07-01/brain/dataset_id/sub_500/refs/whole_cortex.h5ad"}
WORK = "/cosmos/data/nextflow-eval-pipeline-work/mus_musculus_l4rspaca_refs_20studies_cap100_2026-12-17/work_predict_500"
MAP = "/space/grp/rschwartz/rschwartz/benchmark-tracking/unattended/runs/mouse_rebuild_refs_and_rerun_20261217T1947/meta_e18b729/meta/census_map_mouse_author.tsv"
STUDIES = ["GSE124952", "GSE181021.2", "GSE185454", "GSE199460.2", "GSE214244.1", "GSE247339.1", "GSE247339.2"]
L4 = "L4 RSP-ACA"; KEYS = ["subclass", "class", "family", "global"]

mp = pd.read_csv(MAP, sep="\t")[KEYS].drop_duplicates("subclass").set_index("subclass")
levels = {}
for k in KEYS:
    for v in mp.reset_index()[k].unique():
        levels[v] = k  # last (highest) column in which the label appears, as in map_valid_labels

def map_pred(raw, truth):
    out = []
    for r, t in zip(raw, truth):
        lv = levels.get(t, "subclass")
        out.append(mp.loc[r, lv] if (lv != "subclass" and r in mp.index) else r)
    return np.array(out, dtype=object)

def macro(t, p):
    labs = sorted(set(t))
    f = precision_recall_fscore_support(t, p, labels=labs, zero_division=np.nan)[2]
    return float(np.nanmean(f)), dict(zip(labs, f))

def load_ref(path):
    a = ad.read_h5ad(path, backed="r")
    return pd.DataFrame(np.asarray(a.obsm["scvi"]), index=a.obs.soma_joinid.values), a.obs.subclass.astype(str).values

Xo, yo = load_ref(REF["old"]); Xn, yn = load_ref(REF["new"])
l4 = yn == L4
arms = {"old": (Xo.values, yo), "new": (Xn.values, yn),
        "old_plus_l4": (np.vstack([Xo.values, Xn.values[l4]]), np.concatenate([yo, yn[l4]])),
        "new_minus_l4": (Xn.values[~l4], yn[~l4])}
models = {}
for a, (X, y) in arms.items():
    models[(a, "scvi_rf")] = RandomForestClassifier(class_weight="balanced", random_state=42, n_jobs=8).fit(X, y)
    models[(a, "scvi_knn")] = KNeighborsClassifier(n_neighbors=15, weights="distance").fit(X, y)

# processed queries from the new run's MAP_QUERY tasks (trace -> work dir)
tr = pd.read_csv(f"{RUN['new']}/predict/ref_500/trace.txt", sep="\t")
qpath = {}
for h in tr.loc[tr.name.str.startswith("MAP_QUERY"), "hash"]:
    d = glob.glob(f"{WORK}/{h}*")[0]
    for f in glob.glob(f"{d}/*_processed.h5ad"):
        qpath[os.path.basename(f).replace("_processed.h5ad", "")] = f
inputs = {REF["old"]: None, REF["new"]: None, MAP: None}

rows, val = [], []
for s in STUDIES:
    for q in sorted(k for k in qpath if k.startswith(s + "_")):
        qa = ad.read_h5ad(qpath[q]); Z = np.asarray(qa.obsm["scvi"]); cid = qa.obs["cell_id"].astype(str).values
        for m in ("scvi_rf", "scvi_knn"):
            pm = {}
            for v in ("old", "new"):
                b = f"{RUN[v]}/score_split_allcutoffs/ref_500/cutoff_0/{m}/{s}/whole_cortex/{q}/predicted_meta"
                pm[v] = pd.read_csv(glob.glob(f"{b}/*.predictions.0.0.tsv.gz")[0], sep="\t", usecols=["cell_id", "subclass", "predicted_subclass"], dtype=str).set_index("cell_id")
                pr = pd.read_csv(f"{RUN[v]}/predict/ref_500/predictions/{m}/{s}/whole_cortex/{q}/probs.tsv.gz", sep="\t")
                raw = pd.Series(pr.columns.values[pr.values.argmax(1)], index=cid).reindex(pm[v].index)
                val.append(dict(check="stored_probs_vs_predicted_meta", run=v, method=m, query=q,
                                agree=float(np.mean(map_pred(raw.values, pm[v].subclass.values) == pm[v].predicted_subclass.values))))
                pm[v + "_raw"] = raw
            truth = pm["new"].subclass.values; keep = pd.Index(cid).get_indexer(pm["new"].index)
            for a in arms:
                mdl = models[(a, m)]
                raw = mdl.classes_[mdl.predict_proba(Z).argmax(1)][keep]
                if a in ("old", "new"):
                    val.append(dict(check="refit_vs_stored_argmax", run=a, method=m, query=q, agree=float(np.mean(raw == pm[a + "_raw"].values))))
                f, per = macro(truth, map_pred(raw, truth))
                rows.append(dict(method=m, arm=a, study=s, query=q, macro_f1=f, pred_l4=int(np.sum(raw == L4)),
                                 **{f"f1_{k}": v for k, v in per.items()}))

res = pd.DataFrame(rows); res.to_csv(f"{OUT}/rf_control_per_sample.tsv", sep="\t", index=False)
pd.DataFrame(val).groupby(["check", "run", "method"]).agree.agg(["mean", "min", "size"]).reset_index().to_csv(f"{OUT}/rf_control_validation.tsv", sep="\t", index=False)
st = res.groupby(["method", "arm", "study"]).macro_f1.mean().reset_index()
st.pivot_table(index=["method", "study"], columns="arm", values="macro_f1").reset_index().to_csv(f"{OUT}/rf_control_study.tsv", sep="\t", index=False)
summ = st.groupby(["method", "arm"]).macro_f1.mean().unstack()
summ.to_csv(f"{OUT}/rf_control_summary.tsv", sep="\t")
tcols = [c for c in res.columns if c.startswith("f1_")]
ty = res.groupby(["method", "arm", "study"])[tcols].mean().groupby(["method", "arm"]).mean().T
ty.to_csv(f"{OUT}/rf_control_subclass.tsv", sep="\t")
print(summ.round(4)); print(pd.read_csv(f"{OUT}/rf_control_validation.tsv", sep="\t"))
