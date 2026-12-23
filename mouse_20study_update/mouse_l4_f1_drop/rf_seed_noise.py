#!/usr/bin/env python3
"""RF seed noise: refit the whole-cortex 500 RF with random_state 1-10 on the old, new and new-minus-L4 references
(see rf_control.py). Per sample, then study mean, then mean over studies; SD over seeds."""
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

SEEDS = list(range(1, 11))
tr = pd.read_csv(f"{RUN['new']}/predict/ref_500/trace.txt", sep="\t")
qpath = {}
for h in tr.loc[tr.name.str.startswith("MAP_QUERY"), "hash"]:
    for f in glob.glob(glob.glob(f"{WORK}/{h}*")[0] + "/*_processed.h5ad"):
        qpath[os.path.basename(f).replace("_processed.h5ad", "")] = f
Q = []
for s in STUDIES:
    for q in sorted(k for k in qpath if k.startswith(s + "_")):
        qa = ad.read_h5ad(qpath[q]); cid = qa.obs["cell_id"].astype(str).values
        b = f"{RUN['new']}/score_split_allcutoffs/ref_500/cutoff_0/scvi_rf/{s}/whole_cortex/{q}/predicted_meta"
        pm = pd.read_csv(glob.glob(f"{b}/*.predictions.0.0.tsv.gz")[0], sep="\t", usecols=["cell_id", "subclass"], dtype=str)
        Q.append((s, q, np.asarray(qa.obsm["scvi"]), pd.Index(cid).get_indexer(pm.cell_id), pm.subclass.values))
rows = []
for a in ("old", "new", "new_minus_l4"):
    X, y = arms[a]
    for sd in SEEDS:
        mdl = RandomForestClassifier(class_weight="balanced", random_state=sd, n_jobs=8).fit(X, y)
        for s, q, Z, keep, truth in Q:
            raw = mdl.classes_[mdl.predict_proba(Z).argmax(1)][keep]
            f, per = macro(truth, map_pred(raw, truth))
            rows.append(dict(arm=a, seed=sd, study=s, query=q, macro_f1=f, **{f"f1_{k}": v for k, v in per.items()}))
res = pd.DataFrame(rows); res.to_csv(f"{OUT}/rf_seed_noise_per_sample.tsv", sep="\t", index=False)
per_seed = res.groupby(["arm", "seed", "study"]).macro_f1.mean().groupby(["arm", "seed"]).mean().reset_index()
summ = per_seed.groupby("arm").macro_f1.agg(["mean", "std", "min", "max"]).reset_index()
summ.to_csv(f"{OUT}/rf_seed_noise_summary.tsv", sep="\t", index=False)
opc = res.groupby(["arm", "seed", "study"])["f1_OPC"].mean().groupby(["arm", "seed"]).mean().groupby("arm").agg(["mean", "std"])
opc.to_csv(f"{OUT}/rf_seed_noise_opc.tsv", sep="\t")
print(summ.round(4)); print(opc.round(3))
