#!/usr/bin/env python
"""Mouse Microglia and Macrophage precision, recall and F1 with the aggregated reference (whole cortex).

Run: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python microglia_precision_recall.py
Reads the label_results.tsv.gz that Figure 3 uses (subclass key, support > 0, threshold 0) and averages
samples -> studies -> mean over studies, as in Figure 3. Two settings: deployed (scvi_rf, 500 cells per type)
and all (classifiers and reference sizes averaged within each sample first). Precision is undefined when a
sample has no predictions of the type; precision_skip drops those rows, precision_zero counts them as 0.
Writes microglia_precision_recall.tsv (per study and overall) and manifest_microglia_pr.json.
"""
import sys as _sys, pathlib as _pl; _sys.path.insert(0, str(_pl.Path(__file__).resolve().parents[1] / "lib"))
from bph_paths import WORKSPACE  # noqa: E402  (config/paths.env)
import hashlib, json
from datetime import datetime
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
LR = Path(f"{WORKSPACE}/evaluation_summary.nf/2024-07-01/mus_musculus_split_taxonomy/100/"
          "dataset_id/SCT/gap_false/aggregated_results/files/label_results.tsv.gz")
OUT, MAN = HERE / "microglia_precision_recall.tsv", HERE / "manifest_microglia_pr.json"
DATA_VERSION = "census 2024-07-01; ref_100, cutoff 0, subclass; mus_musculus_split_taxonomy; reference whole cortex"
LABELS = ["Microglia", "Macrophage"]


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


t = pd.read_csv(LR, sep="\t", usecols=["query", "study", "reference", "label", "f1_score", "precision", "recall",
                                       "support", "predicted_support", "key", "cutoff", "method", "subsample_ref"])
t = t[(t.key == "subclass") & (t.support > 0) & (t.cutoff == 0) & (t.reference == "whole cortex")
      & t.label.isin(LABELS)].dropna(subset=["f1_score"])
t["precision_skip"], t["precision_zero"] = t.precision, t.precision.fillna(0)
M = ["precision_skip", "precision_zero", "recall", "f1_score"]

rows = []
for setting, x in [("deployed_scvi_rf_500", t[(t.method == "scvi_rf") & (t.subsample_ref == 500)]),
                   ("all_classifiers_ref_sizes", t)]:
    x = x.groupby(["label", "study", "query"])[M].mean()
    st = x.groupby(["label", "study"])[M].mean()
    st["n_samples"] = x.groupby(["label", "study"]).size()
    ov = st.groupby("label")[M].mean()
    ov["n_samples"], ov["n_studies"] = st.groupby("label").n_samples.sum(), st.groupby("label").size()
    rows += [st.reset_index().assign(setting=setting, level="study"),
             ov.reset_index().assign(setting=setting, level="overall", study="all")]
res = pd.concat(rows)[["setting", "level", "label", "study", *M, "n_samples", "n_studies"]]
res.round(4).to_csv(OUT, sep="\t", index=False)

me = Path(__file__).resolve()
json.dump({"script": str(me), "script_sha256": sha256(me), "data_version": DATA_VERSION,
           "timestamp": datetime.now().astimezone().isoformat(timespec="seconds"),
           "inputs_sha256": {str(LR): sha256(LR)}, "inputs_mtime": {str(LR): datetime.fromtimestamp(LR.stat().st_mtime).isoformat()},
           "outputs_sha256": {str(OUT): sha256(OUT)}}, open(MAN, "w"), indent=1)
print(res[res.level == "overall"].round(3).to_string(index=False))
