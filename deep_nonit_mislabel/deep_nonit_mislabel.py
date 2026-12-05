#!/usr/bin/env python3
"""
Which author labels does our nomenclature map send to the deep layer non-IT class (L5 ET, L5/6 NP, L6 CT, L6b),
and how do the classifiers call those cells? Human queries, census 2024-07-01, ref_500, cutoff 0, subclass level.

1. Lists every (study, author label, subclass) in meta/relabel_homo_sapiens/*_relabel.tsv whose subclass maps to
   class "deep layer non-IT" in the census map of homo_sapiens_three_classifier_cmc_only.
2. Reads per-cell predictions (knn-and-ma-et-al, ref_500/cutoff_0) for every (method, study, reference, query)
   whose F1 table holds a deep non-IT label with support > 0. The author label is the cell_type column of the
   prediction file; it must reproduce the relabel table's subclass and the F1 table's support.
3. Writes label_predictions.tsv: per author label, n cells and the share predicted as each subclass, for the
   deployed setting (scvi_rf, whole_cortex) and pooled over all classifiers and the references that hold all four
   deep non-IT subclasses and L2/3-6 IT (ref_support > 0). The census subclass "L2/3-6 IT" lumps every IT type,
   so deep IT calls (L5 IT, L6 IT, L6 IT Car3) appear as "L2/3-6 IT".
"""
import sys as _sys, pathlib as _pl; _sys.path.insert(0, str(_pl.Path(__file__).resolve().parents[1] / "lib"))
from bph_paths import NF_RESULTS, WORKSPACE  # noqa: E402  (config/paths.env)
import hashlib, json, sys
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = Path(WORKSPACE)
RUN = ROOT / "evaluation_summary.nf/2024-07-01/homo_sapiens_three_classifier_cmc_only"
CENSUS = RUN / "census_map_human.HEAD_852f62e5.tsv"
F1 = RUN / "100/dataset_id/SCT/gap_false/params_added/ref_500_cutoff_0_f1_results.tsv.gz"
RELABEL = ROOT / "annotation-benchmark/meta/relabel_homo_sapiens"
PRED = Path(f"{NF_RESULTS}/knn-and-ma-et-al/2024-07-01/homo_sapiens/100/dataset_id/"
            "SCT/gap_false/ref_500/cutoff_0")
DATA_VERSION = "census 2024-07-01; homo_sapiens_three_classifier_cmc_only; predictions knn-and-ma-et-al ref_500 cutoff_0"
DEPLOYED = ("scvi_rf", "whole_cortex")
OUTLIERS = json.load(open(RUN / "params.hs.cmc_only.json"))["remove_outliers"]
THREADS = 24


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def read_pred(job):
    path, tag = job
    x = pd.read_csv(path, sep="\t", usecols=["cell_type", "subclass", "predicted_subclass"], dtype=str)
    return x[x.subclass.isin(DEEP)].assign(**tag), sha256(path)


census = pd.read_csv(CENSUS, sep="\t")
DEEP = sorted(census.loc[census["class"] == "deep layer non-IT", "subclass"].unique())
inputs = {str(CENSUS): sha256(CENSUS), str(F1): sha256(F1)}

# 1. relabel rows mapped into deep non-IT
rl = []
for f in sorted(RELABEL.glob("*_relabel.tsv")):
    t = pd.read_csv(f, sep="\t", dtype=str)
    inputs[str(f)] = sha256(f)
    rl.append(t.assign(study=f.name.replace("_relabel.tsv", "")))
rl = pd.concat(rl)
rl = rl[rl.subclass.isin(DEEP)].rename(columns={"cell_type": "author_label"})

# 2. per-cell predictions
d = pd.read_csv(F1, sep="\t", usecols=["study", "query", "reference", "label", "support", "ref_support", "method",
                                       "key"], low_memory=False)
d = d[d.key == "subclass"]
full_refs = (d[d.label.isin(DEEP + ["L2/3-6 IT"])].groupby(["reference", "label"]).ref_support.max().unstack())
full_refs = sorted(full_refs.index[(full_refs > 0).all(1)])
deep = d[d.label.isin(DEEP) & (d.support > 0)]
jobs = []
for (meth, study, ref, q), g in deep.groupby(["method", "study", "reference", "query"]):
    p = PRED / meth / study / ref / q / "predicted_meta" / f"{q}_{ref}.predictions.0.0.tsv.gz"
    jobs.append((p, dict(method=meth, study=study, reference=ref, query=q)))
print(len(jobs), "prediction files", file=sys.stderr)
with ThreadPoolExecutor(THREADS) as ex:
    res = list(ex.map(read_pred, jobs))
cells = pd.concat([r[0] for r in res], ignore_index=True)
h = hashlib.sha256()
for (p, _), (_, s) in sorted(zip(jobs, res), key=lambda z: str(z[0][0])):
    h.update(s.encode())
inputs[f"{PRED} ({len(jobs)} predictions.0.0.tsv.gz files; sha256 of their concatenated sha256s)"] = h.hexdigest()

# checks: support matches F1 table; author label -> subclass matches relabel table
n = cells.groupby(["method", "study", "reference", "query", "subclass"]).size()
s = deep.set_index(["method", "study", "reference", "query", "label"]).support
assert (n.reindex(s.index).fillna(0).astype(int) == s.astype(int)).all(), "cells do not match F1 support"
pairs = cells[["study", "cell_type", "subclass"]].drop_duplicates()
m = pairs.merge(rl, left_on=["study", "cell_type"], right_on=["study", "author_label"], how="left")
assert (m.subclass_x == m.subclass_y).all(), m[m.subclass_x != m.subclass_y]

# 3. shares per author label
def summarise(x, setting):
    k = ["study", "cell_type", "subclass"]
    t = x.groupby(k + ["predicted_subclass"]).size().unstack(fill_value=0)
    n_cells = t.sum(1)
    out = (t.div(n_cells, axis=0) * 100).round(1)
    out.columns = [f"pct_{c}" for c in out.columns]
    out.insert(0, "n_predictions", n_cells)
    return out.reset_index().assign(setting=setting)

dep = cells[(cells.method == DEPLOYED[0]) & (cells.reference == DEPLOYED[1])]
pooled = cells[cells.reference.isin(full_refs)]
tab = pd.concat([summarise(dep, "deployed: scvi_rf, whole_cortex"),
                 summarise(pooled, f"pooled: 3 classifiers x {len(full_refs)} references")]).fillna(0)
# cells per label (one classifier/reference, i.e. the deployed setting)
ncell = dep.groupby(["study", "cell_type"]).size().rename("n_cells")
tab = tab.merge(ncell.reset_index(), on=["study", "cell_type"], how="left")
tab["outlier_study"] = tab.study.isin(OUTLIERS)
pct = [c for c in tab.columns if c.startswith("pct_")]
lead = ["setting", "study", "cell_type", "subclass", "outlier_study", "n_cells", "n_predictions"]
tab = tab.rename(columns={"pct_L2/3-6 IT": "pct_IT"})
pct = [("pct_IT" if c == "pct_L2/3-6 IT" else c) for c in pct]
pct = ["pct_IT"] + sorted(c for c in pct if c != "pct_IT")
tab = tab[lead + pct].rename(columns={"cell_type": "author_label"}).sort_values(["setting", "pct_IT"],
                                                                                 ascending=[True, False])
tab.to_csv(HERE / "label_predictions.tsv", sep="\t", index=False)
rl.to_csv(HERE / "relabel_deep_nonit.tsv", sep="\t", index=False, columns=["study", "author_label", "subclass"])

json.dump({"script": str(Path(__file__).resolve()), "script_sha256": sha256(__file__),
           "data_version": DATA_VERSION, "timestamp": datetime.now().astimezone().isoformat(timespec="seconds"),
           "deep_nonit_subclasses": DEEP, "pooled_references": full_refs, "inputs_sha256": inputs,
           "outputs_sha256": {f: sha256(HERE / f) for f in ["label_predictions.tsv", "relabel_deep_nonit.tsv"]}},
          open(HERE / "manifest.json", "w"), indent=1)
print(tab.to_string(), file=sys.stderr)
