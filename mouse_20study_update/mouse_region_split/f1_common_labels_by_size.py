#!/usr/bin/env python3
"""Glue for the REPORT.md tables: common-label subclass macro F1 at every reference size (50, 100, 500), cutoff 0.
f1_common_labels.py writes size 500 only; this repeats its definition at all three sizes (labels with support > 0
scored by all three branches, per sample, then per study, then mean over studies) and asserts that size 500 equals
f1_common_labels_per_study.tsv. Writes f1_common_labels_by_size_per_study.tsv and f1_common_labels_by_size_summary.tsv.
Also writes reference_cell_totals.tsv (cells per reference and size, summed over subclasses in
validation/reference_subclass_counts.tsv) for Table 1 of REPORT.md, which make_figures.py used to print.
Usage: /usr/bin/python3 f1_common_labels_by_size.py"""
import json, os
import numpy as np
import pandas as pd

H = os.path.dirname(os.path.abspath(__file__))
OLD7 = ["GSE124952", "GSE181021.2", "GSE185454", "GSE199460.2", "GSE214244.1", "GSE247339.1", "GSE247339.2"]
man = json.load(open(f"{H}/manifest.json"))
lab = {k: next(p for p in man["inputs"] if man[k] in p and p.endswith("label_results.tsv.gz")) for k in ("baseline", "data_version")}
A = pd.read_csv(f"{H}/validation/sample_region_assignment.tsv", sep="\t", dtype=str)
reg = pd.Series(A.query_region.values, index=A.study + "|" + A.sample_id)
COLS = ["query", "study", "reference", "label", "f1_score", "support", "key", "cutoff", "method", "subsample_ref"]


def load(f):
    it = pd.read_csv(f, sep="\t", usecols=COLS, chunksize=500000, low_memory=False)
    d = pd.concat(c[(c.key == "subclass") & (c.cutoff == 0) & (c.support > 0)
                    & c.reference.str.replace("_", " ").str.startswith("whole cortex")] for c in it)
    d["reference"] = d.reference.str.replace("_", " ")
    d["sid"] = d.study + "|" + d["query"].str.replace("_", " ").str.split(" ").str[1]
    return d[["sid", "study", "method", "reference", "label", "f1_score", "subsample_ref"]]


o, n = load(lab["baseline"]), load(lab["data_version"])
K = ["sid", "study", "method", "label", "subsample_ref"]
V = ["old_unsplit", "new_unsplit", "new_region_matched"]
a = o[o.reference == "whole cortex"].rename(columns={"f1_score": V[0]})[K + [V[0]]]
b = n[n.reference == "whole cortex"].rename(columns={"f1_score": V[1]})[K + [V[1]]]
r = n[n.reference.str.startswith("whole cortex region ")]
r = r[r.reference.str.rsplit(" ", n=1).str[-1] == r.sid.map(reg)].rename(columns={"f1_score": V[2]})[K + [V[2]]]
m = a.merge(b, on=K, how="outer").merge(r, on=K, how="outer").dropna(subset=V)
m = m[m.sid.map(reg).isin(["cortex", "hippocampus"])].assign(query_region=lambda x: x.sid.map(reg))
S = m.groupby(["subsample_ref", "method", "study", "sid", "query_region"])[V].mean().reset_index()            # per sample
T = S.groupby(["subsample_ref", "method", "study"]).agg(n_samples=("sid", "nunique"), regions=("query_region", lambda x: ",".join(sorted(set(x)))),
                                                        **{v: (v, "mean") for v in V}).reset_index()           # per study
T["delta_region_vs_new_unsplit"] = T.new_region_matched - T.new_unsplit
T["study_set"] = np.where(T.study.isin(OLD7), "old7", "new13")
F = pd.read_csv(f"{H}/f1_common_labels_per_study.tsv", sep="\t")
chk = T[T.subsample_ref == 500].merge(F, on=["method", "study"], suffixes=("", "_f"))
assert len(chk) == len(F) and np.allclose(chk[V].values, chk[[v + "_f" for v in V]].values), "size 500 differs from f1_common_labels_per_study.tsv"
T.rename(columns={"subsample_ref": "size"}).to_csv(f"{H}/f1_common_labels_by_size_per_study.tsv", sep="\t", index=False)
rows = []
for (size, mth), g in T.groupby(["subsample_ref", "method"]):
    for name, gg in [("cortex studies", g[g.regions == "cortex"]), ("hippocampus studies", g[g.regions == "hippocampus"]),
                     ("old7", g[g.study_set == "old7"]), ("new13", g[g.study_set == "new13"]), ("all", g)]:
        rows.append(dict(size=int(size), cutoff=0, method=mth, study_set=name, n_studies=len(gg),
                         n_studies_higher=int((gg.delta_region_vs_new_unsplit > 0).sum()), **gg[V + ["delta_region_vs_new_unsplit"]].mean().to_dict()))
U = pd.DataFrame(rows); U.to_csv(f"{H}/f1_common_labels_by_size_summary.tsv", sep="\t", index=False)
print(U.round(3).to_string(index=False))
C = pd.read_csv(f"{H}/validation/reference_subclass_counts.tsv", sep="\t")
refs = [c for c in C.columns if c not in ("size", "subclass") and "previous run" not in c]
C.groupby("size")[refs].sum().T.rename_axis("reference").to_csv(f"{H}/reference_cell_totals.tsv", sep="\t")
