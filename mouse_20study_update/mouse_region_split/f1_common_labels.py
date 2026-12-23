#!/usr/bin/env python3
"""Macro F1 over the labels scored in all three branches (previous whole cortex, new whole cortex, new region-matched).
score/ leaves a label out of a sample's macro F1 when the reference lacks it, so a region reference that lacks a
type (OPC, pericyte, macrophage and neural stem cell in the aggregated hippocampus reference) scores fewer labels
and its macro F1 is not comparable with the unsplit one. Here each sample's macro F1 is the mean F1 over labels with
support > 0 that all three branches scored. Per sample, then per study, then over studies. Aggregated reference, size 500, cutoff 0.
Usage: f1_common_labels.py <old evalsum label_results.tsv.gz> <new evalsum label_results.tsv.gz> <out_dir>"""
import sys
import pandas as pd

old_f, new_f, out = sys.argv[1:4]
OLD7 = ["GSE124952", "GSE181021.2", "GSE185454", "GSE199460.2", "GSE214244.1", "GSE247339.1", "GSE247339.2"]
A = pd.read_csv(f"{out}/validation/sample_region_assignment.tsv", sep="\t", dtype=str)
reg = (A.study + "|" + A.sample_id).to_frame("sid").assign(r=A.query_region).set_index("sid").r
COLS = ["query", "study", "reference", "label", "f1_score", "support", "key", "cutoff", "method", "subsample_ref"]


def load(f):
    it = pd.read_csv(f, sep="\t", usecols=COLS, chunksize=500000, low_memory=False)
    d = pd.concat(c[(c.key == "subclass") & (c.cutoff == 0) & (c.subsample_ref == 500) & (c.support > 0)
                    & c.reference.str.replace("_", " ").str.startswith("whole cortex")] for c in it)
    d["reference"] = d.reference.str.replace("_", " ")
    d["sid"] = d.study + "|" + d["query"].str.replace("_", " ").str.split(" ").str[1]
    return d[["sid", "study", "method", "reference", "label", "f1_score", "support"]]


o, n = load(old_f), load(new_f)
K = ["sid", "study", "method", "label"]
a = o[o.reference == "whole cortex"].rename(columns={"f1_score": "old_unsplit"})[K + ["old_unsplit", "support"]]
b = n[n.reference == "whole cortex"].rename(columns={"f1_score": "new_unsplit"})[K + ["new_unsplit"]]
r = n[n.reference.str.startswith("whole cortex region ")].copy()
r = r[r.reference.str.rsplit(" ", n=1).str[-1] == r.sid.map(reg)].rename(columns={"f1_score": "new_region_matched"})[K + ["new_region_matched"]]
m = a.merge(b, on=K, how="outer").merge(r, on=K, how="outer")
m = m[m.sid.map(reg).isin(["cortex", "hippocampus"])]
m["query_region"] = m.sid.map(reg)
V = ["old_unsplit", "new_unsplit", "new_region_matched"]
# labels the region-matched reference did not score
d = m[m.new_region_matched.isna() & m.new_unsplit.notna()]
d.groupby(["method", "query_region", "label"]).agg(n_samples=("sid", "nunique"), n_studies=("study", "nunique"), n_cells=("support", "sum"),
                                                   mean_f1_new_unsplit=("new_unsplit", "mean")).reset_index() \
    .to_csv(f"{out}/labels_not_scored_by_region_reference.tsv", sep="\t", index=False)
c = m.dropna(subset=V)
S = c.groupby(["method", "study", "sid", "query_region"]).agg(n_common_labels=("label", "size"), **{v: (v, "mean") for v in V}).reset_index()
nl = m.groupby(["method", "sid"]).agg(n_labels_unsplit=("new_unsplit", "count"), n_labels_region=("new_region_matched", "count")).reset_index()
S = S.merge(nl, on=["method", "sid"]); S.to_csv(f"{out}/f1_common_labels_per_sample.tsv", sep="\t", index=False)
T = S.groupby(["method", "study"]).agg(n_samples=("sid", "nunique"), regions=("query_region", lambda x: ",".join(sorted(set(x)))),
                                       mean_labels_unsplit=("n_labels_unsplit", "mean"), mean_labels_region=("n_labels_region", "mean"),
                                       **{v: (v, "mean") for v in V}).reset_index()
T["delta_region_vs_new_unsplit"] = T.new_region_matched - T.new_unsplit
T["study_set"] = T.study.map(lambda x: "old7" if x in OLD7 else "new13")
T.to_csv(f"{out}/f1_common_labels_per_study.tsv", sep="\t", index=False)
rows = []
for mth, g in T.groupby("method"):
    for name, gg in [("old7", g[g.study_set == "old7"]), ("new13", g[g.study_set == "new13"]), ("all", g),
                     ("cortex studies", g[g.regions == "cortex"]), ("hippocampus studies", g[g.regions == "hippocampus"])]:
        rows.append(dict(method=mth, study_set=name, n_studies=len(gg), n_studies_higher=int((gg.delta_region_vs_new_unsplit > 0).sum()),
                         **gg[V + ["delta_region_vs_new_unsplit", "mean_labels_unsplit", "mean_labels_region"]].mean().to_dict()))
U = pd.DataFrame(rows); U.to_csv(f"{out}/f1_common_labels_summary.tsv", sep="\t", index=False)
pd.set_option("display.width", 250)
print(U.round(3).to_string(index=False))
print(T[T.method == "scvi_rf"].round(3).to_string(index=False))
print(pd.read_csv(f"{out}/labels_not_scored_by_region_reference.tsv", sep="\t").query("method=='scvi_rf'").round(3).to_string(index=False))
