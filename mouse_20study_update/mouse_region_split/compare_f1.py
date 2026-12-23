#!/usr/bin/env python3
"""Subclass macro F1, previous run (whole cortex) vs region-split run (whole cortex and region-matched reference).
Per sample, then mean per study, then mean over studies; cells are never pooled. Size 500, cutoff 0.
Each sample takes the reference of its own region from validation/sample_region_assignment.tsv; samples without
a region are left out of the region-matched columns and listed.
Usage: compare_f1.py <old evalsum sample_results.tsv.gz> <new evalsum sample_results.tsv.gz> <out_dir>"""
import os, sys
import pandas as pd

old_f, new_f, out = sys.argv[1:4]
OLD7 = ["GSE124952", "GSE181021.2", "GSE185454", "GSE199460.2", "GSE214244.1", "GSE247339.1", "GSE247339.2"]
BASES = {"whole cortex": "aggregated", "Single-cell RNA-seq for all cortical  hippocampal regions 10x": "10x",
         "Single-cell RNA-seq for all cortical  hippocampal regions SMART-Seq v4": "SMART-Seq v4"}
A = pd.read_csv(f"{out}/validation/sample_region_assignment.tsv", sep="\t", dtype=str)
A["sid"] = A.study + "|" + A.sample_id
reg = A.set_index("sid").query_region


def load(f):
    d = pd.read_csv(f, sep="\t", low_memory=False)
    d = d[(d.key == "subclass") & (d.cutoff.astype(float) == 0) & (d.subsample_ref.astype(int) == 500)].copy()
    d["reference"] = d.reference.str.replace("_", " ")
    d["sid"] = d.study + "|" + d["query"].str.replace("_", " ").str.split(" ").str[1]
    return d[["sid", "study", "method", "reference", "macro_f1"]]


o, n = load(old_f), load(new_f)
assert set(o.sid) == set(A.sid) and set(n.sid) == set(A.sid), "sample sets differ from the assignment table"
rows = []
for base, short in BASES.items():
    a = o[o.reference == base].rename(columns={"macro_f1": "old_unsplit"}).drop(columns="reference")
    b = n[n.reference == base].rename(columns={"macro_f1": "new_unsplit"}).drop(columns="reference")
    r = n[n.reference.str.startswith(base + " region ")].copy()
    r["ref_region"] = r.reference.str.rsplit(" ", n=1).str[-1]
    r = r[r.ref_region == r.sid.map(reg)]          # own region only
    assert (r.ref_region == r.sid.map(reg)).all()
    r = r.rename(columns={"macro_f1": "new_region_matched", "reference": "region_reference"})
    m = a.merge(b, on=["sid", "study", "method"], how="outer").merge(r, on=["sid", "study", "method"], how="left")
    m.insert(0, "reference_family", short)
    rows.append(m)
S = pd.concat(rows)
S["query_region"] = S.sid.map(reg)
S["study_set"] = S.study.map(lambda x: "old7" if x in OLD7 else "new13")
S.to_csv(f"{out}/f1_per_sample.tsv", sep="\t", index=False)
chk = S.dropna(subset=["new_region_matched"])
assert (chk.ref_region == chk.query_region).all(), "a sample was matched to the wrong region"
V = ["old_unsplit", "new_unsplit", "new_region_matched"]
T = S.groupby(["reference_family", "method", "study", "study_set"]).agg(
    n_samples=("sid", "nunique"), n_region_matched=("new_region_matched", "count"),
    regions=("query_region", lambda x: ",".join(sorted(set(x)))), **{v: (v, "mean") for v in V}).reset_index()
# means over the same samples: restrict the unsplit columns to region-matched samples
M = S.dropna(subset=["new_region_matched"]).groupby(["reference_family", "method", "study"])[["old_unsplit", "new_unsplit"]].mean() \
    .add_suffix("_matched_samples").reset_index()
T = T.merge(M, on=["reference_family", "method", "study"], how="left")
T["delta_region_vs_new_unsplit"] = T.new_region_matched - T.new_unsplit_matched_samples
T["delta_region_vs_old"] = T.new_region_matched - T.old_unsplit_matched_samples
T.to_csv(f"{out}/f1_per_study.tsv", sep="\t", index=False)
sums = []
C = V + ["old_unsplit_matched_samples", "new_unsplit_matched_samples"]
for (rf, m), g in T.groupby(["reference_family", "method"]):
    for name, gg in [("old7", g[g.study_set == "old7"]), ("new13", g[g.study_set == "new13"]), ("all20", g),
                     ("cortex studies", g[g.regions == "cortex"]), ("hippocampus studies", g[g.regions == "hippocampus"])]:
        sums.append(dict(reference_family=rf, method=m, study_set=name, n_studies=len(gg),
                         n_studies_region_matched=int(gg.new_region_matched.notna().sum()), **gg[C].mean().to_dict()))
U = pd.DataFrame(sums); U.to_csv(f"{out}/f1_summary.tsv", sep="\t", index=False)
S[S.new_region_matched.isna() & (S.reference_family == "aggregated") & (S.method == "scvi_rf")][["study", "sid", "query_region"]] \
    .to_csv(f"{out}/f1_samples_without_region_reference.tsv", sep="\t", index=False)
pd.set_option("display.width", 250)
print(U[U.reference_family == "aggregated"].round(3).to_string(index=False))
print(T[(T.reference_family == "aggregated") & T.study.isin(["GSE270951.1", "GSE270951.3"])].round(3).to_string(index=False))
