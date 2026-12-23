#!/usr/bin/env python3
"""Region assignment regression: run the moved score/bin/assign_regions.py on the same 211 queries as the validated
run (empty query dirs built from validation/sample_region_assignment.tsv), with both metadata dirs and
meta/sample_region_overrides.tsv, then compare per-sample region with the validated table.
Usage: check_assignment.py <validated sample_region_assignment.tsv> <assign_regions.py> <overrides> <md dirs> <out_dir>"""
import os, subprocess, sys
import pandas as pd

val_f, script, ovf, md, out = sys.argv[1:6]
V = pd.read_csv(val_f, sep="\t", dtype=str)
fake = os.path.join(out, "fake_predict")
for _, r in V.iterrows():
    os.makedirs(os.path.join(fake, "predictions/scvi_rf", r.study, "whole_cortex", r["query"]), exist_ok=True)
res = os.path.join(out, "assign_out"); os.makedirs(res, exist_ok=True)
subprocess.run([sys.executable, script, md, fake, ovf, res], check=True)
N = pd.read_csv(os.path.join(res, "sample_region_assignment.tsv"), sep="\t", dtype=str)
m = V.merge(N, on=["study", "query", "sample_id"], how="outer", suffixes=("_validated", "_new"), indicator=True)
m["region_same"] = m.query_region_validated == m.query_region_new
m["reason_same"] = m.reason_validated.fillna("") == m.reason_new.fillna("")
m.to_csv(os.path.join(out, "assignment_vs_validated.tsv"), sep="\t", index=False)
print("samples validated/new/both:", len(V), len(N), int((m._merge == "both").sum()))
print("query_region identical:", int(m.region_same.sum()), "of", len(m))
print("reason differs (expected only the five GSE199460.2 override rows):")
print(m.loc[~m.reason_same, ["study", "sample_id", "query_region_validated", "query_region_new", "reason_new"]].to_string(index=False))
print(N.groupby(["study", "query_region"]).size().unstack(fill_value=0).to_string())
