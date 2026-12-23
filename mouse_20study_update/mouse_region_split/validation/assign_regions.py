#!/usr/bin/env python3
"""Assign each query sample to cortex or hippocampus from its sample metadata (region, tissue, BioSource).
A sample is assigned only when every informative column agrees; otherwise it is listed as unassignable.
Hippocampus terms follow lib/utils.py HIPPOCAMPAL_TISSUES (hippocampal formation, subicular, entorhinal).
Usage: assign_regions.py <metadata_dir> <baseline predict ref dir> <out_dir>"""
import glob, os, re, sys
import pandas as pd

md, pred, out = sys.argv[1:4]
HIP = re.compile(r"hippocamp|ammon|entorhinal|subic|dentate", re.I)
CTX = re.compile(r"cortex|cortical|\bPFC\b|\bV1\b", re.I)


def call(v):
    if not isinstance(v, str):
        return None
    if HIP.search(v):
        return "hippocampus"
    if CTX.search(v):
        return "cortex"
    return None


rows = []
for sdir in sorted(glob.glob(os.path.join(pred, "predictions/scvi_rf/*"))):
    study = os.path.basename(sdir)
    meta = pd.read_csv(glob.glob(os.path.join(md, study, "*_sample_meta_std.tsv"))[0], sep="\t", dtype=str).set_index("sample_id")
    for q in sorted(os.listdir(os.path.join(sdir, "whole_cortex"))):
        sid = q.split("_")[1]
        r = {"study": study, "query": q, "sample_id": sid}
        calls = {}
        for c in ["region", "tissue", "BioSource"]:
            r[c] = meta.loc[sid, c] if sid in meta.index and c in meta.columns else None
            calls[c] = call(r[c])
        got = {v for v in calls.values() if v}
        r["query_region"] = got.pop() if len(got) == 1 else "unassignable"
        r["reason"] = ("" if r["query_region"] != "unassignable" else
                       "sample not in metadata" if sid not in meta.index else
                       "columns disagree" if len(got) > 1 else "no cortex or hippocampus term")
        r["columns_used"] = ",".join(c for c, v in calls.items() if v)
        rows.append(r)
d = pd.DataFrame(rows)
# decisions recorded in region_overrides.tsv replace the rule for the listed samples
ov = pd.read_csv(os.path.join(out, "region_overrides.tsv"), sep="	", dtype=str).set_index("sample_id")
d["override"] = d.sample_id.isin(ov.index)
d.loc[d.override, "query_region"] = d.loc[d.override, "sample_id"].map(ov.query_region)
d.loc[d.override, "reason"] = "override: " + d.loc[d.override, "sample_id"].map(ov.reason)
d.to_csv(os.path.join(out, "sample_region_assignment.tsv"), sep="\t", index=False)
d[d.query_region == "unassignable"].to_csv(os.path.join(out, "unassignable_samples.tsv"), sep="\t", index=False)
d.groupby(["study", "query_region"]).size().unstack(fill_value=0).to_csv(os.path.join(out, "sample_region_by_study.tsv"), sep="\t")
print(d.groupby(["study", "query_region"]).size().unstack(fill_value=0).to_string())
print(len(d), "samples;", d.study.nunique(), "studies")
