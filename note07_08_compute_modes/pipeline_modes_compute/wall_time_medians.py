#!/usr/bin/env python
"""Median wall time per run by classifier and mode (data behind Figure S8D).

Reads fig_compute_values.tsv (written by fig_compute.py: finished ref_50/100/500
runs, queue-capped runs excluded). Medians are over runs, no weighting.
Writes wall_time_medians.tsv (scope = ref_100 or all_sizes) with input sha256.
Rerun: python wall_time_medians.py
"""
import hashlib, os, datetime
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
src = os.path.join(HERE, "fig_compute_values.tsv")
sha = hashlib.sha256(open(src, "rb").read()).hexdigest()
s = pd.read_csv(src, sep="\t")
out = []
for scope, d in [("ref_100", s[s.ref_n == 100]), ("all_sizes", s)]:
    g = d.groupby(["classifier", "mode"]).wall_h.agg(["median", "count"]).reset_index()
    g.insert(0, "scope", scope)
    out.append(g)
r = pd.concat(out).rename(columns={"median": "median_wall_h", "count": "n_runs"})
r["median_wall_min"] = (r.median_wall_h * 60).round(1)
r["input"] = "fig_compute_values.tsv"
r["input_sha256"] = sha
r["generated"] = datetime.datetime.now().astimezone().isoformat(timespec="seconds")
r.to_csv(os.path.join(HERE, "wall_time_medians.tsv"), sep="\t", index=False)
print(r.drop(columns=["input", "input_sha256", "generated"]).to_string(index=False))
print("input sha256", sha)
