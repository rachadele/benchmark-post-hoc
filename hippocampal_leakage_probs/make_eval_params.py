#!/usr/bin/env python3
"""Write the per-cutoff params.yaml that evaluation_summary.nf ADD_PARAMS needs into a score/ output dir.

annotation-benchmark score/ writes one score_params.yaml per ref_<N>; evaluation_summary.nf expects
ref_<N>/cutoff_<c>/params.yaml with the old single-pipeline keys. We copy the stage 1 params.yaml
(predict/ref_<N>/params.yaml), drop the provenance keys the old file lacked (git_branch, git_commit,
started, seed; they stay in predict params.yaml and score_params.yaml), and set cutoff, use_gap,
relabel_r and outdir. Key order follows the old file so ADD_PARAMS columns match the old summary.

Usage: make_eval_params.py --predict_dir <predict>/ref_N --score_dir <score>/ref_N
"""
import argparse
import glob
import os

import yaml

OLD_ORDER = ["organism", "census_version", "ref_keys", "subsample_ref", "subsample_query", "relabel_r",
             "relabel_q", "cutoff", "remove_unknown", "queries_adata", "batch_keys", "ref_split",
             "ref_collections", "integration_method", "dims", "max_features", "k_anchor", "k_score",
             "k_weight", "outdir", "normalization_method", "subset_type", "batch_correct", "nmads", "use_gap"]

p = argparse.ArgumentParser()
p.add_argument("--predict_dir", required=True)
p.add_argument("--score_dir", required=True)
a = p.parse_args()
pred = yaml.safe_load(open(os.path.join(a.predict_dir, "params.yaml")))
score = yaml.safe_load(open(os.path.join(a.score_dir, "score_params.yaml")))
dirs = sorted(glob.glob(os.path.join(a.score_dir, "cutoff_*")))
assert dirs, f"no cutoff dirs in {a.score_dir}"
for d in dirs:
    c = float(os.path.basename(d).split("_", 1)[1])
    vals = dict(pred, cutoff=int(c) if c == int(c) else c, use_gap=score["use_gap"],
                relabel_r=score["relabel_r"], outdir=d)
    out = {k: vals[k] for k in OLD_ORDER}
    with open(os.path.join(d, "params.yaml"), "w") as f:
        yaml.safe_dump(out, f, sort_keys=False, default_flow_style=None, width=1000)
    print("wrote", os.path.join(d, "params.yaml"))
