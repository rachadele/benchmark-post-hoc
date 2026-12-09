#!/usr/bin/env python
"""Labeled-cell subclass macro F1, precision and recall per study, classifier and threshold, from the rebuilt label metrics.

Run: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python bin/metrics_by_threshold.py --organism <org> [--rebuilt <rebuilt_cutoffs dir>]
Reads rebuilt_label_metrics.tsv.gz (per-label F1, precision and recall per query, reference and cutoff; written by
nextflow_eval_pipeline/scripts/rebuild_cutoff_metrics.py; rebuilt_dir defaults to results/<organism>/cutoff_tradeoff/manifest.json).
Per query, the macro average is the mean over labels with a value (labels absent from the reference or the query are NaN
there, and sklearn's macro average with zero_division=nan skips undefined values the same way). The recomputed macro F1
is checked against macro_f1 in rebuilt_metrics.tsv. Values are then averaged over the queries of each study. Writes
metrics_by_threshold.tsv (organism, method, study, cutoff, n_queries, macro_f1, macro_precision, macro_recall),
metrics_by_threshold_check.tsv and manifest.json to --outdir.
"""
import argparse, datetime, hashlib, json, os, subprocess
import numpy as np, pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--organism", required=True)
ap.add_argument("--rebuilt", default=None)
ap.add_argument("--outdir", default=None)
a = ap.parse_args()
a.rebuilt = a.rebuilt or json.load(open(f"{ROOT}/results/{a.organism}/cutoff_tradeoff/manifest.json"))["data_version"]["rebuilt_dir"]
a.outdir = a.outdir or f"{ROOT}/results/{a.organism}/metrics_by_threshold"
os.makedirs(a.outdir, exist_ok=True)


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()


lp, mp = f"{a.rebuilt}/rebuilt_label_metrics.tsv.gz", f"{a.rebuilt}/rebuilt_metrics.tsv"
K = ["method", "study", "reference", "query", "cutoff"]
lab = pd.read_csv(lp, sep="\t", usecols=K + ["key", "f1_score", "precision", "recall"])
lab = lab[lab.key == "subclass"]
q = lab.groupby(K)[["f1_score", "precision", "recall"]].mean().reset_index()  # mean skips NaN
met = pd.read_csv(mp, sep="\t", usecols=K + ["key", "macro_f1"])
met = met[met.key == "subclass"].drop(columns="key")
chk = met.merge(q, on=K, how="outer", indicator=True)
both = chk[chk._merge == "both"]
diff = (both.macro_f1 - both.f1_score).abs()
check = pd.DataFrame([{"rows_both": len(both), "rows_metrics_only": int((chk._merge == "left_only").sum()),
                       "rows_labels_only": int((chk._merge == "right_only").sum()),
                       "nan_mismatch": int((both.macro_f1.isna() != both.f1_score.isna()).sum()), "max_abs_diff_f1": diff.max()}])
check.to_csv(f"{a.outdir}/metrics_by_threshold_check.tsv", sep="\t", index=False)
assert check.max_abs_diff_f1.iloc[0] < 1e-9 and check.nan_mismatch.iloc[0] == 0, check.to_string()

s = q.groupby(["method", "study", "cutoff"]).agg(n_queries=("query", "size"), macro_f1=("f1_score", "mean"),
                                                 macro_precision=("precision", "mean"), macro_recall=("recall", "mean")).reset_index()
s.insert(0, "organism", a.organism)
s.to_csv(f"{a.outdir}/metrics_by_threshold.tsv", sep="\t", index=False)

git = lambda *x: subprocess.run(["git", "-C", ROOT, *x], capture_output=True, text=True).stdout.strip()
json.dump({"timestamp": datetime.datetime.now().isoformat(timespec="seconds"), "git_commit": git("rev-parse", "HEAD"),
           "script_uncommitted_changes": bool(git("status", "--porcelain", "--", os.path.abspath(__file__))),
           "data_version": {"organism": a.organism, "rebuilt_dir": a.rebuilt, "rebuilt_manifest_sha256": sha(f"{a.rebuilt}/manifest.json")},
           "inputs": {lp: sha(lp), mp: sha(mp)}}, open(f"{a.outdir}/manifest.json", "w"), indent=1)
print(check.to_string())
