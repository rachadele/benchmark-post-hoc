#!/usr/bin/env python
"""Spearman correlation of per-label F1 with cell counts at the deployed configuration (sc-manuscript Results, cell type section).

Run: PYTHONNOUSERSITE=1 /home/rschwartz/anaconda3/envs/scanpyenv/bin/python f1_vs_support.py
Inputs: label_results.tsv.gz of the paper runs (human homo_sapiens_three_classifier_cmc_only, mouse mus_musculus_split_taxonomy).
Rows: subclass key, cutoff 0, aggregated reference ("whole cortex"), support > 0 and ref_support > 0 (labels the reference lacks have
no F1). One point per query sample x label. For every classifier, at 500 reference cells per type (deployed) and, as a check, at 100
and pooled over 50/100/500: Spearman rho of F1 with support (author-labelled cells of the type in the sample) and with ref_support
(reference cells of the type). Writes f1_vs_support_spearman.tsv, f1_vs_support_points.tsv.gz (the 500-cell points that
fig_f1_vs_support.py draws as sc-manuscript Figure S3C) and manifest.json here.
"""
import sys as _sys, pathlib as _pl; _sys.path.insert(0, str(_pl.Path(__file__).resolve().parents[1] / "lib"))
from bph_paths import WORKSPACE  # noqa: E402  (config/paths.env)
import datetime, hashlib, json, os, subprocess
import pandas as pd
from scipy.stats import spearmanr

HERE = os.path.dirname(os.path.abspath(__file__))
ESN = f"{WORKSPACE}/evaluation_summary.nf/2024-07-01"
RUNS = {"homo_sapiens": f"{ESN}/homo_sapiens_three_classifier_cmc_only_relabel_2026-11-20/100/dataset_id/SCT/gap_false/aggregated_results/files/label_results.tsv.gz",
        "mus_musculus": f"{ESN}/mus_musculus_split_taxonomy/100/dataset_id/SCT/gap_false/aggregated_results/files/label_results.tsv.gz"}
COLS = ["query", "study", "reference", "label", "f1_score", "support", "ref_support", "key", "cutoff", "method", "subsample_ref"]


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()


rows, pts = [], []
for org, f in RUNS.items():
    d = pd.read_csv(f, sep="\t", usecols=COLS)
    d = d[(d.key == "subclass") & (d.cutoff == 0) & (d.reference == "whole cortex") & (d.support > 0) & (d.ref_support > 0)].dropna(subset=["f1_score"])
    pts.append(d[d.subsample_ref == 500].assign(organism=org)[["organism", "method", "study", "query", "label", "support", "ref_support", "f1_score"]])
    for m, g in d.groupby("method"):
        for sub, gg in [("500", g[g.subsample_ref == 500]), ("100", g[g.subsample_ref == 100]), ("all", g)]:
            for pred in ["support", "ref_support"]:
                r, p = spearmanr(gg[pred], gg.f1_score)
                rows.append(dict(organism=org, method=m, subsample_ref=sub, predictor=pred, n_points=len(gg),
                                 n_values=gg[pred].nunique(), rho=round(r, 4), p=p))
out = pd.DataFrame(rows)
out.to_csv(f"{HERE}/f1_vs_support_spearman.tsv", sep="\t", index=False)
pd.concat(pts).to_csv(f"{HERE}/f1_vs_support_points.tsv.gz", sep="\t", index=False, compression="gzip")
git = subprocess.run(["git", "-C", HERE, "rev-parse", "--short=12", "HEAD"], capture_output=True, text=True).stdout.strip()
json.dump({"script": "f1_vs_support/f1_vs_support.py", "git_commit": git, "data_version": "census 2024-07-01",
           "run_at": datetime.datetime.now().astimezone().isoformat(timespec="seconds"),
           "inputs": {f: {"sha256": sha(f), "mtime": datetime.datetime.fromtimestamp(os.path.getmtime(f)).isoformat()} for f in RUNS.values()},
           "outputs": {o: sha(f"{HERE}/{o}") for o in ("f1_vs_support_spearman.tsv", "f1_vs_support_points.tsv.gz")}},
          open(f"{HERE}/manifest.json", "w"), indent=1)
print(out.to_string())
