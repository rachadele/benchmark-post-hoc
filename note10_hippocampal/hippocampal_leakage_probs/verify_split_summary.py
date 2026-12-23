#!/usr/bin/env python3
"""Verify the split-taxonomy evaluation_summary.nf mouse rerun against this folder's independent numbers.

Checks:
  1. per-query macro F1 (all keys, cutoffs 0 and 0.5) vs compare_f1_per_query.tsv (split column, read directly
     from score_split by compare_f1.py)
  2. family-level label F1 of Cortical and Hippocampal glutamatergic (mean over queries) vs leakage_vs_f1.tsv
  3. query sets: new full run vs _matched run vs the old summary
  4. all eight cutoffs: per-query macro F1 change, split (_matched) minus old summary, by key x method x cutoff

Writes to this script's folder:
  verify_split_checks.tsv     check, n compared, n mismatched (|diff| > 1e-6), max |diff|
  verify_split_cutoffs.tsv    check 4 table
  manifest_verify_split.json
"""
import sys as _sys, pathlib as _pl; _sys.path.insert(0, str(_pl.Path(__file__).resolve().parents[2] / "lib"))
from bph_paths import WORKSPACE  # noqa: E402  (config/paths.env)
import hashlib
import json
import os
from datetime import datetime, timezone

import pandas as pd

ES = f"{WORKSPACE}/evaluation_summary.nf/2024-07-01"
TAIL = "100/dataset_id/SCT/gap_false/aggregated_results/files/label_results.tsv.gz"
NEW = f"{ES}/mus_musculus_split_taxonomy/{TAIL}"
MATCHED = f"{ES}/mus_musculus_split_taxonomy_matched/{TAIL}"
OLD = f"{WORKSPACE}/evaluation_summary_results_keep/mouse_census_map_fixes/label_results.tsv.gz"
OUTDIR = os.path.dirname(os.path.abspath(__file__))
CTX, HIP = "Cortical glutamatergic", "Hippocampal glutamatergic"
K = ["query", "reference", "method", "subsample_ref", "cutoff", "key"]
COLS = K + ["study", "label", "f1_score", "macro_f1"]
TOL = 1e-6


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def load(path):
    d = pd.read_csv(path, sep="\t", usecols=COLS)
    d["query"] = d["query"].str.replace(" ", "_", regex=False)
    d["reference"] = d["reference"].str.replace(" ", "_", regex=False)
    return d


def check(name, a, b, col_a, col_b, on):
    m = a.merge(b, on=on, how="outer", indicator=True)
    both = m[m["_merge"] == "both"]
    diff = (both[col_a] - both[col_b]).abs()
    return {"check": name, "n_compared": len(both), "n_only_summary": int((m["_merge"] == "left_only").sum()),
            "n_only_reference": int((m["_merge"] == "right_only").sum()), "n_mismatch": int((diff > TOL).sum()),
            "max_abs_diff": diff.max()}


def main():
    new, matched, old = load(NEW), load(MATCHED), load(OLD)
    res = []

    # 1. per-query macro F1 vs score_split read directly
    ref = pd.read_csv(f"{OUTDIR}/compare_f1_per_query.tsv", sep="\t")[K + ["split"]]
    for nm, d in (("new", new), ("matched", matched)):
        q = d[d.cutoff.isin([0, 0.5])].drop_duplicates(K)[K + ["macro_f1"]]
        res.append(check(f"1 macro F1 per query, {nm} vs score_split", q, ref, "macro_f1", "split", K))

    # 2. family label F1 for the two glutamatergic families vs leakage_vs_f1.tsv
    lv = pd.read_csv(f"{OUTDIR}/leakage_vs_f1.tsv", sep="\t").dropna(subset=["f1"])
    lv = lv.rename(columns={"truth_family": "label"})[["subsample_ref", "method", "study", "reference", "cutoff", "label", "f1"]]
    for nm, d in (("new", new), ("matched", matched)):
        f = d[(d.key == "family") & d.label.isin([CTX, HIP]) & d.cutoff.isin([0, 0.5])]
        f = f.groupby(["subsample_ref", "method", "study", "reference", "cutoff", "label"]).f1_score.mean().reset_index()
        res.append(check(f"2 glutamatergic family label F1, {nm} vs leakage_vs_f1", f, lv, "f1_score", "f1",
                         ["subsample_ref", "method", "study", "reference", "cutoff", "label"]))

    # 3. query sets
    qs = {nm: set(zip(d["study"], d["query"])) for nm, d in (("old", old), ("new", new), ("matched", matched))}
    for a, b in (("new", "old"), ("matched", "old"), ("new", "matched")):
        extra = sorted(q for s, q in qs[a] - qs[b])
        res.append({"check": f"3 queries in {a} not in {b}", "n_compared": len(qs[a]), "n_mismatch": len(qs[a] - qs[b]),
                    "detail": "; ".join(extra)})
        extra = sorted(q for s, q in qs[b] - qs[a])
        res.append({"check": f"3 queries in {b} not in {a}", "n_compared": len(qs[b]), "n_mismatch": len(qs[b] - qs[a]),
                    "detail": "; ".join(extra)})
    pd.DataFrame(res).to_csv(f"{OUTDIR}/verify_split_checks.tsv", sep="\t", index=False)

    # 4. all cutoffs: matched (split) minus old
    a = matched.drop_duplicates(K)[K + ["macro_f1"]]
    b = old.drop_duplicates(K)[K + ["macro_f1"]]
    m = a.merge(b, on=K, suffixes=("_split", "_old"))
    m["d"] = m.macro_f1_split - m.macro_f1_old
    c = m.groupby(["key", "method", "cutoff"]).agg(n=("d", "size"), old=("macro_f1_old", "mean"),
                                                    split=("macro_f1_split", "mean"), mean_diff=("d", "mean"),
                                                    min_diff=("d", "min"), max_diff=("d", "max")).reset_index()
    c.to_csv(f"{OUTDIR}/verify_split_cutoffs.tsv", sep="\t", index=False)

    outs = ["verify_split_checks.tsv", "verify_split_cutoffs.tsv"]
    ins = [NEW, MATCHED, OLD, f"{OUTDIR}/compare_f1_per_query.tsv", f"{OUTDIR}/leakage_vs_f1.tsv"]
    json.dump({"created": datetime.now(timezone.utc).isoformat(), "script": os.path.abspath(__file__),
               "data_version": "evaluation_summary.nf mus_musculus_split_taxonomy(_matched), annotation-benchmark c7422c6",
               "inputs_sha256": {p: sha(p) for p in ins}, "outputs": {f: sha(f"{OUTDIR}/{f}") for f in outs}},
              open(f"{OUTDIR}/manifest_verify_split.json", "w"), indent=1)


if __name__ == "__main__":
    main()
