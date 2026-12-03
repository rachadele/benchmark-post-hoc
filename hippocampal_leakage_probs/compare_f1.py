#!/usr/bin/env python3
"""Mouse macro F1: current manuscript summary vs. the 2026-10-28 rerun, without and with the split taxonomy.

Three sources, per query (sample) x reference x method x reference size x cutoff x key (subclass, class, family,
global):
  old      evaluation_summary.nf mouse_census_map_fixes label_results.tsv.gz (the summary the manuscript uses)
  nosplit  annotation-benchmark-mm-probs-2026-10-28 score_nosplit (new predictions, current hierarchy)
  split    same predictions, score_split (Cortical vs Hippocampal glutamatergic families)
Only rows present in all three are compared (cutoffs 0 and 0.5; the rerun scored no others).

Writes to this script's folder:
  compare_f1_per_query.tsv   matched per-query macro F1 from the three sources
  compare_f1_summary.tsv     mean macro F1 and mean differences by key x method x reference size x cutoff
  manifest_compare_f1.json
"""
import sys as _sys, pathlib as _pl; _sys.path.insert(0, str(_pl.Path(__file__).resolve().parents[1] / "lib"))
from bph_paths import NF_RESULTS, WORKSPACE  # noqa: E402  (config/paths.env)
import glob
import hashlib
import json
import os
from datetime import datetime, timezone

import pandas as pd

OLD = f"{WORKSPACE}/evaluation_summary_results_keep/mouse_census_map_fixes/label_results.tsv.gz"
NEW = f"{NF_RESULTS}/annotation-benchmark-mm-probs-2026-10-28"
OUTDIR = os.path.dirname(os.path.abspath(__file__))
SIZES, CUTOFFS = (50, 100, 500), (0, 0.5)
K = ["query", "reference", "method", "subsample_ref", "cutoff", "key"]


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def norm(s):
    return s.str.replace(" ", "_", regex=False)


def main():
    inputs = {OLD: sha(OLD)}
    old = pd.read_csv(OLD, sep="\t", usecols=K + ["study", "macro_f1"])
    old = old[old.cutoff.isin(CUTOFFS) & old.subsample_ref.isin(SIZES)].drop_duplicates(K)
    old["source"] = "old"
    rows = [old]
    for tax in ("nosplit", "split"):
        for n in SIZES:
            for c in CUTOFFS:
                for f in sorted(glob.glob(f"{NEW}/score_{tax}/ref_{n}/cutoff_{c:g}/*/*/*/*/label_transfer_metrics/*summary.scores.tsv.gz")):
                    inputs[f] = sha(f)
                    s = pd.read_csv(f, sep="\t", usecols=lambda x: x in K + ["study", "macro_f1"])
                    rows.append(s.drop_duplicates("key").assign(method=f.split("/")[-6], subsample_ref=n, cutoff=c,
                                                                 source=tax))
    d = pd.concat(rows, ignore_index=True)
    d["query"], d["reference"] = norm(d["query"]), norm(d["reference"])
    w = d.pivot_table(index=K + ["study"], columns="source", values="macro_f1").dropna().reset_index()
    w["split_minus_old"] = w["split"] - w["old"]
    w["nosplit_minus_old"] = w["nosplit"] - w["old"]
    w["split_minus_nosplit"] = w["split"] - w["nosplit"]
    w.to_csv(f"{OUTDIR}/compare_f1_per_query.tsv", sep="\t", index=False)
    cols = ["old", "nosplit", "split", "nosplit_minus_old", "split_minus_nosplit", "split_minus_old"]
    s = w.groupby(["key", "method", "subsample_ref", "cutoff"])[cols].mean().reset_index()
    s["n_queries"] = w.groupby(["key", "method", "subsample_ref", "cutoff"]).size().values
    s.to_csv(f"{OUTDIR}/compare_f1_summary.tsv", sep="\t", index=False)
    outs = ["compare_f1_per_query.tsv", "compare_f1_summary.tsv"]
    json.dump({"created": datetime.now(timezone.utc).isoformat(), "script": os.path.abspath(__file__),
               "data_version": "old: evaluation_summary.nf mouse_census_map_fixes (2026-09-25); new: "
                               "annotation-benchmark-mm-probs-2026-10-28 score_nosplit and score_split",
               "outputs": {f: sha(f"{OUTDIR}/{f}") for f in outs}, "n_inputs": len(inputs), "inputs_sha256": inputs},
              open(f"{OUTDIR}/manifest_compare_f1.json", "w"), indent=1)


if __name__ == "__main__":
    main()
