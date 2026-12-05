#!/usr/bin/env python3
"""Study x configuration subclass F1 table for the Figure 3 / S3 merge drafts.

Reads label_results.tsv.gz of the two current evaluation_summary.nf runs (human
homo_sapiens_three_classifier_cmc_only, mouse mus_musculus_split_taxonomy), keeps the
subclass key and labels with support > 0 in the sample, drops NaN F1 (label absent from
the reference), and averages F1 over the query samples of each study for every
cell type x study x classifier x reference x reference size x threshold.

Output: study_config_f1.tsv.gz (one row per cell), prep_manifest.json.
Run in tmux (reads ~300 MB gzipped TSV):
  /home/rschwartz/anaconda3/envs/scanpyenv/bin/python prep.py
"""
import sys as _sys, pathlib as _pl; _sys.path.insert(0, str(_pl.Path(__file__).resolve().parents[1] / "lib"))
from bph_paths import WORKSPACE  # noqa: E402  (config/paths.env)
import datetime as dt
import hashlib
import json
import os

import pandas as pd
import pyarrow.compute as pc
import pyarrow.csv as pcsv

ESN = f"{WORKSPACE}/evaluation_summary.nf"
RUNS = {"Human": f"{ESN}/2024-07-01/homo_sapiens_three_classifier_cmc_only_relabel_2026-11-20/100/dataset_id/SCT/gap_false",
        "Mouse": f"{ESN}/2024-07-01/mus_musculus_split_taxonomy/100/dataset_id/SCT/gap_false"}
COLS = ["query", "study", "reference", "label", "f1_score", "support", "key", "cutoff",
        "method", "subsample_ref"]
HERE = os.path.dirname(os.path.abspath(__file__))


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    out, inputs = [], {}
    for org, run in RUNS.items():
        path = f"{run}/aggregated_results/files/label_results.tsv.gz"
        inputs[path] = {"sha256": sha256(path),
                        "mtime": dt.datetime.fromtimestamp(os.path.getmtime(path)).isoformat()}
        t = pcsv.read_csv(path, parse_options=pcsv.ParseOptions(delimiter="\t"),
                          convert_options=pcsv.ConvertOptions(include_columns=COLS))
        t = t.filter(pc.and_(pc.equal(t["key"], "subclass"), pc.greater(t["support"], 0)))
        x = t.to_pandas().dropna(subset=["f1_score"])
        x["study"] = x["study"].str.split().str[0]
        g = (x.groupby(["study", "label", "method", "reference", "subsample_ref", "cutoff"])
             .agg(f1=("f1_score", "mean"), n_query=("query", "nunique")).reset_index())
        g.insert(0, "organism", org)
        out.append(g)
        print(org, len(x), "label rows ->", len(g), "study x config cells", flush=True)
    res = pd.concat(out)
    dest = os.path.join(HERE, "study_config_f1.tsv.gz")
    res.to_csv(dest, sep="\t", index=False, float_format="%.5g")
    json.dump({"script": "celltype_study_variance_drafts/prep.py", "data_version": "census 2024-07-01",
               "run_at": dt.datetime.now().astimezone().isoformat(timespec="seconds"),
               "inputs": inputs, "outputs": {dest: sha256(dest)}},
              open(os.path.join(HERE, "prep_manifest.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
