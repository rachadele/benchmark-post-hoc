#!/usr/bin/env python3
"""Fraction of cells labelled unknown per author cell type, classifier and threshold.

Reads the cutoff-0 prediction files listed in evaluation_summary.nf's
unknown_fraction_counts.tsv.gz (one per sample x reference x reference size x classifier,
already restricted to the sample x reference pairs of the paper's label_results.tsv.gz).
A cell is labelled unknown at threshold t > 0 when its top subclass score (`confidence`)
is <= t, as in plot_unknown_fraction_cutoff.py. Cells: author subclass label not empty and
not "unknown". For each file and author subclass we count cells and unknown cells at the
eight benchmark thresholds.

Output: unknown_by_celltype_counts.tsv.gz, unknown_extract_manifest.json.
Run in tmux (~92,000 small gzipped TSVs, thread pool):
  PYTHONNOUSERSITE=1 /home/rschwartz/anaconda3/envs/scanpyenv/bin/python extract_unknown.py
"""
import concurrent.futures as cf
import datetime as dt
import gzip
import hashlib
import io
import json
import os

import numpy as np
import pandas as pd
import pyarrow.csv as pcsv

HERE = os.path.dirname(os.path.abspath(__file__))
# evaluation_summary.nf's list with the three relabelled human studies swapped to the relabel rescore
# files (build_unknown_list.py; was combined_orgs/split_taxonomy/unknown_fraction/unknown_fraction_counts.tsv.gz)
SRC = os.path.join(HERE, "unknown_fraction_counts_relabel.tsv.gz")
BENCH = [0.0, 0.05, 0.1, 0.15, 0.2, 0.25, 0.5, 0.75]


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def count(rec):
    raw = open(rec["path"], "rb").read()
    t = pcsv.read_csv(io.BytesIO(gzip.decompress(raw)),
                      parse_options=pcsv.ParseOptions(delimiter="\t"),
                      convert_options=pcsv.ConvertOptions(
                          include_columns=["subclass", "confidence"],
                          column_types={"subclass": "string"})).to_pandas()
    lab = t["subclass"].fillna("")
    t = t[(lab != "") & (lab.str.lower() != "unknown")]
    out = []
    for label, g in t.groupby("subclass"):
        c = g["confidence"].to_numpy(float)
        r = dict(rec, label=label, n_cells=len(c))
        for th in BENCH:
            r[f"u{th:g}"] = int((c <= th).sum()) if th > 0 else 0
        out.append(r)
    return out, hashlib.sha256(raw).hexdigest(), rec["sha256"]


def main():
    src = pd.read_csv(SRC, sep="\t", usecols=["organism", "method", "subsample_ref", "study",
                                               "reference", "query", "path", "sha256"])
    recs = src.to_dict("records")
    rows, mismatch = [], 0
    with cf.ThreadPoolExecutor(32) as ex:
        for i, (out, h, h0) in enumerate(ex.map(count, recs)):
            for r in out:
                r.pop("path"); r.pop("sha256")
            rows.extend(out)
            mismatch += h != h0
            if i % 10000 == 0:
                print(f"{i}/{len(recs)}", flush=True)
    df = pd.DataFrame(rows)
    dest = os.path.join(HERE, "unknown_by_celltype_counts.tsv.gz")
    df.to_csv(dest, sep="\t", index=False)
    json.dump({"script": "celltype_study_variance/extract_unknown.py", "data_version": "census 2024-07-01",
               "run_at": dt.datetime.now().astimezone().isoformat(timespec="seconds"),
               "inputs": {SRC: sha256(SRC)}, "n_files": len(recs),
               "files_changed_since_unknown_fraction_extract": int(mismatch),
               "outputs": {dest: sha256(dest)}},
              open(os.path.join(HERE, "unknown_extract_manifest.json"), "w"), indent=1)
    print("done; files whose sha256 changed since the source extract:", mismatch)


if __name__ == "__main__":
    main()
