#!/usr/bin/env python3
"""Per-sample author x predicted subclass counts, mouse, scVI RF, 500 reference cells per type, threshold 0.

Copy of ../merge_rule/build_counts.py with the organism set to Mouse. One read of each prediction file listed in the
relabel file manifest (relabel_rescore_2026-11-20/regenerated/fig3_figS3/unknown_fraction_counts_relabel.tsv.gz),
whose mouse rows point at annotation-benchmark-mm-probs-2026-10-28/score_split_allcutoffs: 4 references x 68
samples, seven studies. Each file's sha256 is checked against the manifest. No directory is listed or globbed.
Writes counts_mouse_scvi_rf_500.tsv.gz (study, query, reference, author_subclass, author_class, predicted_subclass,
predicted_class, n) and counts_manifest.json.
Run (8 threads): /home/rschwartz/anaconda3/envs/scanpyenv/bin/python -I build_counts.py
"""
import concurrent.futures as cf
import datetime as dt
import hashlib
import io
import json
import os

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
FILELIST = ("/space/grp/rschwartz/rschwartz/benchmark-tracking/relabel_rescore_2026-11-20/regenerated/fig3_figS3/"
            "unknown_fraction_counts_relabel.tsv.gz")
USE = ["subclass", "class", "predicted_subclass", "predicted_class"]
OUT = f"{HERE}/counts_mouse_scvi_rf_500.tsv.gz"


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


def one(r):
    raw = open(r["path"], "rb").read()
    ok = hashlib.sha256(raw).hexdigest() == r["sha256"]
    d = pd.read_csv(io.BytesIO(raw), compression="gzip", sep="\t", usecols=USE, dtype=str).fillna("NA")
    c = d.groupby(USE).size().rename("n").reset_index()
    c.columns = ["author_subclass", "author_class", "predicted_subclass", "predicted_class", "n"]
    return c.assign(study=r["study"], query=r["query"], reference=r["reference"]), ok, len(d)


def main():
    t0 = dt.datetime.now().astimezone().isoformat(timespec="seconds")
    fl = pd.read_csv(FILELIST, sep="\t", usecols=["organism", "method", "subsample_ref", "study", "reference",
                                                  "query", "path", "sha256", "n_cells"])
    fl = fl[(fl.organism == "Mouse") & (fl.method == "scvi_rf") & (fl.subsample_ref == 500)]
    assert len(fl) == 4 * 68, len(fl)
    with cf.ThreadPoolExecutor(8) as ex:
        res = list(ex.map(one, fl.to_dict("records")))
    assert all(r[1] for r in res), "sha256 mismatch against manifest"
    assert [r[2] for r in res] == fl.n_cells.tolist(), "cell count mismatch against manifest"
    out = pd.concat([r[0] for r in res], ignore_index=True)
    out = out[["study", "query", "reference", "author_subclass", "author_class", "predicted_subclass",
               "predicted_class", "n"]]
    out.to_csv(OUT, sep="\t", index=False, compression="gzip")
    json.dump({"script": os.path.abspath(__file__), "script_sha256": sha(os.path.abspath(__file__)),
               "data_version": "census 2024-07-01; mouse; scvi_rf; ref_500; cutoff 0; "
                               "annotation-benchmark-mm-probs-2026-10-28 score_split_allcutoffs (split taxonomy)",
               "started": t0, "finished": dt.datetime.now().astimezone().isoformat(timespec="seconds"),
               "inputs_sha256": {FILELIST: sha(FILELIST)},
               "n_files": len(fl), "n_files_sha_ok": int(sum(r[1] for r in res)),
               "n_cells": int(fl.n_cells.sum()),
               "outputs_sha256": {OUT: sha(OUT)}},
              open(f"{HERE}/counts_manifest.json", "w"), indent=1)


if __name__ == "__main__":
    main()
