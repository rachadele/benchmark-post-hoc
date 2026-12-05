#!/usr/bin/env python3
"""Predicted subclass of mouse author-labelled microglia with each reference (sc-manuscript Figure S5B, bottom block).

For every (method, study, reference, query) of mus_musculus_split_taxonomy (ref_100, cutoff 0, subclass) whose author
labels include Microglia, read the per-cell predictions (as absent_type_destinations.py) and count the predicted subclass
of the author microglia. The per-cell counts must reproduce the F1 table's support. Also records which references
contain Microglia and Macrophage (ref_support > 0). Writes microglia_by_reference.tsv
(method, reference, predicted_label, n_cells, n_type, pct, ref_has_microglia, ref_has_macrophage) and
manifest_microglia.json.
Run: PYTHONNOUSERSITE=1 /home/rschwartz/anaconda3/envs/scanpyenv/bin/python microglia_destinations.py
"""
import sys as _sys, pathlib as _pl; _sys.path.insert(0, str(_pl.Path(__file__).resolve().parents[1] / "lib"))
from bph_paths import NF_RESULTS, WORKSPACE  # noqa: E402  (config/paths.env)
import hashlib, json, sys
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
SUMMARY = Path(f"{WORKSPACE}/evaluation_summary.nf/2024-07-01/mus_musculus_split_taxonomy/100/"
               "dataset_id/SCT/gap_false")
PRED = Path(f"{NF_RESULTS}/annotation-benchmark-mm-probs-2026-10-28/"
            "score_split_allcutoffs/ref_100/cutoff_0")
DATA_VERSION = ("census 2024-07-01; ref_100, cutoff 0, subclass; mus_musculus_split_taxonomy (predictions "
                "annotation-benchmark-mm-probs-2026-10-28/score_split_allcutoffs)")


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def read_pred(job):
    path, tag = job
    x = pd.read_csv(path, sep="\t", usecols=["subclass", "predicted_subclass"])
    return x[x.subclass == "Microglia"].assign(**tag)


def main():
    sr = SUMMARY / "aggregated_results/files/sample_results.tsv.gz"
    f1 = SUMMARY / "params_added/ref_100_cutoff_0_f1_results.tsv.gz"
    acr = pd.read_csv(sr, sep="\t", usecols=["study", "reference", "reference_acronym"]).drop_duplicates()
    acronym = dict(zip(acr.reference.str.replace(" ", "_"), acr.reference_acronym))
    d = pd.read_csv(f1, sep="\t", usecols=["study", "query", "reference", "label", "support", "ref_support",
                                            "method", "key", "cutoff"])
    d = d[(d.key == "subclass") & (d.cutoff == 0) & d.study.isin(set(acr.study))]
    d["reference"] = d.reference.str.replace(" ", "_")
    has = (d[d.label.isin(["Microglia", "Macrophage"])].groupby(["reference", "label"]).ref_support.max()
           .unstack(fill_value=0) > 0)
    mg = d[(d.label == "Microglia") & (d.support > 0)]
    jobs = []
    for (meth, study, ref, q), _ in mg.groupby(["method", "study", "reference", "query"]):
        hits = list((PRED / meth / study / ref / q / "predicted_meta").glob(f"{q}_{ref}.predictions.0.0.tsv.gz"))
        assert len(hits) == 1, (meth, study, ref, q)
        jobs.append((hits[0], dict(method=meth, study=study, reference=ref, query=q)))
    with ThreadPoolExecutor(8) as ex:
        cells = pd.concat(ex.map(read_pred, jobs), ignore_index=True)
    n = cells.groupby(["method", "study", "reference", "query"]).size()
    s = mg.set_index(["method", "study", "reference", "query"]).support
    assert (n.reindex(s.index).fillna(0).astype(int) == s.astype(int)).all(), "author labels do not match F1 support"
    t = (cells.groupby(["method", "reference", "predicted_subclass"]).size().rename("n_cells").reset_index()
         .rename(columns={"predicted_subclass": "predicted_label"}))
    t["n_type"] = t.groupby(["method", "reference"]).n_cells.transform("sum")
    t["pct"] = 100 * t.n_cells / t.n_type
    t["ref_has_microglia"] = t.reference.map(has["Microglia"])
    t["ref_has_macrophage"] = t.reference.map(has["Macrophage"])
    t["reference"] = t.reference.map(acronym)
    t.sort_values(["reference", "method", "pct"], ascending=[True, True, False]).to_csv(
        HERE / "microglia_by_reference.tsv", sep="\t", index=False, float_format="%.4g")
    h = hashlib.sha256()
    for path, _ in sorted(jobs, key=lambda j: str(j[0])):
        h.update(sha256(path).encode())
    me = Path(__file__).resolve()
    json.dump({"script": str(me), "script_sha256": sha256(me), "data_version": DATA_VERSION,
               "timestamp": datetime.now().astimezone().isoformat(timespec="seconds"),
               "inputs_sha256": {str(sr): sha256(sr), str(f1): sha256(f1),
                                 f"{PRED} ({len(jobs)} predictions.0.0.tsv.gz files; sha256 of their sha256s)": h.hexdigest()},
               "output": str(HERE / "microglia_by_reference.tsv"),
               "output_sha256": sha256(HERE / "microglia_by_reference.tsv")},
              open(HERE / "manifest_microglia.json", "w"), indent=1)
    print(len(jobs), "prediction files,", len(cells), "author microglia cell calls", file=sys.stderr)


if __name__ == "__main__":
    main()
