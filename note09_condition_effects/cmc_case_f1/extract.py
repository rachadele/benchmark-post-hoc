"""Collect the CMC per-cell predictions and F1 tables at the deployed setting (aggregated ref, 500, cutoff 0).
Paths are built from sample names; no directory is listed. Run `extract.py cells` and `extract.py sample` (independent). Per-type metrics are recomputed from cells in analyze.py."""
import hashlib, json, sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import pandas as pd
HERE = Path(__file__).resolve().parent
ROOT = Path("/space/grp/rschwartz/rschwartz")
SUM = ROOT/"evaluation_summary.nf/2024-07-01/homo_sapiens_three_classifier_cmc_only_relabel_2026-11-20/100/dataset_id/SCT/gap_false/aggregated_results/files"
PRED = Path("/cosmos/data/nextflow-eval-pipeline/results/relabel-author-markers-2026-11-20/merged_input/100/dataset_id/SCT/gap_false/ref_500/cutoff_0")
METHODS = ["scvi_rf", "scvi_knn", "seurat"]
def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()
def write_inputs(part, d): json.dump(d, open(HERE/f"inputs_{part}.json", "w"), indent=1)
def cells():
    f1p = ROOT/"benchmark-post-hoc/note09_condition_effects/condition_effects_all_configs/a_sample_f1.tsv"
    s = pd.read_csv(f1p, sep="\t"); s = s[s.study == "CMC"]
    assert len(s) == 300 and s["query"].nunique() == 100
    jobs = [(m, q) for m in METHODS for q in sorted(s["query"].unique())]
    def rd(j):
        m, q = j; k = q.replace(" ", "_")
        p = PRED/m/"CMC"/"whole_cortex"/k/"predicted_meta"/f"{k}_whole_cortex.predictions.0.0.tsv.gz"
        d = pd.read_csv(p, sep="\t", low_memory=False)   # raises if missing
        return d.assign(method=m, query=q), sha(p)
    with ThreadPoolExecutor(8) as ex: r = list(ex.map(rd, jobs))
    c = pd.concat([x[0] for x in r], ignore_index=True)
    for col in c.columns[c.dtypes == object]: c[col] = c[col].astype("string")
    c.to_parquet(HERE/"cells.parquet")
    inputs = {str(f1p): sha(f1p), f"{PRED} (300 CMC whole_cortex predictions.0.0.tsv.gz; sha256 of concatenated sha256s, method then query order)": hashlib.sha256("".join(x[1] for x in r).encode()).hexdigest()}
    write_inputs("cells", inputs); print(c.shape)
def sample():
    p = SUM/"sample_results.tsv.gz"
    o = pd.concat([x[(x.study == "CMC") & (x.reference == "whole cortex") & (x.subsample_ref == 500) & (x.cutoff == 0) & (x.key == "subclass")]
         for x in pd.read_csv(p, sep="\t", chunksize=500_000, low_memory=False)], ignore_index=True)
    for col in o.columns[o.dtypes == object]: o[col] = o[col].astype("string")
    o.to_parquet(HERE/"sample_eval.parquet"); write_inputs("sample", {str(p): sha(p)}); print(o.shape)
{"cells": cells, "sample": sample}[sys.argv[1]]()
