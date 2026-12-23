#!/usr/bin/env python3
"""Per-cell top labels for Figure S5: which hippocampal subclass each cell was called, by author cell type and sample.

Scope as in Supplementary Note 7: all mouse studies except GSE185454 and GSE247339.1 (hippocampal formation) and
GSE214244.1 (entorhinal cortex); whole_cortex reference; 100 reference cells per type; cutoff 0 (argmax of
probs.tsv.gz at full subclass resolution); author_unlabeled cells dropped.

Writes to --out_dir (default this script's folder; --ref_size sets the reference cells per type, default 100):
  s5_calls.tsv          per cell x method: study, sample_id, cell_id, author subclass, predicted subclass, top
                        probability, hippocampal
  manifest_s5_calls.json
"""
import sys as _sys, pathlib as _pl; _sys.path.insert(0, str(_pl.Path(__file__).resolve().parents[2] / "lib"))
from bph_paths import NF_RESULTS, WORKSPACE  # noqa: E402  (config/paths.env)
import glob
import hashlib
import json
import os
from datetime import datetime, timezone

import pandas as pd

ROOT = f"{NF_RESULTS}/annotation-benchmark-mm-probs-2026-10-28"
MAP = f"{WORKSPACE}/annotation-benchmark/meta/census_map_mouse_author.tsv"
OUTDIR = os.path.dirname(os.path.abspath(__file__))
EXCLUDE = {"GSE185454", "GSE247339.1", "GSE214244.1"}
REF = "whole_cortex"


def parse_args():
    import argparse
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ref_size", default="100", help="reference cells per type (predict/ref_<n>); default 100")
    ap.add_argument("--out_dir", default=OUTDIR, help="output folder; default this script's folder")
    return ap.parse_args()


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def main():
    args = parse_args()
    R, OUT = args.ref_size, args.out_dir
    os.makedirs(OUT, exist_ok=True)
    m = pd.read_csv(MAP, sep="\t")
    hippo_sub = set(m.loc[m["class"] == "Hippocampal neuron", "subclass"])
    inputs = {MAP: sha(MAP)}
    rows = []
    for probs in sorted(glob.glob(f"{ROOT}/predict/ref_{R}/predictions/*/*/{REF}/*/probs.tsv.gz")):
        method, study, _, q = probs.split("/")[-5:-1]
        if study in EXCLUDE:
            continue
        truth_path = f"{ROOT}/predict_split/ref_{R}/predictions/{method}/{study}/{REF}/{q}/{q}.obs.relabel.tsv"
        t = pd.read_csv(truth_path, sep="\t", usecols=["sample_id", "cell_id", "cell_type", "subclass"], low_memory=False)
        p = pd.read_csv(probs, sep="\t")
        assert len(p) == len(t), probs
        inputs[probs], inputs[truth_path] = sha(probs), sha(truth_path)
        t["pred"] = p.columns.values[p.values.argmax(axis=1)]
        t["top_prob"] = p.values.max(axis=1)
        rows.append(t.assign(study=study, method=method))
    d = pd.concat(rows, ignore_index=True)
    d = d[d["cell_type"] != "author_unlabeled"]
    d["hippocampal"] = d["pred"].isin(hippo_sub)
    d = d.rename(columns={"subclass": "author_subclass", "pred": "predicted_subclass"})
    d[["study", "method", "sample_id", "cell_id", "author_subclass", "predicted_subclass", "top_prob", "hippocampal"]].to_csv(
        f"{OUT}/s5_calls.tsv", sep="\t", index=False)
    json.dump({"created": datetime.now(timezone.utc).isoformat(), "script": os.path.abspath(__file__),
               "data_version": f"annotation-benchmark-mm-probs-2026-10-28 predict ref_{R} whole_cortex (main 7f62bc6)",
               "outputs": {"s5_calls.tsv": sha(f"{OUT}/s5_calls.tsv")}, "n_inputs": len(inputs),
               "inputs_sha256": inputs}, open(f"{OUT}/manifest_s5_calls.json", "w"), indent=1)


if __name__ == "__main__":
    main()
