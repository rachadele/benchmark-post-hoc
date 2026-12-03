#!/usr/bin/env python3
"""Recheck Supplementary Note 7 / Figure S5 (hippocampal labels in non-hippocampal mouse tissue).

Note 7 counted hippocampal predictions in the census-map-fixes run (ref_100, cutoff 0), whose predicted_meta
collapse predictions to the author label level, so a CA3 call on an author "Glutamatergic" cell reads
"Glutamatergic". Here we repeat the count on the full-resolution argmax of probs.tsv.gz from
annotation-benchmark-mm-probs-2026-10-28 (same queries, same subsample settings), and recount the old run.

Scope as in Note 7: all mouse studies except GSE185454 and GSE247339.1; the three references with hippocampal
types; 100 reference cells per type; cutoff 0; author_unlabeled cells dropped.

Writes to --out_dir (default this script's folder; --ref_size sets the reference cells per type, default 100):
  note7_recheck_summary.tsv   per run x method x reference: predictions, hippocampal calls, % (and by author group)
  note7_recheck_groups.tsv    hippocampal calls by author group (excitatory, inhibitory, non-neuronal) and run,
                              with cells, median hemoglobin %, % hb outlier, % passing all QC, median top probability
  note7_recheck_by_label.tsv  hippocampal calls by study x author subclass x method
  note7_recheck_old_collapse.tsv  old-run predicted_subclass values for author excitatory cells
  note7_recheck_by_label_ref.tsv  new run: predictions and hippocampal calls by study x author subclass x method x
                              reference, with denominators (Figure S5A)
  manifest_note7.json
"""
import sys as _sys, pathlib as _pl; _sys.path.insert(0, str(_pl.Path(__file__).resolve().parents[1] / "lib"))
from bph_paths import NF_RESULTS, WORKSPACE  # noqa: E402  (config/paths.env)
import glob
import hashlib
import json
import os
from datetime import datetime, timezone

import numpy as np
import pandas as pd

NEW = f"{NF_RESULTS}/annotation-benchmark-mm-probs-2026-10-28"
OLD = (f"{NF_RESULTS}/census-map-fixes/2024-07-01/mus_musculus/100/dataset_id/SCT/"
       "gap_false/ref_{ref}/cutoff_0")
MAP = f"{WORKSPACE}/annotation-benchmark/meta/census_map_mouse_author.tsv"
OUTDIR = os.path.dirname(os.path.abspath(__file__))
HIPPO_STUDIES = {"GSE185454", "GSE247339.1"}
NOTE7_EXTRA = "GSE214244.1"
REFS = ["whole_cortex", "Single-cell_RNA-seq_for_all_cortical__hippocampal_regions_10x",
        "Single-cell_RNA-seq_for_all_cortical__hippocampal_regions_SMART-Seq_v4"]
QC = ["pct_counts_hb", "hb_outlier", "non_outlier", "predicted_doublet"]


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


def author_group(fam):
    if fam in ("Cortical glutamatergic", "Hippocampal glutamatergic", "Glutamatergic"):
        return "excitatory"
    if fam == "GABAergic":
        return "inhibitory"
    if fam == "Neuron":
        return "neuron (unspecified)"
    return "non-neuronal"


def main():
    args = parse_args()
    R, OUTDIR = args.ref_size, args.out_dir
    os.makedirs(OUTDIR, exist_ok=True)
    OLD_R = OLD.format(ref=R)
    m = pd.read_csv(MAP, sep="\t")
    hippo_sub = set(m.loc[m["class"] == "Hippocampal neuron", "subclass"])
    inputs = {MAP: sha(MAP)}

    # new run: full-resolution argmax
    rows = []
    for probs in sorted(glob.glob(f"{NEW}/predict/ref_{R}/predictions/*/*/*/*/probs.tsv.gz")):
        method, study, ref, q = probs.split("/")[-5:-1]
        if study in HIPPO_STUDIES or ref not in REFS:
            continue
        truth_path = f"{NEW}/predict_split/ref_{R}/predictions/{method}/{study}/{ref}/{q}/{q}.obs.relabel.tsv"
        t = pd.read_csv(truth_path, sep="\t", usecols=["cell_id", "cell_type", "subclass", "family"] + QC, low_memory=False)
        p = pd.read_csv(probs, sep="\t")
        assert len(p) == len(t), probs
        inputs[probs], inputs[truth_path] = sha(probs), sha(truth_path)
        t["pred"] = p.columns.values[p.values.argmax(axis=1)]
        t["pmax"] = p.values.max(axis=1)
        rows.append(t.assign(run="new (full resolution)", method=method, study=study, reference=ref))
    new = pd.concat(rows, ignore_index=True)
    new = new[new["cell_type"] != "author_unlabeled"]
    new["hippo"] = new["pred"].isin(hippo_sub)

    # old run: predicted_meta as Note 7 read it
    rows = []
    for f in sorted(glob.glob(f"{OLD_R}/*/*/*/*/predicted_meta/*.tsv.gz")):
        method, study, ref = os.path.relpath(f, OLD_R).split("/")[:3]
        if study in HIPPO_STUDIES or ref not in REFS:
            continue
        inputs[f] = sha(f)
        d = pd.read_csv(f, sep="\t", usecols=lambda c: c in ["cell_id", "subclass", "family", "predicted_subclass",
                                                             "predicted_class", "confidence"] + QC, low_memory=False)
        rows.append(d.assign(run="old (collapsed, Note 7)", method=method, study=study, reference=ref))
    old = pd.concat(rows, ignore_index=True)
    old["hippo"] = old["predicted_subclass"].isin(hippo_sub) | (old["predicted_class"] == "Hippocampal neuron")
    old = old.rename(columns={"confidence": "pmax"})

    # QC for old cells from the new obs (same cells; Seurat old files lack QC columns)
    qc = new.drop_duplicates(["study", "cell_id"]).set_index(["study", "cell_id"])[QC + ["family"]]
    old = old.drop(columns=[c for c in QC + ["family"] if c in old]).join(qc, on=["study", "cell_id"])
    both = pd.concat([new, old], ignore_index=True)
    both["group"] = both["family"].map(author_group)
    # Note 7 says "all studies except GSE185454 and GSE247339.1", but its counts (34,893 / 136) also exclude
    # GSE214244.1, which the old script set aside as borderline (entorhinal cortex)
    both = pd.concat([both.assign(scope="Note 7 as computed (no GSE214244.1)")[both.study != NOTE7_EXTRA],
                      both.assign(scope="Note 7 as stated (with GSE214244.1)")], ignore_index=True)

    k = ["scope", "run", "method", "reference"]
    s = both.groupby(k).agg(n_predictions=("hippo", "size"), n_hippocampal=("hippo", "sum")).reset_index()
    s["pct_hippocampal"] = 100 * s["n_hippocampal"] / s["n_predictions"]
    tot = both.groupby(["scope", "run"]).agg(n_predictions=("hippo", "size"), n_hippocampal=("hippo", "sum")).reset_index()
    tot["pct_hippocampal"] = 100 * tot["n_hippocampal"] / tot["n_predictions"]
    tot["method"] = tot["reference"] = "all"
    s = pd.concat([s, tot[s.columns]], ignore_index=True)
    s.to_csv(f"{OUTDIR}/note7_recheck_summary.tsv", sep="\t", index=False)

    g = []
    for (scope, run, grp), d in both.groupby(["scope", "run", "group"]):
        h = d[d.hippo]
        cells = d.groupby(["study", "cell_id"]).hippo.max()
        hc = h.drop_duplicates(["study", "cell_id"])
        g.append({"scope": scope, "run": run, "author_group": grp, "n_predictions": len(d), "n_hippocampal": len(h),
                  "pct_hippocampal": 100 * len(h) / len(d), "n_cells": len(cells), "n_cells_hippocampal": int(cells.sum()),
                  "median_pct_hb_hippocampal_cells": hc["pct_counts_hb"].median(),
                  "pct_hb_outlier_hippocampal_cells": 100 * hc["hb_outlier"].astype(str).eq("True").mean() if len(hc) else np.nan,
                  "pct_pass_qc_hippocampal_cells": 100 * hc["non_outlier"].astype(str).eq("True").mean() if len(hc) else np.nan,
                  "median_top_prob_hippocampal": h["pmax"].median(),
                  "studies": "; ".join(f"{k_} ({v})" for k_, v in h["study"].value_counts().items())})
    pd.DataFrame(g).to_csv(f"{OUTDIR}/note7_recheck_groups.tsv", sep="\t", index=False)

    b = both[both.hippo].groupby(["scope", "run", "study", "subclass", "method"]).size().unstack("method", fill_value=0)
    b.reset_index().to_csv(f"{OUTDIR}/note7_recheck_by_label.tsv", sep="\t", index=False)

    br = both[both.run == "new (full resolution)"].groupby(["scope", "study", "family", "subclass", "method", "reference"]).agg(
        n_predictions=("hippo", "size"), n_hippocampal=("hippo", "sum")).reset_index()
    br.to_csv(f"{OUTDIR}/note7_recheck_by_label_ref.tsv", sep="\t", index=False)

    oc = old[old["family"].map(author_group) == "excitatory"]["predicted_subclass"].value_counts().rename_axis(
        "old_predicted_subclass").reset_index(name="n")
    oc.to_csv(f"{OUTDIR}/note7_recheck_old_collapse.tsv", sep="\t", index=False)

    outs = ["note7_recheck_summary.tsv", "note7_recheck_by_label.tsv", "note7_recheck_groups.tsv", "note7_recheck_old_collapse.tsv",
            "note7_recheck_by_label_ref.tsv"]
    json.dump({"created": datetime.now(timezone.utc).isoformat(), "script": os.path.abspath(__file__),
               "data_version": f"new: annotation-benchmark-mm-probs-2026-10-28 predict ref_{R} (main 7f62bc6); "
                               f"old: census-map-fixes 2024-07-01 ref_{R} cutoff_0",
               "outputs": {f: sha(f"{OUTDIR}/{f}") for f in outs}, "n_inputs": len(inputs), "inputs_sha256": inputs},
              open(f"{OUTDIR}/manifest_note7.json", "w"), indent=1)


if __name__ == "__main__":
    main()
