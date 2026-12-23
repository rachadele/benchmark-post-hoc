#!/usr/bin/env python
"""Where author-labelled mouse OPCs go, by reference (subclass, cutoff 0, all four mouse references).

Run: $CONDA_ENVS/scanpyenv/bin/python opc_destinations_by_reference.py
Reads the per-cell predictions that ../opc_precision_recall uses (PRED), for every reference including the two
Yao 2021 isocortex/hippocampus references (no OPC label). For each sample x classifier x reference x reference size
we take the proportion of author OPCs predicted OPC, Oligodendrocyte, Neural stem cell (neural progenitor) or other.
Averaging: proportions per sample (mean over the averaged settings), then mean over samples within a study, then
mean over studies; cells are never pooled across samples. Ranges are min and max of the study means.
map_valid_labels check: OPC appears in the subclass, class and family columns of the mapping, so the scorer replaced
predicted_subclass with predicted_family for author OPCs. We assert predicted_subclass == predicted_family for those
cells; OPC, Oligodendrocyte and Neural stem cell map to themselves at family, so the four categories are unaffected.
Writes by_reference_classifier.tsv, by_reference_study.tsv, deployed.tsv, per_sample.tsv.gz, manifest.json.
"""
import json, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime
from pathlib import Path

import hashlib
import pandas as pd

sys.dont_write_bytecode = True  # do not touch ../opc_precision_recall/__pycache__
sys.path.insert(0, str(Path(__file__).resolve().parent.parent.parent / "results_opc_confusion/opc_precision_recall"))
from opc_precision_recall import PRED, sha256  # noqa: E402

HERE = Path(__file__).resolve().parent
REFS = {"whole_cortex": "Aggregated",
        "An_integrated_transcriptomic_and_epigenomic_atlas_of_mouse_primary_motor_cortex_cell_types": "Motor Cortex Atlas",
        "Single-cell_RNA-seq_for_all_cortical__hippocampal_regions_10x": "Yao 2021 10x",
        "Single-cell_RNA-seq_for_all_cortical__hippocampal_regions_SMART-Seq_v4": "Yao 2021 SMART-Seq v4"}
CATS = {"OPC": "OPC", "Oligodendrocyte": "Oligodendrocyte", "Neural stem cell": "Neural progenitor"}
P = ["p_OPC", "p_Oligodendrocyte", "p_Neural_progenitor", "p_other"]
DATA_VERSION = "census 2024-07-01; subclass, cutoff 0; predictions annotation-benchmark-mm-probs-2026-10-28/score_split_allcutoffs"


def read_one(path):
    p = path.parts
    x = pd.read_csv(path, sep="\t", usecols=["subclass", "predicted_subclass", "predicted_family"])
    x = x[x.subclass == "OPC"]
    if x.empty:
        return None
    assert (x.predicted_subclass.astype(str) == x.predicted_family.astype(str)).all(), path
    c = x.predicted_subclass.map(CATS).fillna("other").value_counts()
    r = {f"p_{k.replace(' ', '_')}": c.get(k, 0) / len(x) for k in ["OPC", "Oligodendrocyte", "Neural progenitor", "other"]}
    return {"subsample_ref": int(p[-8].split("_")[1]), "method": p[-6], "study": p[-5], "reference_dir": p[-4],
            "query": p[-3], "n_author_opc": len(x), **r}


def summarise(d, by):
    """per sample (mean over remaining settings) -> study -> mean, min, max over studies"""
    s = d.groupby(by + ["study", "query"])[P].mean().groupby(by + ["study"])[P].mean()
    g = s.groupby(by)[P]
    out = g.mean().add_suffix("_mean").join(g.min().add_suffix("_min")).join(g.max().add_suffix("_max"))
    out["n_studies"] = s.groupby(by).size()
    out["n_samples"] = d.groupby(by)["query"].nunique()
    return out.reset_index()


def main():
    files = sorted(PRED.glob("ref_*/cutoff_0/*/*/*/*/predicted_meta/*.predictions.0.0.tsv.gz"))
    with ThreadPoolExecutor(8) as ex:
        d = pd.DataFrame([r for r in ex.map(read_one, files) if r is not None])
    assert set(d.reference_dir) == set(REFS), set(d.reference_dir)
    d["reference"] = d.reference_dir.map(REFS)
    d.drop(columns="reference_dir").round(4).to_csv(HERE / "per_sample.tsv.gz", sep="\t", index=False)
    rc = pd.concat([summarise(d, ["reference", "method"]),
                    summarise(d, ["reference"]).assign(method="all_classifiers")])
    rc.round(4).to_csv(HERE / "by_reference_classifier.tsv", sep="\t", index=False)
    rs = (d.groupby(["reference", "study", "query"])[P].mean().groupby(["reference", "study"])
          .agg(["mean", "min", "max"]))
    rs.columns = [f"{a}_{b}_over_samples" for a, b in rs.columns]
    rs = rs.join(d.groupby(["reference", "study"])["query"].nunique().rename("n_samples"))
    rs.reset_index().round(4).to_csv(HERE / "by_reference_study.tsv", sep="\t", index=False)
    dep = summarise(d[(d.method == "scvi_rf") & (d.subsample_ref == 500)], ["reference"])
    dep.insert(0, "config", "scvi_rf, ref 500")
    dep["deployed"] = dep.reference == "Aggregated"
    dep.round(4).to_csv(HERE / "deployed.tsv", sep="\t", index=False)

    h = hashlib.sha256()
    for f in files:
        h.update(sha256(f).encode())
    me = Path(__file__).resolve()
    commit = subprocess.run(["git", "-C", str(HERE), "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
    outs = [HERE / f for f in ("per_sample.tsv.gz", "by_reference_classifier.tsv", "by_reference_study.tsv", "deployed.tsv")]
    json.dump({"script": str(me), "script_sha256": sha256(me), "git_commit": commit, "data_version": DATA_VERSION,
               "timestamp": datetime.now().astimezone().isoformat(timespec="seconds"),
               "inputs_sha256": {f"{PRED} ({len(files)} cutoff_0 predictions.0.0.tsv.gz files, all four references; "
                                 "sha256 of their sha256s)": h.hexdigest()},
               "outputs_sha256": {str(o): sha256(o) for o in outs}}, open(HERE / "manifest.json", "w"), indent=1)


if __name__ == "__main__":
    main()
