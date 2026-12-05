#!/usr/bin/env python
"""Score whole-study vs per-sample runs against author labels (benchmark harmonization).

For every study x classifier x reference size with a finished whole-study run and a
finished per-sample run (runs/<study>/<clf>/<mode>/ref_<n>/all_done == "exit 0"), reads
the pipeline's cutoff-0 subclass predictions (out/<study>/predicted_celltypes or
out/classify, *_subclass_cell_type.tsv) and scores them on the SAME cells in both modes.
Writes, in this folder:
  modes_f1.tsv        study x classifier x ref x mode x level x scope (pooled / per sample)
  modes_f1_diff.tsv   per-sample minus whole-study, per study, plus paired summaries
  manifest_modes_f1.json

Harmonization (annotation-benchmark main, read only):
  truth: get_gemma_data.nf cell_type_assignments/<study>.celltypes.tsv, relabelled with
    meta/relabel_<organism>/<study>_relabel.tsv (lib/utils.relabel) and aggregated to
    class/family with the census map (aggregate_labels). Cells without an author label
    are not scored (the benchmark scores them separately as author_unlabeled).
  predictions: pipeline census subclass label -> benchmark subclass. Mouse: via the run's
    reference h5ad (subclass_cell_type -> author_cell_type -> census_map_mouse_author.tsv);
    human: census_map_human.tsv cell_type -> subclass; checked one to one. Higher levels
    from the predicted subclass (aggregate_preds), as the benchmark scorer does at cutoff 0.
  metrics: map_valid_labels (vectorized, same rule) and evaluate_sample_predictions from
    annotation-benchmark/score/bin/utils.py, loaded from source; ref support = the run's
    reference cell counts per label.
Cells scored: author-labelled cells predicted in both modes. The benchmark does not drop
QC-masked cells, so neither do we (qc_mask = "all", used in the figure); a pooled-only
sensitivity check drops cells with mask == true in the pipeline's QC mask (qc_mask = "unmasked").
Rerun: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python score_modes.py
"""
import sys as _sys, pathlib as _pl; _sys.path.insert(0, str(_pl.Path(__file__).resolve().parents[1] / "lib"))
from bph_paths import WORKSPACE  # noqa: E402  (config/paths.env)
import ast, datetime, glob, hashlib, json, os, sys
from collections import defaultdict
from types import SimpleNamespace
import numpy as np
import pandas as pd
import anndata as ad
from sklearn.metrics import (accuracy_score, confusion_matrix, normalized_mutual_info_score,
                             adjusted_rand_score, precision_recall_fscore_support)
from scipy.stats import wilcoxon

HERE = os.path.dirname(os.path.abspath(__file__))
RUNS = os.path.join(HERE, "runs")
AB = f"{WORKSPACE}/annotation-benchmark"
UTILS = f"{AB}/score/bin/utils.py"
STUDIES = {"GSE124952": "mus_musculus", "GSE185454": "mus_musculus",
           "GSE214244.1": "mus_musculus", "GSE247339.1": "mus_musculus",
           "GSE211870": "homo_sapiens", "GSE144136": "homo_sapiens",
           "PTSDBrainomics": "homo_sapiens"}
GEMMA = {"mus_musculus": f"{WORKSPACE}/get_gemma_data.nf/study_names_mouse.txt_author_true_process_samples_true",
         "homo_sapiens": f"{WORKSPACE}/get_gemma_data.nf/all_homo_sapiens_samples"}
MAPFILE = {"mus_musculus": f"{AB}/meta/census_map_mouse_author.tsv",
           "homo_sapiens": f"{AB}/meta/census_map_human.tsv"}
CLF = ["rf", "knn", "seurat"]
REFKEYS = ["subclass", "class", "family", "global"]
LEVELS = ["subclass", "class", "family"]
# per-sample ref_100: the uncapped rerun if finished, else the queue-capped run
# (same code and parameters; the cap only changes scheduling)
SAMPLE_DIRS = {50: ["ref_50"], 100: ["ref_100", "ref_100_capped"], 500: ["ref_500"]}

# load the benchmark's own functions from source without its heavy imports
src = open(UTILS).read()
ns = {"pd": pd, "np": np, "defaultdict": defaultdict, "accuracy_score": accuracy_score,
      "confusion_matrix": confusion_matrix, "adjusted_rand_score": adjusted_rand_score,
      "normalized_mutual_info_score": normalized_mutual_info_score,
      "precision_recall_fscore_support": precision_recall_fscore_support}
for node in ast.parse(src).body:
    if isinstance(node, ast.FunctionDef) and node.name in (
            "relabel", "aggregate_labels", "aggregate_preds", "flatten_ref_counts",
            "evaluate_sample_predictions", "map_valid_labels"):
        exec(compile(ast.Module([node], []), UTILS, "exec"), ns)


def map_valid_labels_fast(q, ref_keys, mapping_df):
    """Same rule as utils.map_valid_labels, vectorized: where the author label only exists at
    a coarser level, the prediction at that level replaces predicted_<key>."""
    q = q.copy()
    cols = list(mapping_df.columns)
    vals = {c: set(mapping_df[c].astype(str)) for c in cols}
    for key in ref_keys:
        q["predicted_" + key] = q["predicted_" + key].astype(object)
        for og in q[key].unique():
            match = [c for c in cols if og in vals[c]]
            if not match:
                continue
            level = match[-1]
            if cols.index(level) > cols.index(key):
                m = q[key] == og
                q.loc[m, "predicted_" + key] = q.loc[m, "predicted_" + level].values
    return q


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def done(d):
    f = os.path.join(d, "all_done")
    return os.path.exists(f) and open(f).read().startswith("exit 0")


def pred_files(rdir, st):
    fs = glob.glob(f"{rdir}/out/{st}/predicted_celltypes/*_subclass_cell_type.tsv")
    return fs or glob.glob(f"{rdir}/out/classify/*_subclass_cell_type.tsv")


def read_preds(rdir, st):
    fs = pred_files(rdir, st)
    assert fs, rdir
    p = pd.concat([pd.read_csv(f, sep="\t", dtype=str, usecols=["sample_id", "cell_id", "cell_type"])
                   for f in fs])
    p = p.set_index(["sample_id", "cell_id"]).cell_type
    assert not p.index.duplicated().any(), rdir
    return p, fs


def read_mask(rdir, st):
    fs = glob.glob(f"{rdir}/out/{st}/qc/*_mask.tsv")
    m = pd.concat([pd.read_csv(f, sep="\t", dtype=str) for f in fs])
    m = m[m.category == "mask"].set_index(["sample_id", "cell_id"]).value.str.lower() == "true"
    return m


def rename_and_support(rdir, org, mapping):
    ref = ad.read_h5ad(f"{rdir}/out/reference/refs/whole_cortex.h5ad", backed="r").obs
    if org == "mus_musculus":
        x = ref[["subclass_cell_type", "author_cell_type"]].astype(str)
        x["b"] = x.author_cell_type.map(mapping.drop_duplicates("author_cell_type")
                                        .set_index("author_cell_type").subclass)
    else:
        x = ref[["subclass_cell_type"]].astype(str)
        x["b"] = x.subclass_cell_type.map(mapping.drop_duplicates("cell_type")
                                          .set_index("cell_type").subclass)
    assert x.b.notna().all(), x[x.b.isna()].drop_duplicates()
    u = x[["subclass_cell_type", "b"]].drop_duplicates()
    assert u.subclass_cell_type.is_unique and u.b.is_unique, u
    rename = dict(zip(u.subclass_cell_type, u.b))
    # ref support per level: reference cells per benchmark label, aggregated up the hierarchy
    r = pd.DataFrame({"subclass": x.b.values}).reset_index(drop=True)
    r = ns["aggregate_labels"](r, mapping, REFKEYS, predicted=False)
    lookup = {k: r[k].value_counts().to_dict() for k in REFKEYS}
    return rename, lookup


def macro_f1(q, mapping, lookup):
    q = q.reset_index(drop=True)
    q = map_valid_labels_fast(q, REFKEYS, mapping)
    cm = ns["evaluate_sample_predictions"](q, REFKEYS, mapping, ref_counts_lookup=lookup)
    return {k: cm[k]["macro_metrics"]["f1_score"] for k in LEVELS}


def truth(st, org, mapping):
    ct = pd.read_csv(f"{GEMMA[org]}/cell_type_assignments/{st}.celltypes.tsv", sep="\t",
                     dtype=str, usecols=["sample_id", "cell_id", "cell_type"])
    q = SimpleNamespace(obs=ct.reset_index(drop=True))
    q = ns["relabel"](q, f"{AB}/meta/relabel_{org}/{st}_relabel.tsv", join_key=None, sep="\t")
    o = q.obs
    assert o.subclass.notna().all(), o.loc[o.subclass.isna(), "cell_type"].unique()
    o = ns["aggregate_labels"](o.reset_index(drop=True), mapping, REFKEYS, predicted=False)
    return o.set_index(["sample_id", "cell_id"])


def score_pair(st, org, c, n, ddir, sdir):
    mapping = pd.read_csv(MAPFILE[org], sep="\t")
    tr = truth(st, org, mapping)
    rename_d, lookup = rename_and_support(ddir, org, mapping)
    rename_s, lookup_s = rename_and_support(sdir, org, mapping)
    assert rename_d == rename_s and lookup == lookup_s, f"{st} {c} {n}: references differ"
    pd_, fd = read_preds(ddir, st)
    ps_, fs = read_preds(sdir, st)
    inputs = {f: sha(f) for f in fd + fs}
    cells = tr.index.intersection(pd_.index).intersection(ps_.index)
    mask = read_mask(ddir, st).reindex(cells).fillna(False).astype(bool)
    agree = float((pd_.reindex(cells) == ps_.reindex(cells)).mean())
    info = {"study": st, "classifier": c, "ref_n": n,
            "study_dir": os.path.relpath(ddir, HERE), "sample_dir": os.path.relpath(sdir, HERE),
            "labelled_cells": int(len(tr)), "pred_whole": int(len(pd_)),
            "pred_sample": int(len(ps_)), "scored_cells": int(len(cells)),
            "scored_unmasked": int((~mask).sum()), "subclass_agreement_between_modes": agree}
    rows = []
    for mode, p in [("study", pd_), ("sample", ps_)]:
        lab = p.reindex(cells).map(rename_d)
        assert lab.notna().all(), set(p.reindex(cells)[lab.isna()])
        base = tr.loc[cells, REFKEYS].copy()
        base["predicted_subclass"] = lab.values
        base = ns["aggregate_preds"](base.reset_index(), REFKEYS, mapping)
        base["masked"] = mask.values
        common = {"study": st, "classifier": c, "ref_n": n, "organism": org, "mode": mode}
        # main scores: all author-labelled cells (as the benchmark); sensitivity: QC-unmasked, pooled only
        for qc, sub in [("all", base), ("unmasked", base[~base.masked])]:
            f = macro_f1(sub, mapping, lookup)
            for lv in LEVELS:
                rows.append({**common, "qc_mask": qc, "scope": "pooled", "sample_id": "",
                             "n_cells": len(sub), "level": lv, "macro_f1": f[lv]})
        for sid, g in base.groupby("sample_id"):
            f = macro_f1(g, mapping, lookup)
            for lv in LEVELS:
                rows.append({**common, "qc_mask": "all", "scope": "sample", "sample_id": sid,
                             "n_cells": len(g), "level": lv, "macro_f1": f[lv]})
    return rows, info, inputs


def main():
    import warnings
    from concurrent.futures import ProcessPoolExecutor
    warnings.filterwarnings("ignore")
    rows, man = [], {"inputs": {}, "pairs": [], "missing_pairs": []}
    jobs = []
    for st, org in STUDIES.items():
        for c in CLF:
            for n, sdirs in SAMPLE_DIRS.items():
                ddir = f"{RUNS}/{st}/{c}/study/ref_{n}"
                sdir = next((f"{RUNS}/{st}/{c}/sample/{d}" for d in sdirs
                             if done(f"{RUNS}/{st}/{c}/sample/{d}")), None)
                if not done(ddir) or sdir is None:
                    man["missing_pairs"].append(f"{st}/{c}/ref_{n}")
                    continue
                jobs.append((st, org, c, n, ddir, sdir))
    with ProcessPoolExecutor(max_workers=12) as ex:
        for r, info, inp in ex.map(score_pair, *zip(*jobs)):
            rows += r; man["pairs"].append(info); man["inputs"].update(inp)
            print(json.dumps(info), flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(HERE, "modes_f1.tsv"), sep="\t", index=False, float_format="%.5g")

    # differences: per-sample minus whole-study; per study (pooled F1) and per-study mean of per-sample F1
    df["mode"] = df["mode"].map({"study": "f1_whole_study", "sample": "f1_per_sample"})
    key = ["study", "organism", "classifier", "ref_n", "qc_mask", "level", "scope", "sample_id"]
    w = df.pivot_table(index=key, columns="mode", values="macro_f1").reset_index()
    w["diff"] = w["f1_per_sample"] - w["f1_whole_study"]
    grp = [k for k in key if k not in ("scope", "sample_id")]
    diff = pd.concat([
        w[w.scope == "pooled"].drop(columns=["scope", "sample_id"]).assign(metric="pooled_macro_f1"),
        w[w.scope == "sample"].groupby(grp)[["f1_whole_study", "f1_per_sample", "diff"]].mean()
         .reset_index().assign(metric="mean_per_sample_macro_f1")])
    diff = diff[["metric"] + grp + ["f1_whole_study", "f1_per_sample", "diff"]]
    summ = []
    for (metric, qc, lv, c, n), g in diff.groupby(["metric", "qc_mask", "level", "classifier", "ref_n"]):
        d = g["diff"].dropna()
        p = wilcoxon(d).pvalue if len(d) >= 5 and (d != 0).any() else np.nan
        summ.append({"metric": metric, "qc_mask": qc, "level": lv, "classifier": c, "ref_n": n,
                     "study": "ALL (paired summary)", "n_studies": len(d),
                     "median_diff": d.median(), "mean_diff": d.mean(),
                     "n_sample_better": int((d > 0).sum()), "n_study_better": int((d < 0).sum()),
                     "wilcoxon_p": p})
    out = pd.concat([diff, pd.DataFrame(summ)], ignore_index=True)
    out.to_csv(os.path.join(HERE, "modes_f1_diff.tsv"), sep="\t", index=False, float_format="%.4g")
    man["outputs"] = {f: sha(os.path.join(HERE, f)) for f in
                      ["modes_f1.tsv", "modes_f1_diff.tsv"]}
    man["data_version"] = "annotation-benchmark main " + os.popen(f"git -C {AB} rev-parse --short HEAD").read().strip()
    man["run_at"] = datetime.datetime.now(datetime.timezone.utc).isoformat()
    json.dump(man, open(os.path.join(HERE, "manifest_modes_f1.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
