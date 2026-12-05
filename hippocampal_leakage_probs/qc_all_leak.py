#!/usr/bin/env python3
"""QC profiles of cells called hippocampal vs. not, for every author cell group in non-hippocampal tissue.

All mouse studies except GSE185454 and GSE247339.1, whole_cortex reference, 100 reference cells per type, cutoff 0
(argmax of probs.tsv.gz, mapped to family with the split hierarchy), per method and author group (excitatory,
inhibitory, neuron unspecified, non-neuronal): compare cells called Hippocampal glutamatergic with all other calls.
(Replaced qc_excitatory_leak.py, which compared excitatory cells called hippocampal vs cortical only.)

Writes to --out_dir (default this script's folder; --ref_size sets the reference cells per type, default 100):
  qc_all_cells.tsv        per cell: study, author group, method, call (hippocampal / other), QC metrics, top_prob
  qc_all_continuous.tsv   per study x author group x method x metric: n, median and IQR per group, ratio of medians,
                          rank-biserial r (positive = higher in hippocampal-called), AUC, two-sided Mann-Whitney
                          p (normal approximation, no tie correction)
  qc_all_flags.tsv        per study x author group x method x flag: % flagged per group, difference
  qc_all_samples.tsv      per study x author group x method x sample: n, n called hippocampal, fraction; Cramer's V per study x method
  manifest_qc_all.json
"""
import sys as _sys, pathlib as _pl; _sys.path.insert(0, str(_pl.Path(__file__).resolve().parents[1] / "lib"))
from bph_paths import NF_RESULTS, WORKSPACE  # noqa: E402  (config/paths.env)
import glob
import hashlib
import json
import math
import os
from datetime import datetime, timezone

import numpy as np
import pandas as pd

ROOT = f"{NF_RESULTS}/annotation-benchmark-mm-probs-2026-10-28"
SPLIT_MAP = f"{WORKSPACE}/annotation-benchmark-split/meta/census_map_mouse_author.tsv"
OUTDIR = os.path.dirname(os.path.abspath(__file__))


def parse_args():
    import argparse
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ref_size", default="100", help="reference cells per type (predict/ref_<n>); default 100")
    ap.add_argument("--out_dir", default=OUTDIR, help="output folder; default this script's folder")
    return ap.parse_args()
HIPPO_STUDIES = {"GSE185454", "GSE247339.1"}
REF = "whole_cortex"
CTX, HIP = "Cortical glutamatergic", "Hippocampal glutamatergic"
CONT = ["total_counts", "n_genes_by_counts", "pct_counts_mito", "pct_counts_ribo", "pct_counts_hb",
        "pct_counts_in_top_20_genes", "doublet_score", "top_prob"]
FLAGS = ["predicted_doublet", "umi_outlier", "genes_outlier", "mito_outlier", "ribo_outlier", "hb_outlier",
         "counts_outlier", "total_outlier", "non_outlier"]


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


def mwu(x, y):
    n1, n2 = len(x), len(y)
    r = pd.Series(np.concatenate([x, y])).rank().values
    u = r[:n1].sum() - n1 * (n1 + 1) / 2
    auc = u / (n1 * n2)
    z = (u - n1 * n2 / 2) / math.sqrt(n1 * n2 * (n1 + n2 + 1) / 12)
    return 2 * auc - 1, auc, math.erfc(abs(z) / math.sqrt(2))


def main():
    args = parse_args()
    R, OUTDIR = args.ref_size, args.out_dir
    os.makedirs(OUTDIR, exist_ok=True)
    m = pd.read_csv(SPLIT_MAP, sep="\t")
    sub2fam = m.drop_duplicates("subclass").set_index("subclass")["family"].to_dict()
    inputs = {SPLIT_MAP: sha(SPLIT_MAP)}
    rows = []
    for probs in sorted(glob.glob(f"{ROOT}/predict/ref_{R}/predictions/*/*/{REF}/*/probs.tsv.gz")):
            method, study, _, q = probs.split("/")[-5:-1]
            if study in HIPPO_STUDIES:
                continue
            truth_path = f"{ROOT}/predict_split/ref_{R}/predictions/{method}/{study}/{REF}/{q}/{q}.obs.relabel.tsv"
            t = pd.read_csv(truth_path, sep="\t", low_memory=False)
            p = pd.read_csv(probs, sep="\t")
            assert len(p) == len(t), probs
            inputs[probs], inputs[truth_path] = sha(probs), sha(truth_path)
            t["pred_family"] = pd.Series(p.columns.values[p.values.argmax(axis=1)]).map(lambda s: sub2fam.get(s, s)).values
            t["top_prob"] = p.values.max(axis=1)
            t = t[t["cell_type"] != "author_unlabeled"]
            t["group"] = t["family"].map(author_group)
            rows.append(t[["sample_id", "cell_id", "group", "pred_family"] + [c for c in CONT + FLAGS if c in t]].assign(
                study=study, method=method))
    d = pd.concat(rows, ignore_index=True)
    d["call"] = np.where(d["pred_family"] == HIP, "hippocampal", "other")
    for f in FLAGS:
        d[f] = d[f].astype(str).str.lower().eq("true") if f in d else np.nan

    d[["study", "group", "method", "sample_id", "cell_id", "call"] + [c for c in CONT if c in d] + ["non_outlier"]].to_csv(
        f"{OUTDIR}/qc_all_cells.tsv", sep="\t", index=False)

    cont, flags, samp = [], [], []
    for (study, grp, method), g in d.groupby(["study", "group", "method"]):
        h, c = g[g.call == "hippocampal"], g[g.call == "other"]
        for v in CONT:
            x, y = h[v].dropna().values, c[v].dropna().values
            row = {"study": study, "method": method, "metric": v, "n_hippocampal": len(x), "n_other": len(y), "group": grp}
            if len(x) >= 5 and len(y) >= 5:
                rb, auc, pv = mwu(x, y)
                row.update({"median_hippocampal": np.median(x), "q1_hippocampal": np.percentile(x, 25),
                            "q3_hippocampal": np.percentile(x, 75), "median_other": np.median(y),
                            "q1_other": np.percentile(y, 25), "q3_other": np.percentile(y, 75),
                            "ratio_of_medians": np.median(x) / np.median(y) if np.median(y) else np.nan,
                            "rank_biserial": rb, "auc": auc, "p_mwu": pv})
            cont.append(row)
        for f in FLAGS:
            flags.append({"study": study, "group": grp, "method": method, "flag": f, "n_hippocampal": len(h), "n_other": len(c),
                          "pct_hippocampal": 100 * h[f].mean() if len(h) else np.nan, "pct_other": 100 * c[f].mean(),
                          "diff_pct": 100 * (h[f].mean() - c[f].mean()) if len(h) else np.nan})
        tab = pd.crosstab(g["sample_id"], g["call"]).reindex(columns=["other", "hippocampal"], fill_value=0)
        n = tab.values.sum()
        exp = np.outer(tab.sum(1), tab.sum(0)) / n
        chi2 = ((tab.values - exp) ** 2 / np.where(exp > 0, exp, 1)).sum()
        v_ = math.sqrt(chi2 / (n * (min(tab.shape) - 1))) if min(tab.shape) > 1 and tab["hippocampal"].sum() else np.nan
        for s_, r in tab.iterrows():
            samp.append({"study": study, "group": grp, "method": method, "sample_id": s_, "n": int(r.sum()),
                         "n_hippocampal": int(r["hippocampal"]), "frac_hippocampal": r["hippocampal"] / r.sum(),
                         "cramers_v_study_method": v_})
    pd.DataFrame(cont).to_csv(f"{OUTDIR}/qc_all_continuous.tsv", sep="\t", index=False)
    pd.DataFrame(flags).to_csv(f"{OUTDIR}/qc_all_flags.tsv", sep="\t", index=False)
    pd.DataFrame(samp).to_csv(f"{OUTDIR}/qc_all_samples.tsv", sep="\t", index=False)

    outs = ["qc_all_cells.tsv", "qc_all_continuous.tsv", "qc_all_flags.tsv", "qc_all_samples.tsv"]
    json.dump({"created": datetime.now(timezone.utc).isoformat(), "script": os.path.abspath(__file__),
               "data_version": f"annotation-benchmark-mm-probs-2026-10-28 predict ref_{R} whole_cortex (main 7f62bc6); "
                               "truth and QC from predict_split obs.relabel.tsv",
               "outputs": {f: sha(f"{OUTDIR}/{f}") for f in outs}, "n_inputs": len(inputs), "inputs_sha256": inputs},
              open(f"{OUTDIR}/manifest_qc_all.json", "w"), indent=1)


if __name__ == "__main__":
    main()
