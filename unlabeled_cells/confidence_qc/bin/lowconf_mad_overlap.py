#!/usr/bin/env python
"""Do the pipeline's default MAD filters remove many low-confidence cells?

Run: PYTHONNOUSERSITE=1 /home/rschwartz/anaconda3/envs/scanpyenv/bin/python bin/lowconf_mad_overlap.py
Cells as in Figure S4E (bin/confidence_qc.py, scope "all"): the Note 5 runs (sources.ORG "unlabeled"), their studies with
author-unlabeled cells (3 human, 7 mouse), variants labeled_unlabeled_run (labeled cells only) and with_unlabeled (plus the
sample's author-unlabeled cells), the three classifiers, samples with at least MIN_CELLS cells. Confidence = top-class
probability from the unlabeled_qc tables.
MAD flags are the pipeline's own, at its defaults: qc_mask_overlap/results/<organism>/qc_counts/<study>_cell_flags.tsv.gz
(qc_mask_overlap/bin/qc_counts_local.py, which calls sc-annotation-pipeline bin/qc_utils.get_qc_metrics with nextflow.config
nmads = {umi: 5, genes: 5, mito: 20, counts: 5}, per sample over every cell): umi_outlier and genes_outlier two-sided on log1p
UMIs and log1p detected genes, mito_outlier upper side only on % mito, counts_outlier the genes-vs-counts band (residual of the
log genes ~ log UMIs fit, nmads 5). Two flag sets: "mad3" = umi | genes | mito (the MAD distances of Figure S4E), and
"mad_all" = mad3 | counts (every MAD-based pipeline filter). Scrublet doublets are not MAD filters and are left out.
Per sample, for low confidence = top probability < T (T = 0.5; 0.75 as a sensitivity check): share of low-confidence cells
flagged, share of other cells flagged, their ratio, share of flagged cells that are low-confidence, share of low-confidence
cells not flagged. Per study: median over samples; per organism: median over studies (cells are never pooled). Flags are rare at the
defaults, so most per-sample shares are 0 and the medians with them; the study tables also give the mean over samples
(mean_*, then median over studies) and the number of samples with any flagged cell. The ratio is defined only in samples
where some other cell is flagged.
Threshold-free (mad3 only), per sample with at least MIN_MASKED masked cells: median top probability of masked and of passing
cells, and the AUC of top probability separating them (Mann-Whitney U / (n_pass * n_masked), ties counted half, oriented so
AUC > 0.5 means masked cells have lower confidence); per study median and mean over the remaining samples, then median over
studies; written to lowconf_mad_overlap_threshold_free_{by_sample,by_study,summary}.tsv.
Writes results/<organism>/confidence_qc/lowconf_mad_overlap_by_sample.tsv, _by_study.tsv, _summary.tsv and
results/lowconf_mad_overlap_manifest.json (sha256, data_version, timestamp, git commit).
"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2] / "lib"))
import paths  # noqa: E402  path roots: config/paths.env
import datetime, hashlib, json, os, subprocess, sys
import numpy as np, pandas as pd
from scipy.stats import mannwhitneyu

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sources import ORG, METHODS, pred_files  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = f"{ROOT}/results"
QCC = paths.REPO_STR + "/qc_mask_overlap/results/{org}/qc_counts/{study}_cell_flags.tsv.gz"
MIN_CELLS = 20  # as confidence_qc.py
MIN_MASKED = 5  # threshold-free metrics need at least this many masked cells per sample
THRESH = [0.5, 0.75]
VARIANTS = ["labeled_unlabeled_run", "with_unlabeled"]
NMADS = {"mito": 20, "umi": 5, "genes": 5, "counts": 5}
INPUTS = {}


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()


def frac(num, den):
    return float(num.sum() / den.sum()) if den.sum() else np.nan


rows, tf_rows, unmatched, qc_nmads = [], [], {}, {}
for org, o in ORG.items():
    for st in o["unlabeled_studies"]:
        qf = QCC.format(org=org, study=st); INPUTS[qf] = sha(qf)
        mf = qf.replace("_cell_flags.tsv.gz", "_manifest.json"); INPUTS[mf] = sha(mf)
        qc_nmads[st] = json.load(open(mf))["nmads"]
        assert qc_nmads[st] == NMADS, (st, qc_nmads[st])
        fl = pd.read_csv(qf, sep="\t", dtype={"sample_id": str, "cell_id": str},
                         usecols=["sample_id", "cell_id", "umi_outlier", "genes_outlier", "mito_outlier", "counts_outlier"])
        for c in ["umi_outlier", "genes_outlier", "mito_outlier", "counts_outlier"]:
            fl[c] = fl[c].astype(str) == "True"
        fl["mad3"] = fl.umi_outlier | fl.genes_outlier | fl.mito_outlier
        fl["mad_all"] = fl.mad3 | fl.counts_outlier
        for m in METHODS:
            fr = []
            for f in pred_files(org, "unlabeled", m, st):
                INPUTS[f] = sha(f)
                fr.append(pd.read_csv(f, sep="\t", dtype={"sample_id": str, "cell_id": str},
                                      usecols=["author_unlabeled", "sample_id", "cell_id", "confidence"]))
            d0 = pd.concat(fr, ignore_index=True)
            d0["author_unlabeled"] = d0.author_unlabeled.astype(str) == "True"
            n0 = len(d0)
            d0 = d0.merge(fl[["sample_id", "cell_id", "mad3", "mad_all"]], on=["sample_id", "cell_id"], how="inner")
            unmatched[f"{org}/{st}/{m}"] = n0 - len(d0)
            for v in VARIANTS:
                d = d0[~d0.author_unlabeled] if v == "labeled_unlabeled_run" else d0
                for sid, s in d.groupby("sample_id"):
                    if len(s) < MIN_CELLS: continue
                    msk = s.mad3.values; c = s.confidence.values
                    base = {"organism": org, "method": m, "variant": v, "study": st, "sample_id": sid, "n_cells": len(s),
                            "n_masked": int(msk.sum())}
                    if msk.sum() >= MIN_MASKED and (~msk).sum() > 0:
                        u = mannwhitneyu(c[~msk], c[msk], alternative="two-sided").statistic  # pass > masked
                        tf_rows.append({**base, "median_conf_masked": float(np.median(c[msk])), "median_conf_pass": float(np.median(c[~msk])),
                                        "auc_masked_lower": float(u / (msk.sum() * (~msk).sum()))})
                    else:
                        tf_rows.append({**base, "median_conf_masked": np.nan, "median_conf_pass": np.nan, "auc_masked_lower": np.nan})
                    for T in THRESH:
                        low = s.confidence.values < T
                        for fs_ in ("mad3", "mad_all"):
                            F = s[fs_].values
                            a, b = frac(F & low, low), frac(F & ~low, ~low)
                            rows.append({"organism": org, "method": m, "variant": v, "threshold": T, "flags": fs_, "study": st,
                                         "sample_id": sid, "n_cells": len(s), "n_low": int(low.sum()), "n_flagged": int(F.sum()), "frac_flagged": float(F.mean()),
                                         "frac_low_flagged": a, "frac_other_flagged": b,
                                         "ratio_low_vs_other": a / b if b and np.isfinite(a) else np.nan,
                                         "frac_flagged_low": frac(F & low, F), "frac_low_not_flagged": 1 - a if np.isfinite(a) else np.nan})
        print(org, st, flush=True)
assert sum(unmatched.values()) == 0, {k: v for k, v in unmatched.items() if v}

S = pd.DataFrame(rows)
VAL = ["frac_flagged", "frac_low_flagged", "frac_other_flagged", "ratio_low_vs_other", "frac_flagged_low", "frac_low_not_flagged"]
K = ["organism", "method", "variant", "threshold", "flags"]
B = S.groupby(K + ["study"]).agg(n_samples=("sample_id", "size"), n_cells=("n_cells", "sum"), n_low=("n_low", "sum"),
                                 n_flagged=("n_flagged", "sum"), n_samples_any_flag=("n_flagged", lambda x: int((x > 0).sum())),
                                 **{c: (c, "median") for c in VAL}, **{f"mean_{c}": (c, "mean") for c in VAL[:3]}).reset_index()
T = B.groupby(K).agg(n_studies=("study", "size"), n_samples=("n_samples", "sum"), n_samples_any_flag=("n_samples_any_flag", "sum"),
                     **{c: (c, "median") for c in VAL}, **{f"mean_{c}": (f"mean_{c}", "median") for c in VAL[:3]}).reset_index()
outs = {}
for org in ORG:
    od = f"{RES}/{org}/confidence_qc"
    for name, df in (("by_sample", S), ("by_study", B), ("summary", T)):
        p = f"{od}/lowconf_mad_overlap_{name}.tsv"
        df[df.organism == org].to_csv(p, sep="\t", index=False, float_format="%.4g"); outs[p] = sha(p)
TF = pd.DataFrame(tf_rows)
TV = ["median_conf_masked", "median_conf_pass", "auc_masked_lower"]
K2 = ["organism", "method", "variant"]
TB = TF.groupby(K2 + ["study"]).agg(n_samples=("sample_id", "size"), n_samples_used=("auc_masked_lower", lambda x: int(x.notna().sum())),
                                    **{c: (c, "median") for c in TV}, **{f"mean_{c}": (c, "mean") for c in TV}).reset_index()
TT = TB.dropna(subset=["auc_masked_lower"]).groupby(K2).agg(
    n_studies_used=("study", "size"), n_samples_used=("n_samples_used", "sum"),
    **{c: (c, "median") for c in TV}, **{f"mean_{c}": (f"mean_{c}", "median") for c in TV}).reset_index()
for org in ORG:
    od = f"{RES}/{org}/confidence_qc"
    for name, df in (("by_sample", TF), ("by_study", TB), ("summary", TT)):
        p = f"{od}/lowconf_mad_overlap_threshold_free_{name}.tsv"
        df[df.organism == org].to_csv(p, sep="\t", index=False, float_format="%.4g"); outs[p] = sha(p)
print(T.round(3).to_string())
print(TT.round(3).to_string())

git = lambda *a: subprocess.run(["git", "-C", ROOT, *a], capture_output=True, text=True).stdout.strip()
json.dump({"timestamp": datetime.datetime.now().isoformat(timespec="seconds"), "git_commit": git("rev-parse", "HEAD"),
           "script": os.path.abspath(__file__),
           "script_uncommitted_changes": bool(git("status", "--porcelain", "--", os.path.abspath(__file__))),
           "data_version": {**{org: {"unlabeled_run": o["unlabeled"], "studies": o["unlabeled_studies"]} for org, o in ORG.items()},
                            "reference": "whole_cortex", "ref_cells_per_type": 500, "cutoff": 0,
                            "qc_flags": "qc_mask_overlap qc_counts (sc-annotation-pipeline qc_utils.get_qc_metrics)"},
           "settings": {"min_cells": MIN_CELLS, "min_masked_threshold_free": MIN_MASKED, "thresholds": THRESH, "variants": VARIANTS, "nmads": NMADS,
                        "flag_sets": {"mad3": "umi | genes | mito", "mad_all": "umi | genes | mito | counts (genes-vs-counts band)"},
                        "qc_counts_nmads_by_study": qc_nmads},
           "outputs": outs, "inputs": INPUTS}, open(f"{RES}/lowconf_mad_overlap_manifest.json", "w"), indent=1)
