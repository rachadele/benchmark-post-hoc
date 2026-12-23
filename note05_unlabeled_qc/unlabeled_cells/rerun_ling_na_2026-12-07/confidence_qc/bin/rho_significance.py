#!/usr/bin/env python
"""Is the rho of top-class probability with the MAD distances (Figure S4E) different from zero?

Run: PYTHONNOUSERSITE=1 /home/rschwartz/anaconda3/envs/scanpyenv/bin/python bin/rho_significance.py
Cells and samples as in Figure S4E (bin/confidence_qc.py, scope "all"): the Note 5 runs (sources.ORG "unlabeled"), the
studies with author-unlabeled cells (3 human, 7 mouse), variants labeled_unlabeled_run and with_unlabeled, samples with at
least MIN_CELLS cells; distances d_umi, d_genes (two-sided), d_mito (upper side only), d_resid (genes-vs-counts residual), d_combined (largest of the four) from
results/<organism>/cell_qc/cell_qc.tsv.gz. rho_by_sample.tsv has no per-sample p, so rho and its Spearman p are recomputed
per sample (rho is checked against rho_by_sample.tsv).
Per organism x classifier x variant x distance: n samples, n with rho < 0, median per-sample rho; two-sided Wilcoxon
signed-rank test of per-sample rho against 0 (exact when scipy chooses it); the same over one median per study (n = 3
human, 7 mouse; with n = 3 the smallest two-sided exact p is 0.25, with n = 7 it is 0.016); the share of samples with
Spearman p < 0.05 and rho < 0. BH adjustment within each family = organism x variant x test level (sample or study),
across the 3 classifiers x 5 distances (15 tests).
Writes results/rho_significance.tsv and results/rho_significance_manifest.json (sha256, data_version, timestamp, git commit).
"""
import datetime, hashlib, json, os, subprocess, sys
import numpy as np, pandas as pd
from scipy.stats import spearmanr, wilcoxon, false_discovery_control

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sources import ORG, METHODS, pred_files  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = f"{ROOT}/results"
MIN_CELLS = 20  # as confidence_qc.py
DIST = ["d_umi", "d_genes", "d_mito", "d_resid", "d_combined"]
VARIANTS = ["labeled_unlabeled_run", "with_unlabeled"]
INPUTS = {}


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()


def rho_p(x, y):  # same guard as confidence_qc.rho
    ok = np.isfinite(x) & np.isfinite(y)
    if ok.sum() < 3 or np.ptp(x[ok]) == 0 or np.ptp(y[ok]) == 0: return np.nan, np.nan
    r = spearmanr(x[ok], y[ok]); return r.statistic, r.pvalue


def wil(v):
    v = np.asarray(v, float); v = v[np.isfinite(v)]
    if len(v) == 0 or np.all(v == 0): return np.nan
    return wilcoxon(v, alternative="two-sided").pvalue


rows = []
for org, o in ORG.items():
    qcf = f"{RES}/{org}/cell_qc/cell_qc.tsv.gz"; INPUTS[qcf] = sha(qcf)
    qc = pd.read_csv(qcf, sep="\t", dtype={"sample_id": str, "cell_id": str})[["sample_id", "cell_id"] + DIST]
    for m in METHODS:
        for st in o["unlabeled_studies"]:
            fr = []
            for f in pred_files(org, "unlabeled", m, st):
                INPUTS[f] = sha(f)
                fr.append(pd.read_csv(f, sep="\t", dtype={"sample_id": str, "cell_id": str},
                                      usecols=["author_unlabeled", "sample_id", "cell_id", "confidence"]))
            d0 = pd.concat(fr, ignore_index=True)
            d0["author_unlabeled"] = d0.author_unlabeled.astype(str) == "True"
            for v in VARIANTS:
                d = d0[~d0.author_unlabeled] if v == "labeled_unlabeled_run" else d0
                n0 = len(d); d = d.merge(qc, on=["sample_id", "cell_id"], how="inner"); assert len(d) == n0
                for sid, s in d.groupby("sample_id"):
                    if len(s) < MIN_CELLS: continue
                    for k in DIST:
                        r, p = rho_p(s.confidence.values, s[k].values.astype(float))
                        rows.append({"organism": org, "method": m, "variant": v, "study": st, "sample_id": sid, "metric": k, "rho": r, "p": p})
        print(org, m, flush=True)
S = pd.DataFrame(rows)

# check against confidence_qc.py
ref = pd.concat(pd.read_csv(f"{RES}/{org}/confidence_qc/rho_by_sample.tsv", sep="\t", dtype={"sample_id": str}) for org in ORG)
for org in ORG: INPUTS[f"{RES}/{org}/confidence_qc/rho_by_sample.tsv"] = sha(f"{RES}/{org}/confidence_qc/rho_by_sample.tsv")
ref = ref[(ref.scope == "all") & ref.variant.isin(VARIANTS) & ref.metric.isin(DIST) & ref.rho.notna()]
x = S.dropna(subset=["rho"]).merge(ref, on=["organism", "method", "variant", "study", "sample_id", "metric"], suffixes=("", "_ref"))
assert len(x) == len(ref) == S.rho.notna().sum() and np.allclose(x.rho, x.rho_ref, atol=1e-3)

K = ["organism", "method", "variant", "metric"]
out = []
for key, g in S.dropna(subset=["rho"]).groupby(K):
    st = g.groupby("study").rho.median()
    out.append({**dict(zip(K, key)), "n_samples": len(g), "n_neg": int((g.rho < 0).sum()), "median_rho_samples": g.rho.median(),
                "p_wilcoxon_samples": wil(g.rho), "n_studies": len(st), "n_studies_neg": int((st < 0).sum()),
                "median_rho_studies": st.median(), "p_wilcoxon_studies": wil(st),
                "frac_samples_sig_neg": float(((g.p < 0.05) & (g.rho < 0)).mean()),
                "frac_samples_sig_pos": float(((g.p < 0.05) & (g.rho > 0)).mean())})
T = pd.DataFrame(out)
for lvl in ("samples", "studies"):
    T[f"p_bh_{lvl}"] = np.nan
    for _, idx in T.groupby(["organism", "variant"]).groups.items():
        p = T.loc[idx, f"p_wilcoxon_{lvl}"]; ok = p.notna()
        T.loc[p[ok].index, f"p_bh_{lvl}"] = false_discovery_control(p[ok].values, method="bh")
T["metric"] = pd.Categorical(T.metric, DIST); T = T.sort_values(K).reset_index(drop=True)
p_out = f"{RES}/rho_significance.tsv"
T.to_csv(p_out, sep="\t", index=False, float_format="%.4g")
print(T.round(4).to_string())

git = lambda *a: subprocess.run(["git", "-C", ROOT, *a], capture_output=True, text=True).stdout.strip()
cq = json.load(open(f"{RES}/manifest.json"))
json.dump({"timestamp": datetime.datetime.now().isoformat(timespec="seconds"), "git_commit": git("rev-parse", "HEAD"),
           "script": os.path.abspath(__file__),
           "script_uncommitted_changes": bool(git("status", "--porcelain", "--", os.path.abspath(__file__))),
           "data_version": {**{org: {"unlabeled_run": o["unlabeled"], "studies": o["unlabeled_studies"]} for org, o in ORG.items()},
                            "reference": "whole_cortex", "ref_cells_per_type": 500, "cutoff": 0,
                            "confidence_qc_manifest_timestamp": cq["timestamp"], "confidence_qc_git_commit": cq["git_commit"]},
           "settings": {"min_cells": MIN_CELLS, "variants": VARIANTS, "metrics": DIST, "test": "scipy wilcoxon two-sided vs 0",
                        "bh_family": "organism x variant x level (samples or studies), 15 tests each",
                        "min_exact_two_sided_p": {"n=3": 0.25, "n=7": 0.015625}},
           "outputs": {p_out: sha(p_out)}, "inputs": INPUTS}, open(f"{RES}/rho_significance_manifest.json", "w"), indent=1)
