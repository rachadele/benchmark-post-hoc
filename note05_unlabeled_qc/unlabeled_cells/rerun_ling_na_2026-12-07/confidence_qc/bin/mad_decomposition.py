#!/usr/bin/env python
"""Is the human rho of confidence with the combined MAD distance (Figure S4E) set by % mito? Decomposes d_combined.

Run: PYTHONNOUSERSITE=1 /home/rschwartz/anaconda3/envs/scanpyenv/bin/python bin/mad_decomposition.py
Cells as in Figure S4E (bin/confidence_qc.py, scope "all"): the human Note 5 run (sources.ORG unlabeled), its three studies
with author-unlabeled cells, variants labeled_unlabeled_run (labeled cells only) and with_unlabeled (plus the sample's
author-unlabeled cells); samples with at least MIN_CELLS cells. Distances from results/homo_sapiens/cell_qc/cell_qc.tsv.gz
(bin/cell_qc.py): d_umi and d_genes two-sided, d_mito upper side only, d_resid (genes-vs-counts residual),
d_combined = cutoff-normalized max of the four, max(d_umi/5, d_genes/5, d_mito/20, d_resid/5) (2026-12-09); the
shares below are computed on the normalized distances, and d_no_mito = max(d_umi/5, d_genes/5, d_resid/5).
Per sample: the share of cells whose d_combined is set by each distance (ties split equally among the tied distances),
Spearman rho of confidence with d_umi, d_genes, d_mito, d_resid, d_combined and with d_no_mito = max(d_umi, d_genes, d_resid).
Per study: median over samples. Per classifier and variant: median over studies (no pooling of cells).
rho for d_umi, d_genes, d_mito, d_resid and d_combined is checked against results/homo_sapiens/confidence_qc/rho_by_study.tsv.
Writes, in results/homo_sapiens/confidence_qc/: mad_decomposition_by_sample.tsv, mad_decomposition_by_study.tsv,
mad_decomposition_summary.tsv and mad_decomposition_manifest.json (sha256, data_version, timestamp, git commit).
"""
import datetime, hashlib, json, os, subprocess, sys
import numpy as np, pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sources import ORG, METHODS, pred_files  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ORGN = "homo_sapiens"
OD = f"{ROOT}/results/{ORGN}/confidence_qc"
MIN_CELLS = 20  # as confidence_qc.py
DIST = ["d_umi", "d_genes", "d_mito", "d_resid"]
VARIANTS = ["labeled_unlabeled_run", "with_unlabeled"]
INPUTS = {}


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()


def rho(x, y):  # as confidence_qc.py
    from scipy.stats import spearmanr
    ok = np.isfinite(x) & np.isfinite(y)
    if ok.sum() < 3 or np.ptp(x[ok]) == 0 or np.ptp(y[ok]) == 0: return np.nan
    return spearmanr(x[ok], y[ok]).statistic


qcf = f"{ROOT}/results/{ORGN}/cell_qc/cell_qc.tsv.gz"; INPUTS[qcf] = sha(qcf)
qc = pd.read_csv(qcf, sep="\t", dtype={"sample_id": str, "cell_id": str})[["sample_id", "cell_id"] + DIST + ["d_combined"]]
# verify the combined rule against the stored column
CUTV = np.array([5, 5, 20, 5], float)  # DIST order: umi, genes, mito, resid
assert np.allclose(np.nanmax(qc[DIST].values / CUTV, axis=1), qc.d_combined, rtol=1e-5, equal_nan=True)
qc["d_no_mito"] = (qc[["d_umi", "d_genes", "d_resid"]] / [5, 5, 5]).max(axis=1)

rows = []
for m in METHODS:
    for st in ORG[ORGN]["unlabeled_studies"]:
        fr = []
        for f in pred_files(ORGN, "unlabeled", m, st):
            INPUTS[f] = sha(f)
            fr.append(pd.read_csv(f, sep="\t", dtype={"sample_id": str, "cell_id": str},
                                  usecols=["author_unlabeled", "sample_id", "cell_id", "confidence"]))
        d0 = pd.concat(fr, ignore_index=True)
        d0["author_unlabeled"] = d0.author_unlabeled.astype(str) == "True"
        for v in VARIANTS:
            d = d0[~d0.author_unlabeled] if v == "labeled_unlabeled_run" else d0
            n0 = len(d)
            d = d.merge(qc, on=["sample_id", "cell_id"], how="inner")
            assert len(d) == n0, (m, st, v)
            for sid, s in d.groupby("sample_id"):
                if len(s) < MIN_CELLS: continue
                D = s[DIST].values.astype(float) / CUTV
                mx = np.nanmax(D, axis=1)
                tie = (D == mx[:, None])  # NaN never equals; inf == inf counts as a tie
                share = (tie / tie.sum(axis=1, keepdims=True)).mean(axis=0)
                conf = s.confidence.values
                r = {"organism": ORGN, "method": m, "variant": v, "study": st, "sample_id": sid, "n_cells": len(s),
                     "n_unlabeled": int(s.author_unlabeled.sum()), "frac_tied": float((tie.sum(axis=1) > 1).mean()),
                     **{f"share_{k}": share[i] for i, k in enumerate(DIST)},
                     **{f"rho_{k}": rho(conf, s[k].values.astype(float)) for k in DIST + ["d_combined", "d_no_mito"]}}
                rows.append(r)
    print(m, flush=True)

S = pd.DataFrame(rows)
VAL = [c for c in S.columns if c.startswith(("share_", "rho_", "frac_"))]
K = ["organism", "method", "variant"]
B = S.groupby(K + ["study"])[VAL].median().reset_index().merge(
    S.groupby(K + ["study"]).size().rename("n_samples").reset_index(), on=K + ["study"])
T = B.groupby(K)[VAL].median().reset_index().assign(n_studies=B.groupby(K).size().values)

# check per-distance rho against confidence_qc.py's rho_by_study.tsv (same cells, same samples)
ref = pd.read_csv(f"{OD}/rho_by_study.tsv", sep="\t")
INPUTS[f"{OD}/rho_by_study.tsv"] = sha(f"{OD}/rho_by_study.tsv")
ref = ref[(ref.scope == "all") & ref.variant.isin(VARIANTS)]
for k in DIST + ["d_combined"]:
    x = B.merge(ref[ref.metric == k], on=K + ["study"])
    assert len(x) == len(B) and np.allclose(x[f"rho_{k}"], x.median_rho, atol=1e-3), k

outs = {}
for name, df in (("by_sample", S), ("by_study", B), ("summary", T)):
    p = f"{OD}/mad_decomposition_{name}.tsv"
    df.to_csv(p, sep="\t", index=False, float_format="%.4g"); outs[p] = sha(p)
print(T.round(3).to_string())

git = lambda *x: subprocess.run(["git", "-C", ROOT, *x], capture_output=True, text=True).stdout.strip()
cq = json.load(open(f"{ROOT}/results/manifest.json"))
json.dump({"timestamp": datetime.datetime.now().isoformat(timespec="seconds"), "git_commit": git("rev-parse", "HEAD"),
           "script": os.path.abspath(__file__),
           "script_uncommitted_changes": bool(git("status", "--porcelain", "--", os.path.abspath(__file__))),
           "data_version": {"organism": ORGN, "unlabeled_run": ORG[ORGN]["unlabeled"], "reference": "whole_cortex",
                            "ref_cells_per_type": 500, "cutoff": 0, "confidence_qc_manifest_timestamp": cq["timestamp"],
                            "confidence_qc_git_commit": cq["git_commit"]},
           "settings": {"min_cells": MIN_CELLS, "variants": VARIANTS, "studies": ORG[ORGN]["unlabeled_studies"],
                        "combined_rule": "max(d_umi/5 two-sided, d_genes/5 two-sided, d_mito/20 upper only, d_resid/5); ties split equally"},
           "outputs": outs, "inputs": INPUTS}, open(f"{OD}/mad_decomposition_manifest.json", "w"), indent=1)
