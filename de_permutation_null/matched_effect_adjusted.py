#!/usr/bin/env python
"""Matched vs mismatched cell type pairs, adjusted for cell abundance (sc-manuscript Figures 4E and S7B).

Run: PYTHONNOUSERSITE=1 /home/rschwartz/anaconda3/envs/scanpyenv/bin/python matched_effect_adjusted.py
For each (test, arm) of pairs.tsv, OLS of per-pair Spearman rho on matched (0/1), with standard errors clustered
by the first cell type of the pair (pairs.tsv celltype):
  unadjusted  rho ~ matched                              (coef = mean matched - mean mismatched rho)
  adjusted    rho ~ matched + la + lb + C(contrast)      la, lb = log10(median cells per donor + 1) of the two types
Adjusted means (emmeans-style marginal means of the adjusted model): predicted rho for matched and for mismatched
pairs at the mean la and lb of the arm's pairs, averaged with equal weight over contrasts; SE from the clustered
covariance of that linear combination, normal 95% CI (as the coefficient CIs).
Output rows (one per test, arm, model, group): group "matched - mismatched" holds the matched coefficient; groups
"matched" and "mismatched" with model "adjusted_mean" hold the marginal means; model "observed_mean" the raw means.
Cells per donor: CMC QC-masked pseudobulk cell counts (psychENCODE-reanalysis results_v2.1.2_limma/pseudobulks/
<scheme>/ct_pseudobulks/cell_counts.tsv), median n_kept over all CMC donors with zeros included, as support() in
psychENCODE-reanalysis/bin/de_agreement_vs_annotation.py; the author and pipeline-subclass values are asserted equal
to its celltype_summary.tsv. Pipeline class values are built the same way from pavlab_class.
Cell type of each side:
  labels/subclass            celltype = author type (author counts), compared_to = pipeline subclass (subclass counts)
  published/<arm>            celltype = published (Emani et al.) author type. The published cell counts are not
                             available, so its abundance is proxied by our CMC author-label count of the same author
                             type (names matched after lower-casing and dropping non-alphanumerics: L2.3.IT = L2.3_IT).
                             compared_to = our author type (author_labels), subclass label or class label.
Every pair must map; the script fails otherwise. Output: matched_effect_adjusted.tsv; adds its entry to manifest.json.
"""
import datetime, hashlib, json, os, re

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf

HERE = os.path.dirname(os.path.abspath(__file__))
REA = "/space/grp/rschwartz/rschwartz/psychENCODE-reanalysis/results_v2.1.2_limma"
COUNTS = {s: f"{REA}/pseudobulks/{d}/ct_pseudobulks/cell_counts.tsv"
          for s, d in [("author", "author"), ("subclass", "pavlab_subclass"), ("class", "pavlab_class")]}
SUMMARY = f"{REA}/de_agreement_vs_annotation/celltype_summary.tsv"
PAIRS = f"{HERE}/pairs.tsv"
STUDY = "CMC"


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def norm(s):
    return re.sub(r"[^a-z0-9]", "", str(s).lower())


def log_cells(path):
    """log10(median cells per donor + 1) per cell type, keyed by normalised name."""
    cc = pd.read_csv(path, sep="\t")
    wide = cc[cc["study"] == STUDY].pivot_table(index="sample", columns="ct", values="n_kept",
                                                aggfunc="sum").fillna(0)
    return {norm(k): v for k, v in np.log10(wide.median() + 1).items()}


def main():
    lc = {s: log_cells(p) for s, p in COUNTS.items()}
    # agree with the Figure 4 producer
    t = pd.read_csv(SUMMARY, sep="\t")
    for col, key, s in [("log10_author_median_cells", "ct_author", "author"),
                        ("log10_pipeline_median_cells", "pipeline_label", "subclass")]:
        d = np.array([lc[s][norm(k)] for k in t[key]]) - t[col].values
        assert np.allclose(d, 0, atol=1e-12), f"{s} cells per donor differ from celltype_summary.tsv"

    pairs = pd.read_csv(PAIRS, sep="\t")
    pairs["matched"] = pairs["matched"].astype(str) == "True"
    side_b = {("labels", "subclass"): "subclass", ("published", "author_labels"): "author",
              ("published", "pipeline_subclass"): "subclass", ("published", "pipeline_class"): "class"}
    rows = []
    for (test, arm), g in pairs.groupby(["test", "arm"], sort=False):
        g = g.copy()
        g["la"] = g["celltype"].map(lambda c: lc["author"].get(norm(c), np.nan))
        g["lb"] = g["compared_to"].map(lambda c: lc[side_b[(test, arm)]].get(norm(c), np.nan))
        miss = g.loc[g["la"].isna(), "celltype"].unique().tolist() + g.loc[g["lb"].isna(), "compared_to"].unique().tolist()
        assert not miss, f"{test}/{arm}: no cells per donor for {miss}"
        base = {"test": test, "arm": arm, "n_pairs": len(g), "n_matched": int(g["matched"].sum()),
                "n_clusters": g["celltype"].nunique()}
        for grp, v in (("matched", g.loc[g["matched"], "rho"]), ("mismatched", g.loc[~g["matched"], "rho"])):
            rows.append({**base, "model": "observed_mean", "group": grp, "estimate": v.mean()})
        for model, f in [("unadjusted", "rho ~ matched"), ("adjusted", "rho ~ matched + la + lb + C(contrast)")]:
            m = smf.ols(f, g).fit(cov_type="cluster", cov_kwds={"groups": g["celltype"]})
            k = "matched[T.True]"
            lo, hi = m.conf_int().loc[k]
            rows.append({**base, "model": model, "group": "matched - mismatched", "formula": f,
                         "estimate": m.params[k], "ci_low": lo, "ci_high": hi, "p": m.pvalues[k],
                         "coef_la": m.params.get("la", np.nan), "coef_lb": m.params.get("lb", np.nan)})
            if model != "adjusted":
                continue
            # marginal means: mean la, lb; contrast terms averaged over levels (reference level = 0)
            names = m.params.index
            levels = sorted(g["contrast"].unique())
            for grp, mv in (("matched", 1.0), ("mismatched", 0.0)):
                L = np.zeros(len(names))
                L[names.get_loc("Intercept")] = 1
                L[names.get_loc(k)] = mv
                L[names.get_loc("la")] = g["la"].mean()
                L[names.get_loc("lb")] = g["lb"].mean()
                for lev in levels[1:]:
                    L[names.get_loc(f"C(contrast)[T.{lev}]")] = 1 / len(levels)
                est = float(L @ m.params.values)
                se = float(np.sqrt(L @ m.cov_params().values @ L))
                rows.append({**base, "model": "adjusted_mean", "group": grp, "formula": f, "estimate": est,
                             "ci_low": est - 1.959964 * se, "ci_high": est + 1.959964 * se, "se": se})
    out = pd.DataFrame(rows)
    out.to_csv(f"{HERE}/matched_effect_adjusted.tsv", sep="\t", index=False, float_format="%.6g")
    print(out[["test", "arm", "model", "group", "estimate", "ci_low", "ci_high", "p", "n_pairs"]].round(4).to_string(index=False))

    man = json.load(open(f"{HERE}/manifest.json"))
    ins = [PAIRS, SUMMARY, *COUNTS.values()]
    man["matched_effect_adjusted"] = {
        "script": "de_permutation_null/matched_effect_adjusted.py", "script_sha256": sha(os.path.abspath(__file__)),
        "run_at": datetime.datetime.now().astimezone().isoformat(timespec="seconds"),
        "inputs": {p: {"sha256": sha(p), "mtime": datetime.datetime.fromtimestamp(os.path.getmtime(p)).isoformat()}
                   for p in ins},
        "outputs": {"matched_effect_adjusted.tsv": sha(f"{HERE}/matched_effect_adjusted.tsv")}}
    json.dump(man, open(f"{HERE}/manifest.json", "w"), indent=1)


if __name__ == "__main__":
    main()
