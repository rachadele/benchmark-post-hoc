"""Compare the published fits (H0 human, M0 mouse) with the refits (H2, M1) for every emmeans contrast
in Figure 2, and recompute the manuscript's human-minus-mouse scVI RF - Seurat F1 difference.

Uses only the saved tables in fits/*/files (no model objects, no refitting).

Outputs
  contrasts_compare.tsv     one row per contrast: base (H0/M0) vs refit (H2/M1) estimate, 95% CI, p, star
  species_difference.tsv    scVI RF - Seurat and scVI kNN - Seurat on the F1 scale per species and fit,
                            and the human-minus-mouse difference with a Wald CI (independent fits)

Contrast sets (panel / factor)
  2B method         method_emmeans_estimates (odds ratio, emmeans delta-method CI)
  2E reference      within-reference method contrasts from reference_method_emmeans_estimates
  2D subsampling, disease/treatment, sex, region match   <factor>_emmeans_estimates
  2A threshold      (a) cutoff main-effect coefficients = Seurat at each threshold vs 0 (odds ratio, Wald CI)
                    (b) method x cutoff emmeans (F1 with CI, no test), as drawn in 2A

Species difference: the manuscript number comes from sc-manuscript/documents/scvi_vs_seurat_species
(glmm_contrasts.R + study_weighted.py): per species, emmeans(~method, cutoff 0, subsample_ref 100) then
regrid() to F1, trt.vs.ctrl vs Seurat; then human - mouse with SE = sqrt(SE_h^2 + SE_m^2). We rebuild
the same quantity from the saved tables. The logit-scale covariance of the two method EMMs is recovered
exactly from the summary SEs and the contrast SE:
  var(eta_i) = (SE_resp_i / (p_i (1 - p_i)))^2,  var(eta_i - eta_j) = (SE_OR / OR)^2,
  cov = (var_i + var_j - var_ij) / 2;  F1 difference SE by the delta method (what regrid() does).
Mouse fits were pinned at subsample_ref 500, the manuscript analysis at 100. subsample_ref has no
interaction, so eta(100) = eta(500) + b_100; we shift both method EMMs by b_100 and add var(b_100) to
every element of the covariance (the covariance between b_100 and the EMMs is not saved and is set to 0;
it enters only through the difference of the two derivative terms, which is small). Validated on H0 and
M0 against the manuscript's exact emmeans output (columns check_*).
Usage: python -I contrasts_compare.py
"""
import os, json, numpy as np, pandas as pd
from scipy.stats import norm

HERE = os.path.dirname(os.path.abspath(__file__))
SCM = "/space/grp/rschwartz/rschwartz/sc-manuscript/documents/scvi_vs_seurat_species"
KEY = "subclass"
PAIRS = {"human": ("H0", "H2"), "mouse": ("M0", "M1")}
FACTOR_FILES = {"subsample_ref": "Subsampling", "disease_state": "Disease/Treatment", "treatment": "Disease/Treatment",
                "sex": "Sex", "region_match": "Region match"}


def stars(p):
    p = np.asarray(p, dtype=float)
    return np.where(np.isnan(p), "", np.select([p < 0.001, p < 0.01, p < 0.05], ["***", "**", "*"], "ns"))


def rd(fit, name):
    f = f"{HERE}/fits/{fit}/files/{name}.tsv"
    if not os.path.exists(f):
        return None
    t = pd.read_csv(f, sep="\t")
    return t[t.key == KEY] if "key" in t else t


def or_rows(t, panel, factor):
    r = t["odds.ratio"]
    se = t.SE / r
    return pd.DataFrame({"panel": panel, "factor": factor, "contrast": t.contrast.values, "scale": "odds_ratio",
                         "est": r.values, "lo": np.exp(np.log(r) - 1.96 * se).values,
                         "hi": np.exp(np.log(r) + 1.96 * se).values, "p": t["p.value"].values})


def fit_contrasts(fit):
    out = []
    out.append(or_rows(rd(fit, "method_emmeans_estimates"), "2B", "Method"))
    t = rd(fit, "reference_method_emmeans_estimates")
    a = t.contrast.str.extract(r"^\(?(.+?) (seurat|scvi_rf|scvi_knn)\)? / \(?(.+?) (seurat|scvi_rf|scvi_knn)\)?$")
    out.append(or_rows(t[(a[0] == a[2]).values], "2E", "Reference (method within reference)"))
    for f, lab in FACTOR_FILES.items():
        t = rd(fit, f"{f}_emmeans_estimates")
        if t is not None:
            out.append(or_rows(t, "2D", lab))
    c = rd(fit, "model_coefs")
    c = c[(c.effect == "fixed") & c.term.str.match(r"^cutoff[0-9.]+$")]
    out.append(pd.DataFrame({"panel": "2A", "factor": "Threshold (Seurat, cutoff vs 0)",
                             "contrast": c.term.str.replace("cutoff", "cutoff ") + " / cutoff 0",
                             "scale": "odds_ratio", "est": np.exp(c.estimate),
                             "lo": np.exp(c.estimate - 1.96 * c["std.error"]),
                             "hi": np.exp(c.estimate + 1.96 * c["std.error"]), "p": c["p.value"]}))
    m = rd(fit, "method_cutoff_effects")
    out.append(pd.DataFrame({"panel": "2A", "factor": "Threshold (F1 by method and cutoff)",
                             "contrast": m.method + " @ cutoff " + m.cutoff.astype(str), "scale": "F1",
                             "est": m.fit, "lo": m.lower, "hi": m.upper, "p": np.nan}))
    return pd.concat(out, ignore_index=True)


rows = []
for org, (b, r) in PAIRS.items():
    tb, tr = fit_contrasts(b), fit_contrasts(r)
    key = ["panel", "factor", "contrast", "scale"]
    m = tb.merge(tr, on=key, how="outer", suffixes=("_base", "_refit"))
    m.insert(0, "organism", org); m.insert(1, "base_fit", b); m.insert(2, "refit", r)
    m["star_base"], m["star_refit"] = stars(m.p_base), stars(m.p_refit)
    m["star_change"] = m.star_base != m.star_refit
    m["ci_width_ratio"] = (m.hi_refit - m.lo_refit) / (m.hi_base - m.lo_base)
    rows.append(m)
cc = pd.concat(rows, ignore_index=True)
cc.to_csv(f"{HERE}/contrasts_compare.tsv", sep="\t", index=False, float_format="%.6g")


# ---- species difference (scVI RF - Seurat, F1 scale, cutoff 0, subsample_ref 100) ----
def f1_diffs(fit, shift_to_100):
    s = rd(fit, "method_emmeans_summary").set_index("method")
    e = rd(fit, "method_emmeans_estimates").set_index("contrast")
    eta = np.log(s.response / (1 - s.response))
    v = (s.SE / (s.response * (1 - s.response))) ** 2
    add = 0.0
    if shift_to_100:
        c = rd(fit, "model_coefs").set_index("term").loc["subsample_ref100"]
        eta, add = eta + c.estimate, c["std.error"] ** 2
    out = {}
    for m in ("scvi_rf", "scvi_knn"):
        orr = e.loc[f"seurat / {m}"]
        vd = (orr.SE / orr["odds.ratio"]) ** 2
        cov = (v["seurat"] + v[m] - vd) / 2
        S = np.array([[v["seurat"] + add, cov + add], [cov + add, v[m] + add]])
        p = 1 / (1 + np.exp(-eta[["seurat", m]].values))
        g = np.array([-p[0] * (1 - p[0]), p[1] * (1 - p[1])])
        out[m] = (p[1] - p[0], float(np.sqrt(g @ S @ g)))
    return out


ms = {sp: pd.read_csv(f"{SCM}/glmm_contrasts_{sp}.tsv", sep="\t") for sp in ("hs", "mm")}
ms = {sp: t[t.scale == "f1_difference"].set_index("contrast") for sp, t in ms.items()}
sd = []
res = {"H0": f1_diffs("H0", False), "H2": f1_diffs("H2", False),
       "M0": f1_diffs("M0", True), "M1": f1_diffs("M1", True)}
for fit, d in res.items():
    sp = "hs" if fit.startswith("H") else "mm"
    for m, (est, se) in d.items():
        chk = ms[sp].loc[f"{m} - seurat"] if fit in ("H0", "M0") else None
        sd.append(dict(row="per_species", fit=fit, contrast=f"{m} - seurat", estimate=est, SE=se,
                       lo=est - 1.96 * se, hi=est + 1.96 * se, p=2 * norm.sf(abs(est / se)),
                       check_manuscript_estimate=None if chk is None else chk.estimate,
                       check_manuscript_SE=None if chk is None else chk.SE))
for h, mo, label in (("H0", "M0", "published (H0 - M0)"), ("H2", "M1", "refit (H2 - M1)")):
    for m in ("scvi_rf", "scvi_knn"):
        (eh, sh), (em, sm) = res[h][m], res[mo][m]
        est, se = eh - em, np.hypot(sh, sm)
        sd.append(dict(row="human_minus_mouse", fit=label, contrast=f"{m} - seurat", estimate=est, SE=se,
                       lo=est - 1.96 * se, hi=est + 1.96 * se, p=2 * norm.sf(abs(est / se))))
sd = pd.DataFrame(sd)
sd.to_csv(f"{HERE}/species_difference.tsv", sep="\t", index=False, float_format="%.6g")

print(sd.to_string())
x = cc[cc.star_change]
print(x[["organism", "panel", "factor", "contrast", "est_base", "lo_base", "hi_base", "star_base",
         "est_refit", "lo_refit", "hi_refit", "star_refit"]].to_string())
print(cc.groupby(["organism", "factor"]).ci_width_ratio.median().round(2).to_string())
