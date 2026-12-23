"""Case x PMI interaction on per-sample macro F1 (88 samples with PMI and plausible pH).
Same OLS (HC3) and sample set as linear_models_depth.tsv. Outputs pmi_interaction.tsv (aggregate coefficients only)."""
import pandas as pd, statsmodels.formula.api as smf
m = pd.read_csv("per_sample_metrics.tsv", sep="\t")
c = pd.read_csv("per_sample_covariates.tsv", sep="\t")
d = m.merge(c, on="query", suffixes=("_m", ""))
d = d[d["PMI"].notna() & d["pH"].between(5, 8)].copy()
d["PMI_c"] = d["PMI"] - d["PMI"].mean()
rows = []
forms = {"PMI": "case * PMI_c",
         "depth+PMI": "case * PMI_c + log_umi",
         "depth+donor": "case * PMI_c + log_umi + pct_mito + age + male + pH + european"}
for meth, g in d.groupby("method_x" if "method_x" in d else "method"):
    for name, f in forms.items():
        fit = smf.ols("macro_f1 ~ " + f, data=g).fit(cov_type="HC3")
        for term in ["case", "PMI_c", "case:PMI_c"]:
            rows.append(dict(method=meth, model=name, n=int(fit.nobs), term=term, coef=fit.params[term],
                             ci_lo=fit.conf_int().loc[term, 0], ci_hi=fit.conf_int().loc[term, 1], p=fit.pvalues[term]))
r = pd.DataFrame(rows)
r.to_csv("pmi_interaction.tsv", sep="\t", index=False)
print(r[r.term == "case:PMI_c"].round(4).to_string(index=False))
