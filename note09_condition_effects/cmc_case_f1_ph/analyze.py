"""Brain pH and the CMC case-vs-control macro F1 gap. Per sample, then per group. coef = case - control.
Reads existing per-sample tables only; no cells are re-extracted and the benchmark is not re-run."""
import hashlib, json, datetime as dt
from pathlib import Path
import numpy as np, pandas as pd
import statsmodels.formula.api as smf
from scipy.stats import mannwhitneyu, ttest_ind, spearmanr
HERE = Path(__file__).resolve().parent
ROOT = Path("/space/grp/rschwartz/rschwartz")
PRIOR = ROOT/"benchmark-post-hoc/note09_condition_effects/cmc_case_f1"
CELLS = PRIOR/"cells.parquet"                    # pH, PMI, disease carried from Gemma sample metadata into the prediction tables
MET = PRIOR/"per_sample_metrics.tsv"             # deployed setting: aggregated ref, 500 cells/type, cutoff 0
ALLC = ROOT/"benchmark-post-hoc/note09_condition_effects/condition_effects_all_configs/c_sample_mean_f1.tsv"
IND = ROOT/"psychENCODE-reanalysis/gemma/metadata/CMC_sample_meta.tsv"   # independent Gemma download, cross-check only
OLD = PRIOR/"linear_models.tsv"
w = lambda d, n: d.to_csv(HERE/n, sep="\t", index=False, float_format="%.5g")
def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()

c = pd.read_parquet(CELLS, columns=["query", "sample_id", "pH", "pmi", "disease"])
assert c.groupby("query")[["pH", "pmi", "disease"]].nunique(dropna=False).max().max() == 1
meta = c.drop_duplicates("query").set_index("query")
V = pd.DataFrame(dict(case=(meta.disease == "Schizophrenia").astype(int), pH_raw=meta.pH.astype(float), PMI=meta.pmi.astype(float)))
ind = pd.read_csv(IND, sep="\t").set_index("sample_id")
ind_ph = ind.pH.reindex(meta.sample_id.astype(int)).values
agree = np.isclose(ind_ph, V.pH_raw.values, equal_nan=True)
print("pH agrees with independent Gemma download:", int(agree.sum()), "of", len(V))
bad = V.pH_raw.notna() & ~V.pH_raw.between(5, 8)
V["pH"] = V.pH_raw.where(~bad)
print("implausible pH (outside 5-8):", int(bad.sum()), "by group", bad.groupby(V.case).sum().to_dict())

S = pd.read_csv(MET, sep="\t")
for m in ("scvi_rf", "scvi_knn", "seurat"): V[f"f1_{m}"] = S[S.method == m].set_index("query").macro_f1
A = pd.read_csv(ALLC, sep="\t").query("study == 'CMC'").set_index("query")
assert len(A) == 100 and ((A.condition != "control").astype(int).reindex(V.index) == V.case).all()
V["f1_all_config_mean"] = A.macro_f1
assert V.filter(like="f1_").notna().all().all()
w(V.reset_index(), "per_sample_model_input.tsv")

# ---- availability and pH by group
av = []
for k, col in (("pH, plausible only", "pH"), ("pH, all values", "pH_raw"), ("PMI", "PMI")):
    av.append(dict(variable=k, n=int(V[col].notna().sum()), n_control=int(V.loc[V.case == 0, col].notna().sum()), n_case=int(V.loc[V.case == 1, col].notna().sum())))
for k, cols in (("pH + PMI, plausible pH", ["pH", "PMI"]), ("pH + PMI, all pH", ["pH_raw", "PMI"])):
    ok = V[cols].notna().all(axis=1); av.append(dict(variable=k, n=int(ok.sum()), n_control=int((ok & (V.case == 0)).sum()), n_case=int((ok & (V.case == 1)).sum())))
av.append(dict(variable="pH outside 5-8 (excluded)", n=int(bad.sum()), n_control=int((bad & (V.case == 0)).sum()), n_case=int((bad & (V.case == 1)).sum())))
w(pd.DataFrame(av), "availability.tsv")
T = []
for k, col in (("plausible_only", "pH"), ("all_values", "pH_raw"), ("plausible_only_PMI", "PMI")):
    a, b = V.loc[V.case == 0, col].dropna(), V.loc[V.case == 1, col].dropna()
    d = b.mean()-a.mean(); se = np.sqrt(a.var()/len(a)+b.var()/len(b))
    T.append(dict(variable=col if col != "pH_raw" else "pH", ph_values=k.replace("_PMI", ""), n_control=len(a), n_case=len(b), mean_control=a.mean(), sd_control=a.std(), mean_case=b.mean(), sd_case=b.std(),
                  diff_case_minus_control=d, ci_lo=d-1.96*se, ci_hi=d+1.96*se, welch_p=ttest_ind(b, a, equal_var=False).pvalue, wilcoxon_p=mannwhitneyu(b, a).pvalue))
for k, col in (("plausible_only", "pH"), ("all_values", "pH_raw")):
    z = V[[col, "PMI"]].dropna(); r, p = spearmanr(z[col], z.PMI)
    T.append(dict(variable="spearman_pH_PMI", ph_values=k, n_control=int((V.loc[z.index].case == 0).sum()), n_case=int((V.loc[z.index].case == 1).sum()), diff_case_minus_control=r, welch_p=p))
w(pd.DataFrame(T), "ph_tests.tsv")

# ---- linear models, same form as cmc_case_f1/linear_models.tsv: OLS, HC3, y ~ case + covariates
mods = {"unadjusted": "", "pH": "+pH", "PMI": "+PMI", "pH+PMI": "+pH+PMI"}
OUT = {"scvi_rf": "f1_scvi_rf", "scvi_knn": "f1_scvi_knn", "seurat": "f1_seurat", "all_config_mean": "f1_all_config_mean"}
Mo = []
for phv, phcol in (("plausible_only", "pH"), ("all_values", "pH_raw")):
    Z = V.assign(pH=V[phcol])
    sets = {"complete_pH_PMI": Z.dropna(subset=["pH", "PMI"]).index, "all_with_pH": Z.dropna(subset=["pH"]).index}
    for meth, y in OUT.items():
        for smp, idx in sets.items():
            for k_, rhs in mods.items():
                if smp == "all_with_pH" and k_ not in ("unadjusted", "pH"): continue
                f = smf.ols(f"{y} ~ case{rhs}", Z.loc[idx]).fit(cov_type="HC3"); ci = f.conf_int().loc["case"]
                Mo.append(dict(ph_values=phv, method=meth, samples=smp, model=k_, n=int(f.nobs), case_coef=f.params["case"], ci_lo=ci[0], ci_hi=ci[1], p=f.pvalues["case"],
                               pH_coef=f.params.get("pH"), pH_p=f.pvalues.get("pH"), PMI_coef=f.params.get("PMI"), PMI_p=f.pvalues.get("PMI"), r2=f.rsquared))
Mo = pd.DataFrame(Mo)
u = Mo[Mo.model == "unadjusted"].set_index(["ph_values", "method", "samples"]).case_coef
Mo["pct_gap_removed"] = 100*(1-Mo.case_coef.values/u.reindex(pd.MultiIndex.from_frame(Mo[["ph_values", "method", "samples"]])).values)
w(Mo, "linear_models_ph.tsv")

# ---- check against the prior run (plausible pH, complete cases, macro F1)
old = pd.read_csv(OLD, sep="\t").query("outcome == 'macro_f1' and samples == 'complete_cases' and model in ['unadjusted', 'pH', 'PMI']")
new = Mo.query("ph_values == 'plausible_only' and samples == 'complete_pH_PMI' and method != 'all_config_mean'")
chk = old.merge(new, on=["method", "model"], suffixes=("_old", "_new"))
assert len(chk) == 9 and np.allclose(chk.case_coef_old, chk.case_coef_new, atol=1e-5) and (chk.n_old == chk.n_new).all(), chk
print("reproduced 9 prior linear_models.tsv coefficients")

nums = dict(n_samples=len(V), n_ph_any=int(V.pH_raw.notna().sum()), n_ph_excluded=int(bad.sum()), n_ph_agree_independent=int(agree.sum()),
            ph_tests=pd.DataFrame(T).to_dict("records"), availability=av,
            models=Mo[["ph_values", "method", "samples", "model", "n", "case_coef", "ci_lo", "ci_hi", "p", "pct_gap_removed"]].to_dict("records"))
json.dump(nums, open(HERE/"report_numbers.json", "w"), indent=1, default=float)

ins = [CELLS, MET, ALLC, IND, OLD]
outs = ["availability.tsv", "ph_tests.tsv", "linear_models_ph.tsv", "report_numbers.json", "per_sample_model_input.tsv", "analyze.py", "run.sh"]
ts = lambda p: dt.datetime.fromtimestamp(p.stat().st_mtime).astimezone().isoformat(timespec="seconds")
man = dict(created=dt.datetime.now().astimezone().isoformat(timespec="seconds"),
           data_version="CMC deployed setting from relabel-author-markers-2026-11-20 (via cmc_case_f1); all-configuration means from condition_effects_all_configs",
           python="/home/rschwartz/anaconda3/envs/scanpyenv/bin/python -I",
           inputs={str(p): dict(sha256=sha(p), modified=ts(p)) for p in ins},
           outputs={n: dict(sha256=sha(HERE/n), modified=ts(HERE/n)) for n in outs})
json.dump(man, open(HERE/"manifest.json", "w"), indent=1)
print("done")
