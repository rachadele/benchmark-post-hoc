"""Expression-based pH (and agonal) signature per CMC sample and the case-vs-control macro F1 gap.
Per sample: sum Gemma pseudobulk counts over author cell types (all, neurons, glia), log2 CPM, z-score each gene
across samples, signature = sum_g w_g z_g / sum_g |w_g|. Then per group. coef = case - control. OLS with HC3.
Reads existing tables only; the benchmark and pipelines are not re-run."""
import hashlib, json, re, gzip, datetime as dt
from pathlib import Path
import numpy as np, pandas as pd
import statsmodels.formula.api as smf
from statsmodels.stats.power import TTestIndPower
from scipy.stats import spearmanr, ttest_ind, mannwhitneyu
HERE = Path(__file__).resolve().parent
ROOT = Path("/space/grp/rschwartz/rschwartz")
PB = ROOT/"psychENCODE-reanalysis/results/author_submitted_true/class/experiment_pseudobulks/gemma/CMC/CMC_aggregated_gemma.tsv.gz"
AX = ROOT/"unfiltered-nuclei-celltype-loss/data/axes/axis_weights_pooled.tsv"
MI = ROOT/"benchmark-post-hoc/note09_condition_effects/cmc_case_f1_ph/per_sample_model_input.tsv"   # case, pH (plausible), PMI, four F1 outcomes; 100 samples
PHT = ROOT/"benchmark-post-hoc/note09_condition_effects/cmc_case_f1_ph/ph_tests.tsv"
w = lambda d, n: d.to_csv(HERE/n, sep="\t", index=False, float_format="%.5g")
def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()

NEURON = {"L5_IT","L2.3_IT","L6_IT_Car3","L4_IT","Pvalb","L6_IT","L5_ET","L6b","Sst","L5.6_NP","Lamp5","Chandelier","Vip",
          "Lamp5_Lhx6","Sncg","L6_CT","Pax6","Sst_Chodl"}
GLIA = {"Astro","Oligo","OPC","Micro"}           # vascular and immune types (Endo, VLMC, PC, SMC, Immune) only in "all"
hdr = [l for l in gzip.open(PB, "rt") if l.startswith("#")][:12]
pb = pd.read_csv(PB, sep="\t", comment="#")
sym = pb.Sequence.str.extract(r"^(\S+) \[NCBI ID=(\d+)\]")
assert (sym[1].astype(int) == pb.Probe).all()
pb.index = sym[0].values
X = pb.drop(columns=["Probe", "Sequence"])
cols = pd.DataFrame([c.split("___")[0].split("...") for c in X.columns], columns=["sample", "ct"])
assert set(cols.ct) <= NEURON | GLIA | {"Endo","VLMC","PC","SMC","Immune"}, set(cols.ct)
dup = X.index.duplicated(keep=False)
X = X.groupby(level=0).sum()                     # a few symbols map to >1 NCBI id: sum them
groups = {"all": None, "neurons": NEURON, "glia": GLIA}
PS = {g: X.T.groupby(cols["sample"].values if s is None else cols["sample"].where(cols.ct.isin(s)).values).sum().T for g, s in groups.items()}

M = pd.read_csv(MI, sep="\t")
M["sample"] = M["query"].str.split(" ").str[-3:].str.join("_")    # "CMC 1203011 CMC MSSM 192" -> CMC_MSSM_192
M = M.set_index("sample"); assert len(M) == 100 and set(M.index) == set(PS["all"].columns)

MINLIB = 1e5                                     # counts; samples below this for a pseudobulk get no score for it
ax = pd.read_csv(AX, sep="\t", comment="#").set_index("gene")
AXES = {"ph_lowph": "ph_lowph_w", "agonal_slow": "agonal_slow_w"}
gs, scores = [], {}
for g, C in PS.items():
    C = C[M.index]
    lib = C.sum(); C = C.loc[:, lib >= MINLIB]; lib = lib[lib >= MINLIB]; cpm = C/lib*1e6   # drop near-empty sub-pseudobulks
    expr = (cpm >= 1).mean(axis=1) >= 0.5          # CPM >= 1 in at least half of samples
    L = np.log2(cpm.loc[expr]+1)
    Z = L.sub(L.mean(1), axis=0).div(L.std(1, ddof=1), axis=0).dropna()
    for a, col in AXES.items():
        wt = ax[col].dropna(); gg = Z.index.intersection(wt.index)
        s = (Z.loc[gg].mul(wt[gg], axis=0)).sum()/wt[gg].abs().sum()
        # sensitivity: top 100 genes up and top 100 down at the axis' positive end, unweighted mean z difference
        wr = wt[gg].sort_values(); s_top = Z.loc[wr.index[-100:]].mean()-Z.loc[wr.index[:100]].mean()
        scores[f"{a}_{g}"] = s/s.std(); scores[f"{a}_{g}_top100"] = s_top/s_top.std()
        gs.append(dict(pseudobulk=g, axis=a, genes_in_pseudobulk=len(C), expressed=int(expr.sum()), axis_genes=len(wt),
                       matched=len(gg), samples_scored=C.shape[1], samples_below_min_library=int(100-C.shape[1]), pos_weight=int((wt[gg] > 0).sum()), neg_weight=int((wt[gg] < 0).sum()),
                       median_library_size=float(lib.median()), min_library_size=float(lib.min())))
S = pd.DataFrame(scores); V = M.join(S)
w(pd.DataFrame(gs), "gene_sets.tsv")
w(V.reset_index().drop(columns=["query"]), "per_sample_signature.tsv")
SIG = list(scores)

# ---- (1) case vs control; (2) correlation with recorded pH and PMI
T = []
for s in SIG:
    a, b = V.loc[V.case == 0, s].dropna(), V.loc[V.case == 1, s].dropna(); d = b.mean()-a.mean(); se = np.sqrt(a.var()/len(a)+b.var()/len(b))
    row = dict(signature=s, n_control=len(a), n_case=len(b), diff_case_minus_control_sd=d, ci_lo=d-1.96*se, ci_hi=d+1.96*se,
               welch_p=ttest_ind(b, a, equal_var=False).pvalue, wilcoxon_p=mannwhitneyu(b, a).pvalue)
    for cov in ("pH", "PMI"):
        z = V[[s, cov]].dropna(); r, p = spearmanr(z[s], z[cov]); row.update({f"rho_{cov}": r, f"p_{cov}": p, f"n_{cov}": len(z)})
        zc = z[V.loc[z.index].case == 0]; r, p = spearmanr(zc[s], zc[cov]); row.update({f"rho_{cov}_controls": r, f"p_{cov}_controls": p})
        f = smf.ols(f"{s} ~ {cov} + case", V.loc[z.index]).fit(cov_type="HC3"); row.update({f"{cov}_coef_adj_case": f.params[cov], f"{cov}_p_adj_case": f.pvalues[cov]})
    T.append(row)
w(pd.DataFrame(T), "signature_tests.tsv")

# ---- recorded pH power note (two-sided alpha 0.05, 80% power, Welch-equivalent effect size from pooled SD)
ph = pd.read_csv(PHT, sep="\t").query("variable == 'pH' and ph_values == 'plausible_only'").iloc[0]
P = []
for lab, n0, n1 in (("91 samples (all recorded pH)", 49, 42), ("89 samples (plausible pH)", int(ph.n_control), int(ph.n_case))):
    sd = np.sqrt(((ph.n_control-1)*ph.sd_control**2+(ph.n_case-1)*ph.sd_case**2)/(ph.n_control+ph.n_case-2))
    dz = TTestIndPower().solve_power(nobs1=n0, ratio=n1/n0, alpha=0.05, power=0.8)
    P.append(dict(sample_set=lab, n_control=n0, n_case=n1, pooled_sd_plausible=sd, min_detectable_d=dz, min_detectable_pH_units=dz*sd,
                  observed_diff=ph.diff_case_minus_control, observed_ci_lo=ph.ci_lo, observed_ci_hi=ph.ci_hi))
w(pd.DataFrame(P), "ph_power.tsv")

# ---- (3) F1 models
OUT = {"scvi_rf": "f1_scvi_rf", "scvi_knn": "f1_scvi_knn", "seurat": "f1_seurat", "all_config_mean": "f1_all_config_mean"}
SETS = {"complete_pH_PMI_88": V.dropna(subset=["pH", "PMI"]).index, "all_with_PMI": V.dropna(subset=["PMI"]).index, "all_100": V.index}
Mo = []
for meth, y in OUT.items():
    for smp, idx in SETS.items():
        mods = {"unadjusted": ""}
        if smp != "all_100": mods["PMI"] = "+PMI"
        for s in SIG:
            mods[f"{s}"] = f"+{s}"
            if smp != "all_100": mods[f"PMI+{s}"] = f"+PMI+{s}"
        for k, rhs in mods.items():
            D = V.loc[idx].dropna(subset=[c for c in SIG if c in rhs.split("+")])
            f = smf.ols(f"{y} ~ case{rhs}", D).fit(cov_type="HC3"); ci = f.conf_int().loc["case"]
            u0 = smf.ols(f"{y} ~ case", D).fit().params["case"]          # unadjusted on the same rows
            p0 = smf.ols(f"{y} ~ case+PMI", D).fit().params["case"] if "PMI" in rhs else np.nan   # PMI only, same rows
            sg = rhs.split("+")[-1] if k not in ("unadjusted", "PMI") else None
            Mo.append(dict(method=meth, samples=smp, model=k, n=int(f.nobs), case_coef=f.params["case"], ci_lo=ci[0], ci_hi=ci[1], p=f.pvalues["case"],
                           PMI_coef=f.params.get("PMI"), PMI_p=f.pvalues.get("PMI"), sig_coef=f.params.get(sg) if sg else None,
                           sig_p=f.pvalues.get(sg) if sg else None, r2=f.rsquared, case_coef_unadjusted_same_rows=u0,
                           pct_gap_removed=100*(1-f.params["case"]/u0), pct_gap_removed_PMI_only_same_rows=100*(1-p0/u0)))
Mo = pd.DataFrame(Mo)
w(Mo, "linear_models_signature.tsv")
# check: 88-sample unadjusted and PMI coefficients equal cmc_case_f1_ph/linear_models_ph.tsv
old = pd.read_csv(ROOT/"benchmark-post-hoc/note09_condition_effects/cmc_case_f1_ph/linear_models_ph.tsv", sep="\t").query("ph_values=='plausible_only' and samples=='complete_pH_PMI' and model in ['unadjusted','PMI']")
chk = old.merge(Mo[Mo.samples == "complete_pH_PMI_88"], on=["method", "model"])
assert len(chk) == 8 and np.allclose(chk.case_coef_x, chk.case_coef_y, atol=1e-5), chk
print("reproduced 8 prior 88-sample coefficients")

nums = dict(n_samples=len(V), symbols_with_multiple_ncbi_ids=int(dup.sum()), gemma_header=[h.strip() for h in hdr],
            gene_sets=gs, signature_tests=T, ph_power=P,
            models=Mo[["method", "samples", "model", "n", "case_coef", "ci_lo", "ci_hi", "p", "sig_coef", "sig_p", "pct_gap_removed"]].to_dict("records"))
json.dump(nums, open(HERE/"report_numbers.json", "w"), indent=1, default=float)
print("done")
