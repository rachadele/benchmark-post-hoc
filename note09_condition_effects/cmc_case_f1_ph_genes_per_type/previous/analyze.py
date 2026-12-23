"""Per-author-cell-type pH and agonal signatures in CMC and the case-vs-control macro F1 gap.
Same pseudobulk, filters, normalization, axis weights and OLS (HC3) models as ../cmc_case_f1_ph_genes/analyze.py,
but each author cell type is scored on its own. Per sample: log2 CPM of that type's pseudobulk, z-score each gene across
samples, signature = sum_g w_g z_g / sum_g |w_g|, scaled to unit SD. Then per group. BH across cell types within each
signature x outcome. Reads existing tables only; nothing upstream is re-run."""
import json, gzip
from pathlib import Path
import numpy as np, pandas as pd
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests
from scipy.stats import spearmanr, ttest_ind, mannwhitneyu
HERE = Path(__file__).resolve().parent
ROOT = Path("/space/grp/rschwartz/rschwartz")
PB = ROOT/"psychENCODE-reanalysis/results/author_submitted_true/class/experiment_pseudobulks/gemma/CMC/CMC_aggregated_gemma.tsv.gz"
AX = ROOT/"unfiltered-nuclei-celltype-loss/data/axes/axis_weights_pooled.tsv"
MI = ROOT/"benchmark-post-hoc/note09_condition_effects/cmc_case_f1_ph/per_sample_model_input.tsv"
GAP = ROOT/"benchmark-post-hoc/note09_condition_effects/cmc_case_f1/gap_decomposition.tsv"
CTF1 = ROOT/"benchmark-post-hoc/note09_condition_effects/cmc_case_f1/per_sample_celltype_metrics.tsv"
PRIOR = ROOT/"benchmark-post-hoc/note09_condition_effects/cmc_case_f1_ph_genes/linear_models_signature.tsv"
w = lambda d, n: d.to_csv(HERE/n, sep="\t", index=False, float_format="%.5g")

MINLIB = 1e5          # counts per type pseudobulk, as before
MIN_PER_GROUP = 20    # scored samples required in each of case and control (all 100 samples) to keep a type
AXES = {"ph_lowph": "ph_lowph_w", "agonal_slow": "agonal_slow_w"}
OUT = {"scvi_rf": "f1_scvi_rf", "scvi_knn": "f1_scvi_knn", "seurat": "f1_seurat", "all_config_mean": "f1_all_config_mean"}
# harmonized benchmark label -> author type in the pseudobulk (for the per-type F1 gap, item 6)
LAB2CT = {"L6 CT": "L6_CT", "SST": "Sst", "L6b": "L6b", "VIP": "Vip", "L5/6 NP": "L5.6_NP", "PAX6": "Pax6", "Microglia": "Micro",
          "Immune": "Immune", "Pericyte": "PC", "Chandelier": "Chandelier", "LAMP5": "Lamp5", "PVALB": "Pvalb", "SNCG": "Sncg",
          "Astrocyte": "Astro", "Oligodendrocyte": "Oligo", "OPC": "OPC", "L5 ET": "L5_ET", "VLMC": "VLMC", "Endothelial": "Endo", "SMC": "SMC"}

hdr = [l.strip() for l in gzip.open(PB, "rt") if l.startswith("#")][:12]
pb = pd.read_csv(PB, sep="\t", comment="#")
sym = pb.Sequence.str.extract(r"^(\S+) \[NCBI ID=(\d+)\]"); assert (sym[1].astype(int) == pb.Probe).all()
pb.index = sym[0].values
X = pb.drop(columns=["Probe", "Sequence"]).groupby(level=0).sum()
cols = pd.DataFrame([c.split("___")[0].split("...") for c in X.columns], columns=["sample", "ct"])

M = pd.read_csv(MI, sep="\t"); M["sample"] = M["query"].str.split(" ").str[-3:].str.join("_"); M = M.set_index("sample")
assert len(M) == 100 and set(M.index) == set(cols["sample"])
ax = pd.read_csv(AX, sep="\t", comment="#").set_index("gene")

# ---- cell-type inclusion
K = []
for ct in sorted(cols.ct.unique()):
    m = (cols.ct == ct).values; lib = pd.Series(X.loc[:, m].sum().values, index=cols["sample"][m].values)
    ok = lib[lib >= MINLIB].index
    n0, n1 = int((M.loc[ok, "case"] == 0).sum()), int((M.loc[ok, "case"] == 1).sum())
    n88 = M.loc[ok].dropna(subset=["pH", "PMI"]).case.value_counts()
    K.append(dict(cell_type=ct, pseudobulks=int(m.sum()), samples_ge_100k=len(ok), n_control=n0, n_case=n1,
                  n_control_88set=int(n88.get(0, 0)), n_case_88set=int(n88.get(1, 0)), kept=bool(min(n0, n1) >= MIN_PER_GROUP)))
K = pd.DataFrame(K); w(K, "celltype_inclusion.tsv")
KEEP = K[K.kept].cell_type.tolist()

# ---- signatures
gs, scores = [], {}
for ct in KEEP:
    m = (cols.ct == ct).values; C = X.loc[:, m]; C.columns = cols["sample"][m].values
    lib = C.sum(); C = C.loc[:, lib >= MINLIB]; lib = lib[lib >= MINLIB]; cpm = C/lib*1e6
    expr = (cpm >= 1).mean(axis=1) >= 0.5
    L = np.log2(cpm.loc[expr]+1); Z = L.sub(L.mean(1), axis=0).div(L.std(1, ddof=1), axis=0).dropna()
    for a, col in AXES.items():
        wt = ax[col].dropna(); gg = Z.index.intersection(wt.index)
        s = (Z.loc[gg].mul(wt[gg], axis=0)).sum()/wt[gg].abs().sum(); scores[(a, ct)] = s/s.std()
        gs.append(dict(cell_type=ct, axis=a, expressed=int(expr.sum()), matched=len(gg), samples_scored=C.shape[1],
                       median_library_size=float(lib.median()), min_library_size=float(lib.min())))
w(pd.DataFrame(gs), "gene_sets.tsv")
key = lambda a, ct: f"{a}__{ct}".replace(".", "_")
S = pd.DataFrame({key(a, ct): v for (a, ct), v in scores.items()}); V = M.join(S)
w(V.reset_index().drop(columns=["query"]), "per_sample_signature_per_type.tsv")

def bh(D, fam, pcols):
    for pc in pcols:
        D[pc+"_bh"] = np.nan
        for _, i in D.groupby(fam).groups.items():
            p = D.loc[i, pc]; ok = p.notna()
            if ok.any(): D.loc[p[ok].index, pc+"_bh"] = multipletests(p[ok], method="fdr_bh")[1]
    return D

# ---- (1)-(3) case vs control; Spearman with recorded pH and PMI
T = []
for (a, ct) in scores:
    s = key(a, ct); A, B = V.loc[V.case == 0, s].dropna(), V.loc[V.case == 1, s].dropna()
    d = B.mean()-A.mean(); se = np.sqrt(A.var()/len(A)+B.var()/len(B))
    row = dict(axis=a, cell_type=ct, n_control=len(A), n_case=len(B), diff_case_minus_control_sd=d, ci_lo=d-1.96*se, ci_hi=d+1.96*se,
               welch_p=ttest_ind(B, A, equal_var=False).pvalue, wilcoxon_p=mannwhitneyu(B, A).pvalue)
    for cov in ("pH", "PMI"):
        z = V[[s, cov]].dropna(); r, p = spearmanr(z[s], z[cov]); row.update({f"rho_{cov}": r, f"p_{cov}": p, f"n_{cov}": len(z)})
    T.append(row)
T = bh(pd.DataFrame(T), "axis", ["welch_p", "wilcoxon_p", "p_pH", "p_PMI"]); w(T, "signature_tests_per_type.tsv")

# ---- (4) macro F1 models on the 88-sample set (plausible pH and PMI), restricted to samples scored for the type
idx88 = V.dropna(subset=["pH", "PMI"]).index
Mo = []
for meth, y in OUT.items():
    for (a, ct) in scores:
        s = key(a, ct); D = V.loc[idx88].dropna(subset=[s])
        u0 = smf.ols(f"{y} ~ case", D).fit().params["case"]; p0 = smf.ols(f"{y} ~ case+PMI", D).fit().params["case"]
        for k, rhs in (("sig", f"+{s}"), ("PMI+sig", f"+PMI+{s}")):
            f = smf.ols(f"{y} ~ case{rhs}", D).fit(cov_type="HC3"); ci = f.conf_int().loc["case"]
            Mo.append(dict(method=meth, axis=a, cell_type=ct, model=k, n=int(f.nobs), n_case=int(D.case.sum()), case_coef=f.params["case"],
                           ci_lo=ci[0], ci_hi=ci[1], case_p=f.pvalues["case"], sig_coef=f.params[s], sig_p=f.pvalues[s],
                           case_coef_unadjusted_same_rows=u0, pct_gap_removed=100*(1-f.params["case"]/u0),
                           pct_gap_removed_PMI_only_same_rows=100*(1-p0/u0)))
Mo = bh(pd.DataFrame(Mo), ["method", "axis", "model"], ["sig_p"]); w(Mo, "linear_models_per_type.tsv")

# ---- (6) per-type F1 gap for the types with the largest within-type F1 contribution
G = pd.read_csv(GAP, sep="\t")
top = G.sort_values("within_type", ascending=False).groupby("method").head(5)            # top five per classifier
TARGET = sorted(set(top.label)); tgt = pd.DataFrame(dict(label=TARGET, author_type=[LAB2CT[l] for l in TARGET]))
tgt["testable"] = tgt.author_type.isin(KEEP)
tgt = tgt.merge(G.groupby("label").within_type.mean().rename("mean_within_type_contribution").reset_index())
w(tgt.sort_values("mean_within_type_contribution", ascending=False), "per_type_gap_targets.tsv")
CF = pd.read_csv(CTF1, sep="\t"); CF["sample"] = CF["query"].str.split(" ").str[-3:].str.join("_")
Pt = []
for _, t in tgt[tgt.testable].iterrows():
    for meth in ("scvi_rf", "scvi_knn", "seurat"):
        F = CF[(CF.method == meth) & (CF.label == t.label)].set_index("sample")[["f1", "support"]]
        for a in AXES:
            s = key(a, t.author_type); D = V.loc[idx88, ["case", "PMI", s]].join(F, how="inner").dropna()
            u = smf.ols("f1 ~ case", D).fit(cov_type="HC3")
            for k, rhs in (("unadjusted", ""), ("PMI", "+PMI"), ("sig", f"+{s}"), ("PMI+sig", f"+PMI+{s}")):
                f = smf.ols(f"f1 ~ case{rhs}", D).fit(cov_type="HC3"); ci = f.conf_int().loc["case"]
                Pt.append(dict(label=t.label, author_type=t.author_type, method=meth, axis=a, model=k, n=int(f.nobs), n_case=int(D.case.sum()),
                               median_support=float(D.support.median()), case_coef=f.params["case"], ci_lo=ci[0], ci_hi=ci[1], case_p=f.pvalues["case"],
                               sig_coef=f.params.get(s), sig_p=f.pvalues.get(s), pct_gap_removed=100*(1-f.params["case"]/u.params["case"])))
Pt = bh(pd.DataFrame(Pt), ["method", "axis", "model"], ["sig_p"]); w(Pt, "per_type_f1_gap_models.tsv")

# ---- test count
ntest = dict(signatures=len(scores), cell_types_kept=len(KEEP), group_and_correlation_tests=int(T.shape[0]*3),
             macro_f1_signature_tests=int(Mo.shape[0]), per_type_f1_signature_tests=int(Pt.sig_p.notna().sum()))
ntest["total_primary_tests"] = ntest["group_and_correlation_tests"]+ntest["macro_f1_signature_tests"]+ntest["per_type_f1_signature_tests"]
prior = pd.read_csv(PRIOR, sep="\t").query("samples=='complete_pH_PMI_88' and model in ['unadjusted','PMI']")
nums = dict(gemma_header=hdr, min_library=MINLIB, min_per_group=MIN_PER_GROUP, kept=KEEP, dropped=K[~K.kept].cell_type.tolist(), tests=ntest,
            prior_88_unadjusted_and_PMI=prior[["method", "model", "case_coef", "pct_gap_removed"]].to_dict("records"),
            group_tests_min_bh={a: float(d.welch_p_bh.min()) for a, d in T.groupby("axis")},
            rho_pH_median={a: float(d.rho_pH.median()) for a, d in T.groupby("axis")},
            pct_gap_removed_range={f"{m}|{a}|{k}": [float(d.pct_gap_removed.min()), float(d.pct_gap_removed.max())] for (m, a, k), d in Mo.groupby(["method", "axis", "model"])},
            macro_sig_bh_lt_0_05=Mo[Mo.sig_p_bh < 0.05][["method", "axis", "cell_type", "model", "sig_coef", "sig_p", "sig_p_bh", "pct_gap_removed"]].to_dict("records"),
            per_type_sig_bh_lt_0_05=Pt[Pt.sig_p_bh < 0.05][["label", "method", "axis", "model", "sig_coef", "sig_p", "sig_p_bh", "pct_gap_removed"]].to_dict("records"))
json.dump(nums, open(HERE/"report_numbers.json", "w"), indent=1, default=float)
print(json.dumps(ntest)); print("done")
