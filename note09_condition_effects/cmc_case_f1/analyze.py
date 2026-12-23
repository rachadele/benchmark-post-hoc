"""Why is CMC per-sample subclass macro F1 lower in schizophrenia? Per sample first, then per group. diff = control - case."""
import json
from pathlib import Path
import numpy as np, pandas as pd
import statsmodels.formula.api as smf
from scipy.stats import mannwhitneyu, spearmanr
from sklearn.metrics import precision_recall_fscore_support as prfs
from statsmodels.stats.multitest import multipletests
HERE = Path(__file__).resolve().parent
ROOT = Path("/space/grp/rschwartz/rschwartz")
METHODS = ["scvi_rf", "scvi_knn", "seurat"]; SEED = 42; NPERM = 10000
CTA = ROOT/"get_gemma_data.nf/all_homo_sapiens_samples/cell_type_assignments/CMC.celltypes.tsv"
MAP = ROOT/"annotation-benchmark/meta/relabel_homo_sapiens/CMC_relabel.tsv"
rng = np.random.default_rng(SEED)
w = lambda d, n: d.to_csv(HERE/n, sep="\t", index=False, float_format="%.5g")

def cmp(d, col, **tag):
    a, b = d.loc[d.case == 0, col].dropna().values, d.loc[d.case == 1, col].dropna().values
    r = dict(tag, variable=col, n_control=len(a), n_case=len(b))
    if min(len(a), len(b)) < 3: return r
    U, p = mannwhitneyu(a, b); sp = np.sqrt(((len(a)-1)*a.var(ddof=1)+(len(b)-1)*b.var(ddof=1))/(len(a)+len(b)-2))
    d_ = a.mean()-b.mean(); se = np.sqrt(a.var(ddof=1)/len(a)+b.var(ddof=1)/len(b))
    return dict(r, mean_control=a.mean(), mean_case=b.mean(), diff=d_, ci_lo=d_-1.96*se, ci_hi=d_+1.96*se,
                cohens_d=d_/sp if sp > 0 else np.nan, cliffs_delta=2*U/(len(a)*len(b))-1, p=p)
def bh(d, by=None):
    d = d.copy(); d["p_adj"] = np.nan
    for _, i in ([(0, d.index)] if by is None else d.groupby(by).groups.items()):
        j = [k for k in i if pd.notna(d.at[k, "p"])]
        if j: d.loc[j, "p_adj"] = multipletests(d.loc[j, "p"], method="fdr_bh")[1]
    return d

c = pd.read_parquet(HERE/"cells.parquet")
for k in ("subclass", "predicted_subclass"): c[k] = c[k].astype(str)
pub = pd.read_csv(ROOT/"benchmark-post-hoc/note09_condition_effects/condition_effects_all_configs/a_sample_f1.tsv", sep="\t").query("study=='CMC'")
c["case"] = (c.disease == "Schizophrenia").astype(int)
meta = c.drop_duplicates("query").set_index("query")
# case labels against an independent Gemma download; implausible pH (outside 5-8) set to missing
ind = pd.read_csv(ROOT/"psychENCODE-reanalysis/gemma/metadata/CMC_sample_meta.tsv", sep="\t").set_index("sample_id")
dis = ind.Disorder.reindex(meta.sample_id.astype(int)).str.lower(); assert dis.notna().all()
print("Disorder values", dis.unique()); assert ((dis != "control").astype(int).values == meta.case.values).all(), "case labels disagree"
bad = meta.pH.notna() & ~meta.pH.between(5, 8); print("implausible pH set to missing:", bad.groupby(meta.case).sum().to_dict()); meta.loc[bad, "pH"] = np.nan
# ---- per sample x type metrics, reproduce published macro F1
L, S = [], []
for (m, q), g in c.groupby(["method", "query"]):
    labs = sorted(g.subclass.unique()); P, R, F, N = prfs(g.subclass, g.predicted_subclass, labels=labs, zero_division=np.nan)
    L += [dict(method=m, query=q, label=l, f1=f, precision=p, recall=r, support=n) for l, p, r, f, n in zip(labs, P, R, F, N)]
    big = N >= 5; ok = g.subclass == g.predicted_subclass
    S.append(dict(method=m, query=q, macro_f1=F.mean(), macro_recall=R.mean(), macro_precision=np.nanmean(P),
        macro_f1_support_ge5=F[big].mean(), macro_f1_support_ge3=F[N >= 3].mean(), accuracy=ok.mean(), n_types=len(labs), n_types_support_1=(N == 1).sum(),
        n_types_support_le2=(N <= 2).sum(), n_types_f1_zero=(F == 0).sum(), confidence=g.confidence.mean(),
        confidence_correct=g.confidence[ok].mean(), confidence_wrong=g.confidence[~ok].mean(), frac_conf_lt_05=(g.confidence < .5).mean()))
L, S = pd.DataFrame(L), pd.DataFrame(S)
x = S.merge(pub[["query", "method", "macro_f1", "condition"]], on=["query", "method"], suffixes=("", "_pub"))
assert len(x) == 300
dev = (x.macro_f1-x.macro_f1_pub).abs(); print("max |recomputed - published| macro F1", dev.max(), "n>1e-4:", (dev > 1e-4).sum())
if (dev > 1e-4).any(): print(x.loc[dev > 1e-4, ["method", "macro_f1", "macro_f1_pub"]].head())
assert dev.max() < 1e-4
assert ((x.condition != "control").astype(int).values == x["query"].map(meta.case).values).all()
for d in (L, S): d["case"] = d["query"].map(meta.case)
# ---- 0 overall metrics
O = bh(pd.DataFrame([cmp(d, v, method=m) for m, d in S.groupby("method") for v in
     ["macro_f1", "macro_recall", "macro_precision", "macro_f1_support_ge3", "macro_f1_support_ge5", "accuracy", "n_types_f1_zero"]]), "method"); w(O, "overall_metrics.tsv")
# ---- 1 per type and decomposition
T = bh(pd.DataFrame([cmp(d, v, method=m, label=l) for (m, l), d in L.groupby(["method", "label"]) for v in ["f1", "recall", "precision"]]), ["method", "variable"]); w(T, "celltype_tests.tsv")
D = []
for m, d in L.groupby("method"):
    d = d.assign(wt=1/d.groupby("query").label.transform("size")); ng = d.groupby("case")["query"].nunique()
    W = d.pivot_table(index="label", columns="case", values="wt", aggfunc="sum", fill_value=0)/ng
    X = d.assign(wf=d.wt*d.f1).pivot_table(index="label", columns="case", values="wf", aggfunc="sum", fill_value=0)/ng
    Fm = X/W; Fm = Fm.apply(lambda r: r.fillna(r.mean()), axis=1); ref = X.sum().mean()
    o = pd.DataFrame(dict(method=m, label=W.index, prevalence_control=(W[0]).values, prevalence_case=W[1].values, f1_control=Fm[0].values, f1_case=Fm[1].values,
        within_type=(W.mean(axis=1)*(Fm[0]-Fm[1])).values, presence=((W[0]-W[1])*(Fm.mean(axis=1)-ref)).values))
    o["total"] = o.within_type+o.presence; gap = S[(S.method == m)].groupby("case").macro_f1.mean(); assert abs(o.total.sum()-(gap[0]-gap[1])) < 1e-9
    D.append(o)
D = pd.concat(D).rename(columns=dict(prevalence_control="weight_control", prevalence_case="weight_case")); w(D, "gap_decomposition.tsv")
# support-stratified F1 (mean per sample, then group)
L["support_bin"] = pd.cut(L.support, [0, 1, 4, 9, 100], labels=["1", "2-4", "5-9", ">=10"]).astype(str)
B = L.groupby(["method", "query", "case", "support_bin"]).agg(f1=("f1", "mean"), n_types=("f1", "size")).reset_index()
SB = pd.DataFrame([cmp(d, "f1", method=m, support_bin=b) for (m, b), d in B.groupby(["method", "support_bin"])]); w(bh(SB), "f1_by_support.tsv")
# ---- confusions: per sample, fraction of a type's cells given each other label, and errors per 100 cells
e = c[c.subclass != c.predicted_subclass]
n = c.groupby(["method", "query", "subclass"]).size().rename("n_type")
k = e.groupby(["method", "query", "subclass", "predicted_subclass"]).size().rename("n").reset_index()
C = []
for (m, a, b), g in k.groupby(["method", "subclass", "predicted_subclass"]):
    base = n.loc[m].xs(a, level="subclass"); z = g.set_index("query").n.reindex(base.index).fillna(0)
    d = pd.DataFrame(dict(frac=z/base, case=base.index.map(meta.case)))
    per100 = g.set_index("query").n.reindex(meta.index).fillna(0)
    C.append(dict(cmp(d, "frac", method=m, author=a, predicted=b), errors_per_sample_control=per100[meta.case == 0].mean(), errors_per_sample_case=per100[meta.case == 1].mean()))
C = pd.DataFrame(C); C["errors_diff"] = C.errors_per_sample_control-C.errors_per_sample_case; C = bh(C, "method"); w(C, "confusions.tsv")
# ---- 2 composition: scored 100 cells and full samples
r = c[c.method == "scvi_rf"]
p100 = r.groupby(["query", "subclass"]).size().unstack(fill_value=0)
full = pd.read_csv(CTA, sep="\t", usecols=["sample_id", "cell_type"]); mp = pd.read_csv(MAP, sep="\t").set_index("cell_type").subclass
full["subclass"] = full.cell_type.map(mp); print("unmapped author cells", full.cell_type[full.subclass.isna()].value_counts(dropna=False).to_dict())
nall = full.groupby("sample_id").size(); full = full.dropna(subset=["subclass"])
sid = meta.sample_id.astype(int); assert set(sid) <= set(nall.index)
pf = full.groupby(["sample_id", "subclass"]).size().unstack(fill_value=0).reindex(sid.values); pf.index = sid.index
K = []
for s_, t in (("scored_100", p100), ("full_sample", pf)):
    t = 100*t.div(t.sum(axis=1), axis=0)
    K += [cmp(t.assign(case=meta.case), l, source=s_) for l in t.columns]
K = bh(pd.DataFrame(K), "source"); w(K, "composition_tests.tsv")
# ---- per-sample covariates
rf = r.groupby("query")
V = pd.DataFrame(dict(case=meta.case, n_cells_full=nall.reindex(sid.values).values, median_umi=rf.total_counts.median(), median_genes=rf.n_genes_by_counts.median(),
    pct_mito=rf.pct_counts_mito.median(), doublet_score=rf.doublet_score.mean(), frac_qc_outlier=rf.total_outlier.mean(),
    pH=meta.pH, PMI=meta.pmi, age=pd.to_numeric(meta.age.str.replace("+", "", regex=False)), male=(meta.sex == "male").astype(int), european=(meta.ethnicity == "EUR").astype(int)))
ty = S[S.method == "scvi_rf"].set_index("query"); V = V.join(ty[["n_types", "n_types_support_1", "n_types_support_le2"]])
frac = 100*p100.div(p100.sum(axis=1), axis=0); neu = [t for t in frac if t in ("L2/3-6 IT", "L5 ET", "L5/6 NP", "L6 CT", "L6b", "PVALB", "SST", "VIP", "LAMP5", "SNCG", "PAX6", "Chandelier")]
V["pct_neurons"] = frac[neu].sum(axis=1); V["log_umi"] = np.log2(V.median_umi); V["log_cells"] = np.log2(V.n_cells_full)
QV = bh(pd.DataFrame([cmp(V, v) for v in V.columns if v not in ("case", "log_umi", "log_cells")]))
QV["n_missing"] = [int(V[v].isna().sum()) for v in QV.variable]; w(QV, "covariate_tests.tsv")
co = []
for m in METHODS:
    y = S[S.method == m].set_index("query").macro_f1
    for v in V.columns.drop(["case", "log_umi", "log_cells"]):
        z = pd.concat([y, V[v], V.case], axis=1).dropna(); r1, p1 = spearmanr(z.macro_f1, z[v]); co.append(dict(method=m, variable=v, n=len(z), rho=r1, p=p1,
            rho_control=spearmanr(z[z.case == 0].macro_f1, z[z.case == 0][v])[0], rho_case=spearmanr(z[z.case == 1].macro_f1, z[z.case == 1][v])[0]))
w(bh(pd.DataFrame(co), "method"), "f1_covariate_correlation.tsv")
# ---- linear models. coef = case - control
mods = {"unadjusted": "", "PMI": "+PMI", "pH": "+pH", "age+sex": "+age+male", "umi": "+log_umi", "doublet": "+doublet_score", "qc": "+log_umi+pct_mito", "donor": "+age+male+PMI+pH+european", "composition": "+n_types+n_types_support_le2+pct_neurons",
        "qc+donor": "+log_umi+pct_mito+age+male+PMI+pH+european", "all": "+log_umi+pct_mito+age+male+PMI+pH+european+n_types+n_types_support_le2+pct_neurons"}
cc = V.dropna(subset=["PMI", "pH"]).index; Mo = []
for m in METHODS:
    Z = V.join(S[S.method == m].set_index("query")[["macro_f1", "accuracy", "confidence"]])
    for y in ("macro_f1", "accuracy", "confidence"):
        for smp, idx in (("all_samples", V.index), ("complete_cases", cc)):
            for k_, rhs in mods.items():
                if smp == "all_samples" and ("PMI" in rhs): continue
                f = smf.ols(f"{y} ~ case{rhs}", Z.loc[idx]).fit(cov_type="HC3"); ci = f.conf_int().loc["case"]
                Mo.append(dict(method=m, outcome=y, samples=smp, model=k_, n=int(f.nobs), case_coef=f.params["case"], ci_lo=ci[0], ci_hi=ci[1], p=f.pvalues["case"], r2=f.rsquared))
Mo = pd.DataFrame(Mo); w(Mo, "linear_models.tsv")
# ---- composition-only expectation: mean F1 of (label, support bin) over both groups, applied to each sample
E = []
for m, d in L.groupby("method"):
    q = d.assign(exp=d.groupby(["label", "support_bin"]).f1.transform("mean"), exp_ctrl=d.label.map(d[d.case == 0].groupby("label").f1.mean()))
    q = q.groupby(["query", "case"])[["f1", "exp"]].mean().reset_index(); q["residual"] = q.f1-q.exp
    E += [cmp(q, v, method=m) for v in ("f1", "exp", "residual")]
w(pd.DataFrame(E), "composition_expected_f1.tsv")
# ---- permutation within method, and removing one type at a time
R = []
for m in METHODS:
    d = S[S.method == m]; y, g = d.macro_f1.values, d.case.values; ob = y[g == 0].mean()-y[g == 1].mean()
    pr = np.array([(lambda h: y[h == 0].mean()-y[h == 1].mean())(rng.permutation(g)) for _ in range(NPERM)])
    R.append(dict(method=m, dropped="none", diff=ob, p_perm=(1+(abs(pr) >= abs(ob)).sum())/(NPERM+1)))
    for l in sorted(L.label.unique()):
        z = L[(L.method == m) & (L.label != l)].groupby(["query", "case"]).f1.mean().reset_index(); t = cmp(z, "f1"); R.append(dict(method=m, dropped=l, diff=t["diff"], p_wilcoxon=t["p"]))
w(pd.DataFrame(R), "leave_one_type_out.tsv")
# ---- 4 confidence
H = [cmp(d, v, method=m, label="all") for m, d in S.groupby("method") for v in ["confidence", "confidence_correct", "confidence_wrong", "frac_conf_lt_05"]]
ct = c.groupby(["method", "query", "case", "subclass"]).confidence.mean().reset_index()
H += [cmp(d, "confidence", method=m, label=l) for (m, l), d in ct.groupby(["method", "subclass"])]
w(bh(pd.DataFrame(H), "method"), "confidence_tests.tsv")
w(S, "per_sample_metrics.tsv"); w(L, "per_sample_celltype_metrics.tsv"); w(V.reset_index(), "per_sample_covariates.tsv")

# ---- PMI: F1 difference within PMI strata, PMI slope within each group
P = V[["case", "PMI"]].dropna(); cut = P.PMI.median(); G = []
for m in METHODS:
    z = P.join(S[S.method == m].set_index("query")[["macro_f1", "accuracy"]])
    for y in ("macro_f1", "accuracy"):
        for nme, d in (("PMI<=median", z[z.PMI <= cut]), ("PMI>median", z[z.PMI > cut])): G.append(cmp(d, y, method=m, stratum=nme))
        for g_, d in z.groupby("case"):
            rr, pp = spearmanr(d.PMI, d[y]); G.append(dict(method=m, stratum=f"rho_PMI_case{g_}", variable=y, n_case=len(d), diff=rr, p=pp))
w(pd.DataFrame(G), "pmi_strata.tsv")
# ---- outliers: median, and trimming the k lowest-F1 samples of each group
Q = []
for m, d in S.groupby("method"):
    for k_ in (0, 3, 5, 10):
        t = d[d.groupby("case").macro_f1.rank(method="first") > k_]; Q.append(dict(cmp(t, "macro_f1", method=m, n_lowest_removed_per_group=k_), median_control=t[t.case == 0].macro_f1.median(), median_case=t[t.case == 1].macro_f1.median()))
w(pd.DataFrame(Q), "trimmed.tsv")
# ---- do all three classifiers agree with each other but not with the author label? where do errors fall?
a = c.pivot(index=["query", "case", "cell_id"], columns="method", values=["predicted_subclass", "subclass", "predicted_family"])
fam = c.drop_duplicates("cell_id").set_index(["query", "cell_id"]).family.astype(str)
assert (a["subclass"].nunique(axis=1) == 1).all()
pp_, au = a["predicted_subclass"], a["subclass"]["scvi_rf"]; same = pp_.nunique(axis=1) == 1
nw = pp_.ne(au, axis=0).sum(axis=1)
A = pd.DataFrame(dict(all3_agree_not_author=100*(same & (pp_["scvi_rf"] != au)), all3_differ_from_author=100*(nw == 3), one_or_two_differ=100*nw.between(1, 2)))
f_ = fam.reindex(pd.MultiIndex.from_arrays([a.index.get_level_values(0), a.index.get_level_values(2)])).values
pfam = a["predicted_family"]["scvi_rf"].astype(str).values; er = (pp_["scvi_rf"] != au).values
A["rf_error_within_family"] = 100*(er & (pfam == f_)); A["rf_error_across_family"] = 100*(er & (pfam != f_))
A = A.groupby(level=["query", "case"]).mean().reset_index(); w(bh(pd.DataFrame([cmp(A, v) for v in A.columns[2:]])), "error_kinds.tsv")
# ---- depth within cell type: mean over a sample's cells of log2(UMI) minus the type mean (type mean = mean of sample means)
u = r.assign(lu=np.log2(r.total_counts), lg=np.log2(r.n_genes_by_counts))
st = u.groupby(["query", "case", "subclass"]).agg(lu=("lu", "mean"), lg=("lg", "mean"), mito=("pct_counts_mito", "mean")).reset_index()
DT = [cmp(d, v, label=l) for l, d in st.groupby("subclass") for v in ("lu", "lg", "mito")]
for v in ("lu", "lg"): u[v+"_dev"] = u[v]-u.subclass.map(st.groupby("subclass")[v].mean())
V["umi_within_type"] = u.groupby("query").lu_dev.mean(); V["genes_within_type"] = u.groupby("query").lg_dev.mean()
DT += [cmp(V, v, label="all types, composition-adjusted") for v in ("umi_within_type", "genes_within_type")]
w(bh(pd.DataFrame(DT), "variable"), "depth_within_type.tsv")
M2 = []; full_rhs = "+umi_within_type+pct_mito+age+male+PMI+pH+european+n_types+n_types_support_le2+pct_neurons"
sets = {"unadjusted": "", "depth": "+umi_within_type", "depth+PMI": "+umi_within_type+PMI", "neurons": "+pct_neurons", "depth+neurons": "+umi_within_type+pct_neurons",
        "depth+neurons+PMI": "+umi_within_type+pct_neurons+PMI", "depth+donor": "+umi_within_type+pct_mito+age+male+PMI+pH+european", "all_within_type_depth": full_rhs}
cc = V.dropna(subset=["PMI", "pH"]).index
for m in METHODS:
    Z = V.join(S[S.method == m].set_index("query")[["macro_f1", "accuracy"]])
    for y in ("macro_f1", "accuracy"):
        for smp, idx in (("all_samples", V.index), ("complete_cases", cc)):
            for k_, rhs in sets.items():
                if smp == "all_samples" and "PMI" in rhs: continue
                f = smf.ols(f"{y} ~ case{rhs}", Z.loc[idx]).fit(cov_type="HC3"); ci = f.conf_int().loc["case"]
                M2.append(dict(method=m, outcome=y, samples=smp, model=k_, n=int(f.nobs), case_coef=f.params["case"], ci_lo=ci[0], ci_hi=ci[1], p=f.pvalues["case"],
                    depth_coef=f.params.get("umi_within_type"), depth_p=f.pvalues.get("umi_within_type"), pct_neurons_coef=f.params.get("pct_neurons"), PMI_coef=f.params.get("PMI"), PMI_p=f.pvalues.get("PMI"), r2=f.rsquared))
w(pd.DataFrame(M2), "linear_models_depth.tsv")
q = V.dropna(subset=["PMI"]); print("rho(PMI, depth within type)", spearmanr(q.PMI, q.umi_within_type), {g: spearmanr(d.PMI, d.umi_within_type)[0] for g, d in q.groupby("case")})
w(V.reset_index(), "per_sample_covariates.tsv")
