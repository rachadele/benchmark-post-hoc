"""Per-analysis-unit pH and agonal signatures in CMC and the case-vs-control macro F1 gap.
Units come from units.py (analysis_units.tsv): every author type that meets the count threshold alone, plus merged units
for sparse types, so no type is dropped. Same pseudobulk, filters, normalization, axis weights and OLS (HC3) models as
../cmc_case_f1_ph_genes/analyze.py. Per sample: sum the unit's author-type pseudobulks, drop < 100,000 counts, log2 CPM,
z-score each gene across samples, signature = sum_g w_g z_g / sum_g |w_g|, scaled to unit SD. Then per group.
BH across units within signature x outcome x classifier x model. Also a glia reconciliation (prior glial composite,
leave-one-out composites, glial units) with adjustment for neuron proportion. Reads existing tables only."""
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
UNITS = HERE/"analysis_units.tsv"
w = lambda d, n: d.to_csv(HERE/n, sep="\t", index=False, float_format="%.5g")

MINLIB = 1e5
AXES = {"ph_lowph": "ph_lowph_w", "agonal_slow": "agonal_slow_w"}
OUT = {"scvi_rf": "f1_scvi_rf", "scvi_knn": "f1_scvi_knn", "seurat": "f1_seurat", "all_config_mean": "f1_all_config_mean"}
NEURON_FAM = {"GABAergic", "Glutamatergic"}
MIN_IMPERFECT = 5     # per-unit F1 models need >= 5 samples with F1 < 1

hdr = [l.strip() for l in gzip.open(PB, "rt") if l.startswith("#")][:12]
pb = pd.read_csv(PB, sep="\t", comment="#")
sym = pb.Sequence.str.extract(r"^(\S+) \[NCBI ID=(\d+)\]"); assert (sym[1].astype(int) == pb.Probe).all()
pb.index = sym[0].values
X = pb.drop(columns=["Probe", "Sequence"]).groupby(level=0).sum()
cols = pd.DataFrame([c.split("___")[0].split("...") for c in X.columns], columns=["sample", "ct"])

M = pd.read_csv(MI, sep="\t"); M["sample"] = M["query"].str.split(" ").str[-3:].str.join("_"); M = M.set_index("sample")
assert len(M) == 100 and set(M.index) == set(cols["sample"])
ax = pd.read_csv(AX, sep="\t", comment="#").set_index("gene")
U = pd.read_csv(UNITS, sep="\t"); assert set(U.cell_type) == set(cols.ct) and U.cell_type.is_unique
UNIT_MEM = {u: sorted(d.cell_type) if not d.overlaps_standalone.any() else d.unit_members.iloc[0].split("+") for u, d in U.groupby("unit")}
SUB = dict(zip(U.cell_type, U.subclass)); STANDALONE_SUB = set(U.loc[U.level == "alone", "subclass"])
ORDER = U.drop_duplicates("unit").unit.tolist()
key = lambda a, u: "s_" + a + "__" + "".join(c if c.isalnum() else "_" for c in u)

# ---- composition: neuron proportion per sample (cells evaluated, from label support; and pseudobulk count share)
CF = pd.read_csv(CTF1, sep="\t"); CF["sample"] = CF["query"].str.split(" ").str[-3:].str.join("_")
fam = pd.read_csv(ROOT/"annotation-benchmark/meta/census_map/subclass_hierarchy_human.tsv", sep="\t").set_index("subclass")["global"].to_dict()
c1 = CF[CF.method == "scvi_rf"].copy(); c1["neuron"] = c1.label.map(fam).isin(NEURON_FAM); assert c1.label.map(fam).notna().sum() + (c1.label == "Immune").sum() == len(c1)
M["neuron_prop"] = c1.assign(ns=c1.support*c1.neuron).groupby("sample").ns.sum()/c1.groupby("sample").support.sum()
lib_ct = pd.DataFrame(dict(sample=cols["sample"], ct=cols.ct, lib=X.sum().values)).pivot(index="sample", columns="ct", values="lib").fillna(0)
neur_ct = [c for c in lib_ct.columns if fam.get(SUB[c]) in NEURON_FAM]
M["neuron_prop_counts"] = lib_ct[neur_ct].sum(1)/lib_ct.sum(1)


def score(members):
    m = cols.ct.isin(members).values; C = X.loc[:, m].T.groupby(cols["sample"][m].values).sum().T
    lib = C.sum(); C = C.loc[:, lib >= MINLIB]; lib = lib[lib >= MINLIB]; cpm = C/lib*1e6
    expr = (cpm >= 1).mean(axis=1) >= 0.5
    L = np.log2(cpm.loc[expr]+1); Z = L.sub(L.mean(1), axis=0).div(L.std(1, ddof=1), axis=0).dropna()
    out, info = {}, []
    for a, col in AXES.items():
        wt = ax[col].dropna(); gg = Z.index.intersection(wt.index)
        s = (Z.loc[gg].mul(wt[gg], axis=0)).sum()/wt[gg].abs().sum(); out[a] = s/s.std()
        info.append(dict(axis=a, expressed=int(expr.sum()), matched=len(gg), samples_scored=C.shape[1],
                         median_library_size=float(lib.median()), min_library_size=float(lib.min())))
    return out, info


def bh(D, fam_, pcols):
    for pc in pcols:
        D[pc+"_bh"] = np.nan
        for _, i in D.groupby(fam_).groups.items():
            p = D.loc[i, pc]; ok = p.notna()
            if ok.any(): D.loc[p[ok].index, pc+"_bh"] = multipletests(p[ok], method="fdr_bh")[1]
    return D


# ---- signatures per unit
gs, scores = [], {}
for u in ORDER:
    sc, info = score(UNIT_MEM[u])
    for a in AXES: scores[(a, u)] = sc[a]
    for r in info: gs.append(dict(unit=u, members="+".join(UNIT_MEM[u]), **r))
share = lib_ct[UNIT_MEM["sparse non-neuron"]]; share = (share.div(share.sum(1), axis=0))
gsd = pd.DataFrame(gs); w(gsd, "gene_sets.tsv")
S = pd.DataFrame({key(a, u): v for (a, u), v in scores.items()}); V = M.join(S)
w(V.reset_index().drop(columns=["query"]), "per_sample_signature_per_type.tsv")

# ---- (1)-(3) case vs control; Spearman with recorded pH and PMI
T = []
for (a, u) in scores:
    s = key(a, u); A, B = V.loc[V.case == 0, s].dropna(), V.loc[V.case == 1, s].dropna()
    d = B.mean()-A.mean(); se = np.sqrt(A.var()/len(A)+B.var()/len(B))
    row = dict(axis=a, unit=u, n_control=len(A), n_case=len(B), diff_case_minus_control_sd=d, ci_lo=d-1.96*se, ci_hi=d+1.96*se,
               welch_p=ttest_ind(B, A, equal_var=False).pvalue, wilcoxon_p=mannwhitneyu(B, A).pvalue)
    for cov in ("pH", "PMI"):
        z = V[[s, cov]].dropna(); r, p = spearmanr(z[s], z[cov]); row.update({f"rho_{cov}": r, f"p_{cov}": p, f"n_{cov}": len(z)})
    T.append(row)
T = bh(pd.DataFrame(T), "axis", ["welch_p", "wilcoxon_p", "p_pH", "p_PMI"]); w(T, "signature_tests_per_type.tsv")

# ---- (4) macro F1 models on the 88-sample set (plausible pH and PMI), restricted to samples scored for the unit
idx88 = V.dropna(subset=["pH", "PMI"]).index


def macro_models(Vx, sigs, extra_models=()):
    rows = []
    for meth, y in OUT.items():
        for (a, u) in sigs:
            s = key(a, u); D = Vx.loc[idx88].dropna(subset=[s])
            u0 = smf.ols(f"{y} ~ case", D).fit().params["case"]; p0 = smf.ols(f"{y} ~ case+PMI", D).fit().params["case"]
            for k, rhs in (("sig", f"+{s}"), ("PMI+sig", f"+PMI+{s}")) + tuple((k, r.format(s=s)) for k, r in extra_models):
                f = smf.ols(f"{y} ~ case{rhs}", D).fit(cov_type="HC3"); ci = f.conf_int().loc["case"]
                rows.append(dict(method=meth, axis=a, unit=u, model=k, n=int(f.nobs), n_case=int(D.case.sum()), case_coef=f.params["case"],
                                 ci_lo=ci[0], ci_hi=ci[1], case_p=f.pvalues["case"], sig_coef=f.params[s], sig_p=f.pvalues[s],
                                 case_coef_unadjusted_same_rows=u0, pct_gap_removed=100*(1-f.params["case"]/u0),
                                 pct_gap_removed_PMI_only_same_rows=100*(1-p0/u0)))
    return pd.DataFrame(rows)


Mo = bh(macro_models(V, scores), ["method", "axis", "model"], ["sig_p"]); w(Mo, "linear_models_per_type.tsv")

# ---- (6) per-unit F1: support-weighted F1 over the unit's benchmark labels
#      disjoint merged units exclude labels shared with a standalone type (e.g. SST for Sst_Chodl); overlapping units keep all.
UL = {}
for u in ORDER:
    subs = {SUB[c] for c in UNIT_MEM[u]}
    ov = U.loc[U.unit == u, "overlaps_standalone"].any(); alone = (U.loc[U.unit == u, "level"] == "alone").all()
    UL[u] = sorted(subs if (alone or ov) else subs - STANDALONE_SUB)
G = pd.read_csv(GAP, sep="\t"); gl = G.groupby("label").within_type.mean()
ulab = pd.DataFrame(dict(unit=ORDER, labels=["+".join(UL[u]) for u in ORDER],
                         mean_within_type_contribution=[gl.reindex(UL[u]).sum() for u in ORDER],
                         labels_shared_with_other_units=[",".join(sorted(v for v in ORDER if v != u and set(UL[v]) & set(UL[u]))) for u in ORDER]))
w(ulab, "per_type_gap_targets.tsv")
Pt = []
for u in ORDER:
    for meth in ("scvi_rf", "scvi_knn", "seurat"):
        F = CF[(CF.method == meth) & CF.label.isin(UL[u])].assign(fs=lambda d: d.f1*d.support).groupby("sample")[["fs", "support"]].sum()
        F = F[F.support > 0]; F["f1"] = F.fs/F.support
        for a in AXES:
            s = key(a, u); D = V.loc[idx88, ["case", "PMI", s]].join(F[["f1", "support"]], how="inner").dropna()
            if (D.f1 < 1).sum() < MIN_IMPERFECT:      # near-constant outcome: HC3 p-values are meaningless
                Pt.append(dict(unit=u, labels="+".join(UL[u]), method=meth, axis=a, model="skipped", n=len(D), n_case=int(D.case.sum()),
                               median_support=float(D.support.median()), note=f"{int((D.f1 < 1).sum())} samples with F1 < 1")); continue
            un = smf.ols("f1 ~ case", D).fit(cov_type="HC3")
            for k, rhs in (("unadjusted", ""), ("PMI", "+PMI"), ("sig", f"+{s}"), ("PMI+sig", f"+PMI+{s}")):
                f = smf.ols(f"f1 ~ case{rhs}", D).fit(cov_type="HC3"); ci = f.conf_int().loc["case"]
                Pt.append(dict(unit=u, labels="+".join(UL[u]), method=meth, axis=a, model=k, n=int(f.nobs), n_case=int(D.case.sum()),
                               median_support=float(D.support.median()), case_coef=f.params["case"], ci_lo=ci[0], ci_hi=ci[1], case_p=f.pvalues["case"],
                               sig_coef=f.params.get(s), sig_p=f.pvalues.get(s), pct_gap_removed=100*(1-f.params["case"]/un.params["case"])))
Pt = bh(pd.DataFrame(Pt), ["method", "axis", "model"], ["sig_p"]); w(Pt, "per_type_f1_gap_models.tsv")

# ---- (7) glia reconciliation: prior glial composite (Astro+Oligo+OPC+Micro), leave-one-out composites, glial units,
#      microglia alone (below the count threshold; descriptive). Adjust for neuron proportion.
GL = ["Astro", "Oligo", "OPC", "Micro"]
REC = {"glia (prior composite)": GL, **{f"glia without {c}": [g for g in GL if g != c] for c in GL},
       "Micro alone (below threshold)": ["Micro"]}
Vr = V.copy(); rsc = {}
for name, mem in REC.items():
    sc, info = score(mem)
    for a in AXES: Vr[key(a, name)] = sc[a]; rsc[(a, name)] = None
for u in ("Astro", "Oligo", "OPC", "sparse non-neuron"):
    for a in AXES: rsc[(a, u)] = None
EXTRA = (("sig+neuron_prop", "+{s}+neuron_prop"), ("PMI+sig+neuron_prop", "+PMI+{s}+neuron_prop"),
         ("PMI+sig+neuron_prop_counts", "+PMI+{s}+neuron_prop_counts"))
R = bh(macro_models(Vr, rsc, EXTRA), ["method", "axis", "model"], ["sig_p"]); w(R, "glia_reconciliation.tsv")
# composition checks
comp = []
for c in ("neuron_prop", "neuron_prop_counts"):
    D = V.loc[idx88]
    comp.append(dict(test=f"{c} vs case (Welch)", n=len(D), estimate=D.loc[D.case == 1, c].mean()-D.loc[D.case == 0, c].mean(),
                                                   p=ttest_ind(D.loc[D.case == 1, c], D.loc[D.case == 0, c], equal_var=False).pvalue))
    for name in ("glia (prior composite)", "Micro alone (below threshold)"):
        z = Vr.loc[idx88, [c, key("agonal_slow", name)]].dropna(); r, p = spearmanr(z.iloc[:, 0], z.iloc[:, 1])
        comp.append(dict(test=f"{c} vs agonal signature, {name} (Spearman)", n=len(z), estimate=r, p=p))
    for meth, y in OUT.items():
        f = smf.ols(f"{y} ~ case+{c}", D).fit(cov_type="HC3"); u0 = smf.ols(f"{y} ~ case", D).fit().params["case"]
        comp.append(dict(test=f"{meth} macro F1 ~ case + {c}: {c} coefficient; % gap removed {100*(1-f.params['case']/u0):.1f}", n=int(f.nobs), estimate=f.params[c], p=f.pvalues[c]))
comp = pd.DataFrame(comp); w(comp, "composition_checks.tsv")

# ---- test count and numbers for the report
ntest = dict(units=len(ORDER), signatures=len(scores), group_and_correlation_tests=int(T.shape[0]*3),
             macro_f1_signature_tests=int(Mo.shape[0]), per_unit_f1_signature_tests=int(Pt.sig_p.notna().sum()),
             per_unit_f1_skipped=Pt.loc[Pt.model == "skipped", ["unit", "method", "axis"]].drop_duplicates(["unit", "method"]).apply(lambda r: f"{r.unit}|{r.method}", axis=1).tolist())
ntest["total_primary_tests"] = ntest["group_and_correlation_tests"]+ntest["macro_f1_signature_tests"]+ntest["per_unit_f1_signature_tests"]
ntest["glia_reconciliation_tests"] = int(R.shape[0])
prior = pd.read_csv(PRIOR, sep="\t").query("samples=='complete_pH_PMI_88' and model in ['agonal_slow_glia','PMI+agonal_slow_glia']")
nums = dict(gemma_header=hdr, min_library=MINLIB, units={u: UNIT_MEM[u] for u in ORDER}, tests=ntest,
            sparse_non_neuron_count_share_median=share.loc[share.sum(1).notna()].median().round(3).to_dict(),
            prior_glia_agonal_88=prior[["method", "model", "n", "case_coef", "sig_coef", "sig_p"]].to_dict("records"),
            group_tests_min_bh={a: float(d.welch_p_bh.min()) for a, d in T.groupby("axis")},
            pH_raw_p_lt_0_05=T[T.p_pH < 0.05][["axis", "unit", "rho_pH", "p_pH", "p_pH_bh"]].to_dict("records"),
            PMI_raw_p_lt_0_05=T[T.p_PMI < 0.05][["axis", "unit", "rho_PMI", "p_PMI", "p_PMI_bh"]].to_dict("records"),
            pct_gap_removed_median={f"{m}|{a}|{k}": float(d.pct_gap_removed.median()) for (m, a, k), d in Mo.groupby(["method", "axis", "model"])},
            pct_gap_removed_range={f"{m}|{a}|{k}": [float(d.pct_gap_removed.min()), float(d.pct_gap_removed.max())] for (m, a, k), d in Mo.groupby(["method", "axis", "model"])},
            macro_sig_bh_lt_0_05=Mo[Mo.sig_p_bh < 0.05][["method", "axis", "unit", "model", "n", "sig_coef", "sig_p", "sig_p_bh", "pct_gap_removed", "pct_gap_removed_PMI_only_same_rows"]].to_dict("records"),
            per_unit_sig_bh_lt_0_05=Pt[Pt.sig_p_bh < 0.05][["unit", "method", "axis", "model", "n", "sig_coef", "sig_p", "sig_p_bh", "pct_gap_removed"]].to_dict("records"),
            glia_agonal=R[(R.axis == "agonal_slow") & R.method.isin(["scvi_rf", "scvi_knn"])][["method", "unit", "model", "n", "sig_coef", "sig_p", "sig_p_bh", "pct_gap_removed"]].to_dict("records"),
            composition=comp.to_dict("records"))
json.dump(nums, open(HERE/"report_numbers.json", "w"), indent=1, default=float)
print(json.dumps(ntest)); print("done")
