#!/usr/bin/env python
"""Old vs. new for every number of Supplementary Note 5. Reads only the tables in results/ and stops if a recomputed old
value does not round to the value printed in sc-manuscript/supplement.md. Writes results/note5_old_vs_new.tsv."""
import sys
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from common import *
R = OUT / "results"; rd = lambda p: pd.read_csv(need(R / p), sep="\t")
C = rd("confidence_per_study.tsv"); RHO = rd("rho_old_vs_new.tsv")
M = pd.concat([rd(f"{o}/mad_per_study.tsv") for o in ORG]); F = pd.concat([rd(f"{o}/configuration_flags_per_study.tsv") for o in ORG])
F = F[F.sample_aggregation == "median"]; K = pd.concat([rd(f"{o}/labeled_1pct_cutoffs.tsv") for o in ORG])
G = ["old", "new"]; rows, bad = [], []
def add(what, quoted, f, src, dec=2):
    """quoted: printed value(s); f(grouping) -> list of values."""
    v = {g: [float(x) for x in f(g)] for g in G}
    q = quoted if isinstance(quoted, list) else [quoted]
    ok = all(abs(a - b) <= 0.5 * 10 ** -dec + 1e-9 for a, b in zip(q, v["old"]))
    if not ok: bad.append((what, q, v["old"]))
    s = lambda x: " to ".join(f"{i:.{dec}f}" for i in x)
    rows.append(dict(quantity=what, note5_text=s(q), old=s(v["old"]), new=s(v["new"]), changed=s(v["old"]) != s(v["new"]), source=str(R / src)))
c = lambda g: C[C.grouping == g]; P = "confidence_per_study.tsv"
cm = lambda g: c(g).groupby(["organism", "method"]).auc_study.mean()
add("Confidence AUC, range of species by classifier means", [0.68, 0.76], lambda g: [cm(g).min(), cm(g).max()], P)
add("Optimal confidence threshold, range over studies and classifiers", [0.32, 1.00], lambda g: [c(g).optimal_threshold.min(), c(g).optimal_threshold.max()], P)
add("Unlabeled called unknown at optimum, median (%)", 69, lambda g: [c(g).pct_unlabeled_unknown_study.median()], P, 0)
add("Labeled called unknown at optimum, median (%)", 26, lambda g: [c(g).pct_labeled_unknown_study.median()], P, 0)
def mad(o, m, col, how="mean"): return lambda g: [getattr(M[(M.organism == o) & (M.metric == m) & (M.grouping == g)][col], how)()]
H, S = "homo_sapiens", "mus_musculus"
for o, a, k, u, l in ((H, .78, 1.8, 86, 29), (S, .71, 2.4, 64, 8)):
    p = f"{o}/mad_per_study.tsv"
    add(f"{o}: combined MAD AUC, mean", a, mad(o, "combined", "auc"), p)
    add(f"{o}: combined optimal cutoff (MADs), median", k, mad(o, "combined", "k_optimal", "median"), p, 1)
    add(f"{o}: unlabeled flagged at optimum, median (%)", u, mad(o, "combined", "pct_unlabeled_at_optimum", "median"), p, 0)
    add(f"{o}: labeled flagged at optimum, median (%)", l, mad(o, "combined", "pct_labeled_at_optimum", "median"), p, 0)
for m, q in (("umi", .74), ("genes", .75), ("mito", .64), ("resid", .64)): add(f"{H}: {m} MAD AUC, mean", q, mad(H, m, "auc"), f"{H}/mad_per_study.tsv")
add(f"{S}: mito MAD AUC, mean", .70, mad(S, "mito", "auc"), f"{S}/mad_per_study.tsv")
def rho(o, m, k): 
    x = RHO[(RHO.organism == o) & RHO.metric.isin(k) & RHO.method.isin(m)]
    return lambda g: x[x.variant == "labeled_unlabeled_run"][g] if len(k) == 1 else [x[g].min(), x[g].max()]
add(f"{H}: rho, RF confidence with mito, labeled cells", -.47, rho(H, ["scvi_rf"], ["d_mito"]), "rho_old_vs_new.tsv")
add(f"{S}: rho, range over classifiers and metrics", [-.35, .21], rho(S, ["scvi_rf", "scvi_knn", "seurat"], ["d_umi", "d_genes", "d_mito", "d_resid", "d_combined"]), "rho_old_vs_new.tsv")
def flag(o, grp, rule, s4=True):
    def f(g):
        x = F[(F.organism == o) & (F.group == grp) & (F.rule == rule) & (F.grouping == g)]; x = x[x.in_s4] if s4 else x
        return [x.pct.median()]
    return f
for o, u, l, d in ((H, .4, .5, 1), (S, .06, .03, 2)):
    p = f"{o}/configuration_flags_per_study.tsv"
    add(f"{o}: unlabeled doublets, median (%)", u, flag(o, "unlabeled", "doublet"), p, d); add(f"{o}: labeled doublets, median (%)", l, flag(o, "labeled", "doublet"), p, d)
for o, a in ((H, .65), (S, .51)): add(f"{o}: doublet score AUROC, mean", a, mad(o, "doublet_score", "auc"), f"{o}/mad_per_study.tsv")
for o, u, l in ((H, 32.5, 4.2), (S, 39.2, 6.8)):
    p = f"{o}/configuration_flags_per_study.tsv"
    add(f"{o}: unlabeled flagged by the configuration mask, median (%)", u, flag(o, "unlabeled", "full_mask"), p, 1)
    add(f"{o}: labeled flagged by the configuration mask, all studies, median (%)", l, flag(o, "labeled", "full_mask", False), p, 1)
for r in K[K.grouping == "old"].itertuples():
    add(f"{r.organism}: {r.metric} cutoff flagging 1% of labeled cells (MADs)", r.k_configuration, lambda g, r=r: K[(K.grouping == g) & (K.organism == r.organism) & (K.metric == r.metric)].k_rounded, f"{r.organism}/labeled_1pct_cutoffs.tsv", 1)
T = pd.DataFrame(rows); T.to_csv(R / "note5_old_vs_new.tsv", sep="\t", index=False)
pd.set_option("display.width", 220, "display.max_colwidth", 90); print(T.drop(columns="source").to_string())
if bad: sys.exit("ERROR: old values that do not match the text: " + repr(bad))
print("all old values match the text")
