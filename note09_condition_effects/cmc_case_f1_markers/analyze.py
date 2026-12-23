"""Do reference markers support the author label or the classifiers in CMC disagreement cells?

Disagreement cells (scored cells, 100 per sample): v1 = all three classifiers differ from the author
subclass (classifier label = the label at least two share; if all three differ, scVI RF's label);
v2 = all three agree on one label that differs from the author's. A cell supports the classifiers when
score(classifier-label markers) > score(author-label markers), same normalized cell for both.
Pairs are not testable when one label contains the other (e.g. L6 CT vs deep layer non-IT) or a label
has no reference markers (Immune, SMC, broad family labels); they are counted, not scored.
Baselines (matched random agreeing cells, all three = author): for each disagreement cell (A -> B),
up to K agreeing cells labelled A and K labelled B, from the same sample when present, else from samples
of the same group; the same B-vs-A comparison is made in them.
All rates are per sample, then the mean over samples; case vs control by Mann-Whitney U.
"""
import json
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests
HERE = Path(__file__).resolve().parent
ROOT = Path("/space/grp/rschwartz/rschwartz")
CELLS = ROOT/"benchmark-post-hoc/note09_condition_effects/cmc_case_f1/cells.parquet"
METHODS = ["scvi_rf", "scvi_knn", "seurat"]; K = 5; SEED = 42
GROUPS = {"deep layer non-IT": ["L5 ET", "L5/6 NP", "L6 CT", "L6b"], "Vascular": ["VLMC", "Pericyte", "Endothelial", "SMC"]}
rng = np.random.default_rng(SEED)
w = lambda d, n: d.to_csv(HERE/n, sep="\t", index=False, float_format="%.5g")

c = pd.read_parquet(CELLS)
p = c.pivot(index=["query", "cell_id"], columns="method", values="predicted_subclass").astype(str)[METHODS]
m = c.drop_duplicates(["query", "cell_id"]).set_index(["query", "cell_id"]).reindex(p.index)
au = m.subclass.astype(str); case = (m.disease == "Schizophrenia").astype(int)
S = pd.read_parquet(HERE/"cell_scores.parquet")
qmap = c.drop_duplicates("cell_id").set_index("cell_id")["query"]; assert c.groupby("cell_id")["query"].nunique().max() == 1
S["query"] = S.cell_id.map(qmap)
S = S.set_index(["query", "cell_id"]).reindex(p.index); assert S.notna().any(axis=1).all()
nw = p.ne(au, axis=0).sum(axis=1); agree3 = p.nunique(axis=1) == 1
def mode_label(r):
    v = r.value_counts(); return v.index[0] if v.iloc[0] >= 2 else r["scvi_rf"]
cls = p.apply(mode_label, axis=1)
D = pd.DataFrame(dict(query=p.index.get_level_values(0), cell_id=p.index.get_level_values(1), case=case.values,
                      author=au.values, classifier=cls.values, v1=(nw == 3).values, v2=(agree3 & (p.scvi_rf != au)).values,
                      agree=(nw == 0).values, three_distinct=(p.nunique(axis=1) == 3).values))
LABS = {k.split("|", 1)[1] for k in S.columns if k.startswith("ovr20|")}
def testable(a, b):
    if a not in LABS or b not in LABS: return "no_markers"
    if any(a in mem and b == g or b in mem and a == g for g, mem in GROUPS.items()): return "nested"
    return "ok"
D["status"] = [testable(a, b) for a, b in zip(D.author, D.classifier)]
Sv = S.reset_index(drop=True)
def diff(rows_idx, a, b, kind):
    """score(b markers) - score(a markers) for cells at positional rows_idx."""
    if kind.startswith("ovr"): return Sv[f"{kind}|{b}"].values[rows_idx] - Sv[f"{kind}|{a}"].values[rows_idx]
    ka, kb = f"pw|{a}|{b}|", None
    for x, y in ((a, b), (b, a)):
        if f"pw|{x}|{y}|{a}" in Sv: return Sv[f"pw|{x}|{y}|{b}"].values[rows_idx] - Sv[f"pw|{x}|{y}|{a}"].values[rows_idx]
    return np.full(len(rows_idx), np.nan)
KINDS = ["ovr20", "ovr50", "pw"]
pos = {q: np.where(D["query"].values == q)[0] for q in D["query"].unique()}
agree_by = D[D.agree].groupby(["query", "author"]).groups
agree_grp = D[D.agree].groupby(["case", "author"]).groups
R = []
for i in np.where((D.v1 | D.v2) & (D.status == "ok"))[0]:
    r = D.iloc[i]; a, b = r.author, r.classifier
    row = dict(i=i)
    for kind in KINDS:
        row[f"d_{kind}"] = diff([i], a, b, kind)[0]
    for side, lab in (("A", a), ("B", b)):
        idx = agree_by.get((r.query, lab)); src = "same_sample"
        if idx is None or len(idx) == 0: idx = agree_grp.get((r.case, lab)); src = "same_group"
        if idx is None or len(idx) == 0: row[f"src_{side}"] = "none"; continue
        idx = np.asarray(idx); pick = rng.choice(idx, size=min(K, len(idx)), replace=False)
        row[f"src_{side}"] = src
        for kind in KINDS: row[f"base{side}_{kind}"] = np.nanmean(diff(pick, a, b, kind) > 0)
    R.append(row)
R = pd.DataFrame(R).set_index("i"); C = D.join(R, how="inner")
for kind in KINDS: C[f"cls_wins_{kind}"] = (C[f"d_{kind}"] > 0).astype(float).where(C[f"d_{kind}"].notna())

def cmp(sm, col, **tag):
    a_, b_ = sm.loc[sm.case == 0, col].dropna().values, sm.loc[sm.case == 1, col].dropna().values
    o = dict(tag, variable=col, n_control=len(a_), n_case=len(b_), mean_control=a_.mean() if len(a_) else np.nan, mean_case=b_.mean() if len(b_) else np.nan)
    if min(len(a_), len(b_)) >= 3:
        o["diff_case_minus_control"] = b_.mean()-a_.mean(); o["p"] = mannwhitneyu(a_, b_).pvalue
    return o
# ---- counts of disagreement cells (per sample, then mean)
cnt = D.assign(v1_ok=D.v1 & (D.status == "ok"), v2_ok=D.v2 & (D.status == "ok"), v1_nested=D.v1 & (D.status == "nested"),
               v1_nomark=D.v1 & (D.status == "no_markers"), v1_three_distinct=D.v1 & D.three_distinct)
cs = cnt.groupby(["query", "case"])[["v1", "v2", "v1_ok", "v2_ok", "v1_nested", "v1_nomark", "v1_three_distinct"]].sum().reset_index()
T = [cmp(cs, v, version="counts per 100 cells") for v in ["v1", "v2", "v1_ok", "v2_ok", "v1_nested", "v1_nomark", "v1_three_distinct"]]
tot = cnt[["v1", "v2", "v1_ok", "v2_ok", "v1_nested", "v1_nomark", "v1_three_distinct"]].sum().to_dict()
# ---- main test: per sample proportion of disagreement cells whose markers favour the classifier label
OUT = []
C["subclass_pair"] = ~C.author.isin(list(GROUPS)) & ~C.classifier.isin(list(GROUPS))
for ver in ("v1", "v2", "v1_subclass_pairs", "v2_subclass_pairs"):
    X = C[C[ver.split("_")[0]] & (C.subclass_pair if "subclass" in ver else True)]
    for kind in KINDS:
        sm = X.groupby(["query", "case"]).agg(cls=(f"cls_wins_{kind}", "mean"), baseA=(f"baseA_{kind}", "mean"),
                                              baseB=(f"baseB_{kind}", "mean"), n=(f"cls_wins_{kind}", "count")).reset_index()
        sm.to_csv(HERE/f"per_sample_{ver}_{kind}.tsv", sep="\t", index=False)
        for col in ("cls", "baseA", "baseB", "n"): OUT.append(cmp(sm, col, version=ver, markers=kind))
O = pd.DataFrame(OUT); j = O.p.notna() & O.variable.eq("cls")
O.loc[j, "p_adj"] = multipletests(O.loc[j, "p"], method="fdr_bh")[1]; w(O, "classifier_support_tests.tsv")
# ---- by author label (v2, ovr20): per sample-label proportion, then mean over samples, by group
BL = (C[C.v2].groupby(["author", "classifier", "query", "case"]).cls_wins_ovr20.mean().reset_index()
      .groupby(["author", "classifier", "case"]).agg(mean_cls_support=("cls_wins_ovr20", "mean"), n_samples=("query", "size")).reset_index())
BL["group"] = BL.case.map({0: "control", 1: "case"}); w(BL.drop(columns="case"), "by_label_v2_ovr20.tsv")
BL1 = (C[C.v1].groupby(["author", "query", "case"]).cls_wins_ovr20.mean().reset_index()
       .groupby(["author", "case"]).agg(mean_cls_support=("cls_wins_ovr20", "mean"), n_samples=("query", "size")).reset_index())
BL1["group"] = BL1.case.map({0: "control", 1: "case"}); w(BL1.drop(columns="case"), "by_author_label_v1_ovr20.tsv")
# ---- per pair (v2, descriptive, all samples): classifier support in disagreement cells vs the two baselines
PP = (C[C.v2].groupby(["author", "classifier"]).agg(n_cells=("query", "size"), n_samples=("query", "nunique"),
      cls_support=("cls_wins_ovr20", "mean"), baseline_author_type=("baseA_ovr20", "mean"), baseline_classifier_type=("baseB_ovr20", "mean"),
      cls_support_pw=("cls_wins_pw", "mean")).reset_index().sort_values("n_cells", ascending=False))
w(PP, "by_pair_v2.tsv")
# ---- is marker expression itself shifted in cases? agreeing cells: own-label margin
own = []
ov = [k for k in Sv.columns if k.startswith("ovr20|")]
Z = Sv[ov].values; labs = [k.split("|", 1)[1] for k in ov]; sub = [l for l in labs if l not in GROUPS]
zi = [labs.index(l) for l in sub]
for i in np.where(D.agree & D.author.isin(sub))[0]:
    a = D.author.iat[i]; k = sub.index(a); v = Z[i, zi]
    own.append(dict(i=i, own=v[k], margin=v[k] - np.max(np.delete(v, k)), own_top=float(np.argmax(v) == k)))
own = D.join(pd.DataFrame(own).set_index("i"), how="inner")
sm = own.groupby(["query", "case"])[["own", "margin", "own_top"]].mean().reset_index()
SH = [cmp(sm, v, scope="all agreeing cells") for v in ("own", "margin", "own_top")]
lt = own.groupby(["author", "query", "case"])[["own", "margin"]].mean().reset_index()
for l, d in lt.groupby("author"):
    for v in ("own", "margin"): SH.append(cmp(d, v, scope=l))
SH = pd.DataFrame(SH); j = SH.p.notna() & (SH.scope != "all agreeing cells")
SH.loc[j, "p_adj"] = multipletests(SH.loc[j, "p"], method="fdr_bh")[1]; w(SH, "marker_shift_tests.tsv")
# ---- disagreement cells: how close are they to the author type? own-label margin of the author label
w(pd.DataFrame(T), "disagreement_counts.tsv")
C.drop(columns=[x for x in C.columns if x.startswith("src_")]).to_parquet(HERE/"disagreement_cells.parquet")
src = {f"src_{s}": C[f"src_{s}"].value_counts().to_dict() for s in "AB"}
pick = lambda ver, kind, var: O[(O.version == ver) & (O.markers == kind) & (O.variable == var)].iloc[0].to_dict()
rep = dict(total_cells=int(len(D)), n_samples=int(D["query"].nunique()), totals=tot, baseline_sources=src,
           pairs_v2=C[C.v2].groupby(["author", "classifier"]).size().sort_values(ascending=False).head(10).to_dict(),
           **{f"{ver}_{kind}_{var}": pick(ver, kind, var) for ver in ("v1", "v2", "v1_subclass_pairs", "v2_subclass_pairs") for kind in KINDS for var in ("cls", "baseA", "baseB")},
           shift_all=SH[SH.scope == "all agreeing cells"].to_dict("records"),
           shift_min_padj=SH.p_adj.min())
rep["pairs_v2"] = {f"{a}->{b}": int(n) for (a, b), n in rep["pairs_v2"].items()}
json.dump(rep, open(HERE/"report_numbers.json", "w"), indent=1, default=lambda x: x.item() if hasattr(x, "item") else str(x))
print(json.dumps(rep, indent=1, default=str)[:6000])
