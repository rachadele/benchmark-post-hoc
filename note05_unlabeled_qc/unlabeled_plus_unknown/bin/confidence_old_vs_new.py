#!/usr/bin/env python
"""Classifier-confidence numbers of Supplementary Note 5 with the current ("old") and the variant ("new") unlabeled group.

old: per-cell tables behind Figure S4 (nf/cache/old_<organism>.parquet, bin/cache_old_confidence.py).
new: old, with GSE144136 and GSE180928.1 added (human) and GSE247339.2 replaced (mouse) by the variant predictions
(nf/predictions/<study>/ref_500; confidence = largest class probability, as confidence_distribution.py --stage1).
mouse control: GSE247339.2 re-predicted with the current grouping (nf/predictions/GSE247339.2_baseline).
Two aggregations. "study": cells pooled within a study over samples and references, the producers' rule and the one behind
the quoted text (AUC, Youden threshold as cutoff_eval/bin/optimal_threshold.py). "sample": AUC per sample and reference,
mean over references, mean over samples; fraction unknown at the study's threshold per sample, median over samples."""
import json, datetime, sys
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from common import *
import numpy as np
from scipy.stats import rankdata
METHODS = ["scvi_rf", "scvi_knn", "seurat"]; inputs = {}

def stage1(name, study):
    base = need(OUT / f"nf/predictions/{name}/ref_500/predictions"); fs = sorted(base.glob("*/*/*/*/probs.tsv.gz"))
    if not fs: sys.exit(f"ERROR: no probabilities under {base}")
    def one(f):
        m, st, ref, q = f.parts[-5:-1]; o = need(f.parent / f"{q}.obs.relabel.tsv")
        ob = pd.read_csv(o, sep="\t", usecols=["author_unlabeled", "sample_id", "cell_id", "cell_type"], dtype=str); p = pd.read_csv(f, sep="\t")
        if len(p) != len(ob): sys.exit(f"ERROR: {f}: {len(p)} != {len(ob)}")
        return ob.assign(confidence=p.max(axis=1).values, method=m, study=study, reference=ref, query=q), (str(f), sha(f), str(o), sha(o))
    with ThreadPoolExecutor(12) as ex: r = list(ex.map(one, fs))
    for _, (a, b, c_, d) in r: inputs[a] = b; inputs[c_] = d
    d = pd.concat([x for x, _ in r], ignore_index=True); d["unlabeled"] = d.author_unlabeled.str.lower() == "true"
    n = d.groupby("method")["query"].nunique(); print(name, len(fs), "tables; samples per method", n.to_dict(), "refs", d.reference.nunique(), flush=True)
    return d
def auc_low(c, u):
    r = rankdata(c); n1, n0 = u.sum(), (~u).sum()
    return 1 - (r[u].sum() - n1 * (n1 + 1) / 2) / (n1 * n0) if n1 and n0 else np.nan
def youden(conf, unl):
    o = np.argsort(conf, kind="mergesort"); c, u = conf[o], unl[o]; tp, fp = np.cumsum(u), np.cumsum(~u); last = np.r_[c[1:] != c[:-1], True]
    tpr, fpr = tp[last] / u.sum(), fp[last] / (~u).sum(); i = int(np.argmax(tpr - fpr)); return c[last][i], tpr[i], fpr[i]

rows = []
def score(d, org, label):
    for (m, s), g in d.groupby(["method", "study"], observed=True):
        c, u = g.confidence.values, g.unlabeled.values
        t, tpr, fpr = youden(c, u)
        a = pd.Series({k: auc_low(x.confidence.values, x.unlabeled.values) for k, x in g.groupby(["query", "reference"], observed=True)}).dropna()
        f = pd.DataFrame({"q": g["query"].astype(str).values, "u": u, "f": c <= t, "h": c <= 0.5}).groupby(["q", "u"])[["f", "h"]].mean().reset_index()
        rows.append(dict(organism=org, grouping=label, method=m, study=s, n_labeled=int((~u).sum()), n_unlabeled=int(u.sum()), auc_study=auc_low(c, u),
                         auc_sample=a.groupby(level=0).mean().mean(), n_samples_auc=a.index.get_level_values(0).nunique(), optimal_threshold=t,
                         pct_unlabeled_unknown_study=100 * tpr, pct_labeled_unknown_study=100 * fpr,
                         pct_unlabeled_unknown_sample=100 * f[f.u].f.median(), pct_labeled_unknown_sample=100 * f[~f.u].f.median(),
                         pct_unlabeled_unknown_at_0p5=100 * f[f.u].h.median(), pct_labeled_unknown_at_0p5=100 * f[~f.u].h.median()))
K = ["method", "study", "reference", "query", "unlabeled", "confidence", "sample_id", "cell_id"]
def old(org):
    p = need(OUT / f"nf/cache/old_{org}.parquet"); inputs[str(p)] = sha(p); d = pd.read_parquet(p, columns=K)
    for k in ("method", "study", "reference", "query"): d[k] = d[k].astype(str)
    return d
H, MM = old("homo_sapiens"), old("mus_musculus")
A, B, V, C0 = stage1("GSE144136", "GSE144136"), stage1("GSE180928.1", "GSE180928.1"), stage1("GSE247339.2", "GSE247339.2"), stage1("GSE247339.2_baseline", "GSE247339.2")
score(H, "homo_sapiens", "old"); score(MM, "mus_musculus", "old")
score(pd.concat([H, A[K], B[K]]), "homo_sapiens", "new"); score(pd.concat([MM[MM.study != "GSE247339.2"], V[K]]), "mus_musculus", "new")
score(C0[K], "mus_musculus", "control_rerun_current_grouping")
T = pd.DataFrame(rows); T.to_csv(OUT / "results/confidence_per_study.tsv", sep="\t", index=False, float_format="%.6g")

# checks: old values reproduce the stored tables; control rerun reproduces the stored per-cell confidence
RR = WS / "benchmark-post-hoc/note05_unlabeled_qc/unlabeled_cells/rerun_ling_na_2026-12-07/cutoff_eval/results/manuscript_figure"
ck = {}
o = pd.read_csv(need(RR / "optimal_threshold.tsv"), sep="\t").merge(T[T.grouping == "old"], on=["organism", "method", "study"], suffixes=("_s", ""))
ck["optimal_threshold_max_absdiff_vs_stored"] = float((o.optimal_threshold - o.optimal_threshold_s).abs().max()); ck["n_compared"] = len(o)
a = pd.read_csv(need(RR / "auc_vs_delta_f1.tsv"), sep="\t").query("cutoff == 0").merge(T[T.grouping == "old"], on=["organism", "method", "study"])
ck["auc_max_absdiff_vs_stored"] = float((a.auc_study - a.auc_unlabeled_lower).abs().max())
j = C0.merge(MM[MM.study == "GSE247339.2"], on=["method", "reference", "query", "cell_id"], how="outer", suffixes=("", "_old"), indicator=True)
ck["mouse_control_join"] = j._merge.value_counts().to_dict() and {str(k): int(v) for k, v in j._merge.value_counts().items()}
b = j[j._merge == "both"]; dd = (b.confidence - b.confidence_old).abs()
ck["mouse_control_absdiff_by_method"] = {m: {"max": float(x.max()), "median": float(x.median()), "frac_gt_1e-3": float((x > 1e-3).mean())} for m, x in dd.groupby(b.method)}

# composition: unknown-mapped cells drawn, and their confidence next to the other groups in the same study
unk = []
for d, s, org in ((A, "GSE144136", "homo_sapiens"), (B, "GSE180928.1", "homo_sapiens"), (V, "GSE247339.2", "mus_musculus")):
    if s == "GSE247339.2":
        raw = read_cta(org, s); ids = set(map(tuple, raw.loc[raw.cell_type.str.strip().isin(unknown_labels(org, s)), ["sample_id", "cell_id"]].values))
        is_u = np.fromiter((k in ids for k in zip(d.sample_id, d.cell_id)), bool, len(d))
    else: is_u = d.unlabeled.values
    for m in METHODS:
        x = d.method.values == m; lab = x & ~d.unlabeled.values; un = x & is_u
        unk.append(dict(study=s, method=m, n_unknown_mapped_cell_x_ref=int(un.sum()), n_unknown_mapped_cells=int(d.loc[un, ["query", "cell_id"]].drop_duplicates().shape[0]),
                        n_unlabeled_cell_x_ref=int((x & d.unlabeled.values).sum()), median_conf_unknown_mapped=d.confidence[un].median() if un.any() else np.nan,
                        median_conf_labeled=d.confidence[lab].median(), auc_unknown_mapped_vs_labeled=auc_low(d.confidence.values[un | lab], is_u[un | lab]) if un.any() else np.nan))
U = pd.DataFrame(unk); U.to_csv(OUT / "results/unknown_mapped_confidence.tsv", sep="\t", index=False, float_format="%.6g")
S = T.groupby(["organism", "grouping", "method"]).agg(n=("study", "size"), auc_study=("auc_study", "mean"), auc_min=("auc_study", "min"), auc_max=("auc_study", "max"), auc_sample=("auc_sample", "mean"),
      t_med=("optimal_threshold", "median"), t_min=("optimal_threshold", "min"), t_max=("optimal_threshold", "max")).reset_index()
S.to_csv(OUT / "results/confidence_summary.tsv", sep="\t", index=False, float_format="%.6g")
json.dump({"timestamp": datetime.datetime.now().astimezone().isoformat(timespec="seconds"), "script_sha256": sha(__file__), "checks": ck, "inputs": inputs}, open(OUT / "results/confidence_manifest.json", "w"), indent=1)
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30)
print(json.dumps(ck, indent=1)); print(S.round(3).to_string()); print(U.round(3).to_string())
c = [k for k in T if k.startswith("pct_")]; print(T.groupby("grouping")[c].median().round(1).to_string()); print(T.groupby(["organism", "grouping"])[c].median().round(1).to_string())
print(T[T.study.isin(["GSE144136", "GSE180928.1", "GSE247339.2"])].round(3).to_string())
