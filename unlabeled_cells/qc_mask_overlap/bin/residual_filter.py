#!/usr/bin/env python
"""The sc-annotation pipeline's genes-vs-counts residual filter (counts_outlier) on its own, for the Figure S4 studies.

Run: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python bin/residual_filter.py   (from qc_mask_overlap/; saved outputs only)
Filter (sc-annotation-pipeline bin/qc_utils.py get_lm and get_qc_metrics): per sample, fit y = log1p(n_genes) on
x = log1p(total_counts) with np.polyfit(x, y, 1); res = y - fit; M = median_abs_deviation(res, scale="normal") (scaled MAD,
unlike is_outlier); a cell is flagged when |res| > median(res) + k * M. Score: d_resid = (|res| - median(res)) / M, flagged
when d_resid > k; default k = NMADS["counts"] = 5 (bin/qc_counts_local.py). Per-cell counts and author_unlabeled:
cutoff_eval/results/<organism>/qc_distribution/qc_per_cell.tsv.gz (sample_id = second field of query).
Validation: counts_outlier recomputed at k = 5 vs the saved one in results/<organism>/qc_counts/<study>_cell_flags.tsv.gz.
Q1: rank AUC of d_resid (unlabeled higher) per study, auc() from bin/mad_sweep.py, cells of a study together as in
mad_auc.tsv, plus the mean of per-sample AUCs; Youden-optimal k per study with youden_upper() from bin/mad_optimal_k.py.
Q2: saved flags at defaults; "residual only" = counts_outlier and none of umi, genes, mito outlier or predicted_doublet.
Per sample % of unlabeled and of labeled cells, then the mean over samples per study (also the within-study cell fraction).
Q3: labeled cells flagged by the saved counts_outlier per author cell-type family, joined and mapped as in
bin/mad_celltype_loss.py (family_lookup() reused from it), families with >= 50 labeled cells per study; ratio to the
study's overall labeled flag rate. Summaries: median, mean, min and max over studies per organism; studies never pooled.
auc, youden_upper and family_lookup are taken from the source of those scripts (they run on import), not rewritten.
Writes results/residual_filter/: validation.tsv, auc_per_study.tsv, auc_summary.tsv, youden_per_study.tsv,
youden_summary.tsv, residual_only_per_study.tsv, residual_only_summary.tsv, celltype_per_study.tsv,
celltype_summary.tsv, manifest.json.
"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2] / "lib"))
import paths  # noqa: E402  path roots: config/paths.env
import ast, datetime, hashlib, json, subprocess
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import median_abs_deviation, rankdata

BIN = Path(__file__).resolve().parent
ROOT, REPO = BIN.parent, BIN.parent.parent
ORGS = ["homo_sapiens", "mus_musculus"]
OUT = ROOT / "results/residual_filter"
FLAGS = ["counts_outlier", "umi_outlier", "genes_outlier", "mito_outlier", "predicted_doublet"]


def load_funcs(path, names):
    """Define the named top-level functions of a script without running the script."""
    tree = ast.parse(Path(path).read_text())
    ns = {"np": np, "pd": pd, "rankdata": rankdata}
    exec(compile(ast.Module([n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name in names], []), str(path), "exec"), ns)
    return [ns[n] for n in names]


auc, = load_funcs(BIN / "mad_sweep.py", ["auc"])
youden_upper, = load_funcs(BIN / "mad_optimal_k.py", ["youden_upper"])
family_lookup, = load_funcs(BIN / "mad_celltype_loss.py", ["family_lookup"])
_mcl = ast.parse((BIN / "mad_celltype_loss.py").read_text())
_const = {t.id: n.value for n in _mcl.body if isinstance(n, ast.Assign) for t in n.targets if isinstance(t, ast.Name)}
MIN_CELLS = ast.literal_eval(_const["MIN_CELLS"])
NMADS = ast.literal_eval(next(n.value for n in ast.parse((BIN / "qc_counts_local.py").read_text()).body
                              if isinstance(n, ast.Assign) and getattr(n.targets[0], "id", "") == "NMADS"))
K = NMADS["counts"]
META = Path(f"{paths.WORKSPACE}/annotation-benchmark/meta")
CMAP = {"homo_sapiens": META / "census_map_human.tsv", "mus_musculus": META / "census_map_mouse_author.tsv"}
import sys; sys.path.insert(0, str(BIN))
from studies import ORGANISMS  # noqa: E402


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()


def resid_dist(tc, ng):
    x, y = np.log1p(tc), np.log1p(ng)
    slope, intercept = np.polyfit(x, y, 1)
    res = y - (intercept + slope * x)
    M, med = median_abs_deviation(res, scale="normal"), np.median(res)
    if M == 0:
        return np.where(np.abs(res) > med, np.inf, 0.0), res, med, M
    return (np.abs(res) - med) / M, res, med, M


def summ(df, by, cols):
    g = df.groupby(by)
    parts = [g.study.nunique().rename("n_studies")]
    for c in cols:
        parts += [g[c].median().rename(f"median_{c}"), g[c].mean().rename(f"mean_{c}"), g[c].min().rename(f"min_{c}"), g[c].max().rename(f"max_{c}")]
    return pd.concat(parts, axis=1).reset_index()


inputs = {}
val, aucs, youd, ronly, ctl = [], [], [], [], []
for o in ORGS:
    qf = REPO / f"cutoff_eval/results/{o}/qc_distribution/qc_per_cell.tsv.gz"
    af = ROOT / f"results/{o}/mad_sweep/mad_auc.tsv"
    inputs[str(qf)], inputs[str(af)], inputs[str(CMAP[o])] = sha(qf), sha(af), sha(CMAP[o])
    ma = pd.read_csv(af, sep="\t")
    studies = sorted(s for s in ma.loc[ma.in_fig_s4.astype(str) == "True", "study"].unique() if not s.startswith("pooled"))
    q = pd.read_csv(qf, sep="\t", dtype={"cell_id": str, "query": str})
    q = q[q.study.isin(studies)].copy()
    q["sample_id"] = q["query"].str.split("_").str[1]
    q["unlabeled"] = q.author_unlabeled.astype(str) == "True"
    fam = family_lookup(CMAP[o])
    for s in studies:
        parts = []
        for sid, t in q[q.study == s].groupby("sample_id"):
            d, res, med, M = resid_dist(t.total_counts.values, t.n_genes.values)
            parts.append(t.assign(d_resid=d, rec_counts_outlier=(res > med + K * M) | (res < -(med + K * M))))
        c = pd.concat(parts)
        ff = ROOT / f"results/{o}/qc_counts/{s}_cell_flags.tsv.gz"; inputs[str(ff)] = sha(ff)
        fl = pd.read_csv(ff, sep="\t", dtype={"sample_id": str, "cell_id": str})
        for f in FLAGS + ["masked"]:
            fl[f] = fl[f].astype(str) == "True"
        c = c.merge(fl[["sample_id", "cell_id"] + FLAGS], on=["sample_id", "cell_id"], how="left", indicator=True)
        j = c[c._merge == "both"]
        mm = j[j.rec_counts_outlier != j.counts_outlier]
        val.append({"organism": o, "study": s, "n_cells_qc_per_cell": len(c), "n_cells_saved_flags": len(fl),
                    "n_joined": len(j), "n_saved_samples_not_in_qc_per_cell": len(set(fl.sample_id) - set(c.sample_id)),
                    "n_flag_recomputed": int(j.rec_counts_outlier.sum()), "n_flag_saved": int(j.counts_outlier.sum()),
                    "n_disagree": len(mm), "agreement": 1 - len(mm) / len(j),
                    "max_abs_dresid_minus_k_disagreeing": float(np.abs(mm.d_resid - K).max()) if len(mm) else np.nan})
        # Q1
        sa = [auc(t.d_resid.values, t.unlabeled.values) for _, t in c.groupby("sample_id")]
        aucs.append({"organism": o, "study": s, "metric": "resid", "auc_unlabeled_higher": auc(c.d_resid.values, c.unlabeled.values),
                     "mean_per_sample_auc": np.nanmean(sa), "n_samples_with_both": int(np.sum(~np.isnan(sa)))})
        k, tpr, fpr, jj = youden_upper(c.d_resid.values, c.unlabeled.values)
        youd.append({"organism": o, "study": s, "optimal_k": k, "pct_labeled_flagged": 100 * fpr,
                     "pct_unlabeled_flagged": 100 * tpr, "youden_j": jj,
                     "pct_labeled_flagged_k5": 100 * (c.d_resid[~c.unlabeled] > K).mean(),
                     "pct_unlabeled_flagged_k5": 100 * (c.d_resid[c.unlabeled] > K).mean()})
        # Q2 (saved flags)
        c["resid_only"] = c.counts_outlier & ~c[FLAGS[1:]].any(axis=1)
        ps = []
        for sid, t in c.groupby("sample_id"):
            for grp, m in (("unlabeled", t.unlabeled), ("labeled", ~t.unlabeled)):
                if m.sum():
                    ps.append({"sample_id": sid, "group": grp, "pct_resid_only": 100 * t.resid_only[m].mean(),
                               "pct_counts_outlier": 100 * t.counts_outlier[m].mean()})
        ps = pd.DataFrame(ps)
        for grp in ("unlabeled", "labeled"):
            m = c.unlabeled if grp == "unlabeled" else ~c.unlabeled
            p = ps[ps.group == grp]
            ronly.append({"organism": o, "study": s, "group": grp, "n_samples": len(p), "n_cells": int(m.sum()),
                          "pct_resid_only": p.pct_resid_only.mean(), "pct_counts_outlier": p.pct_counts_outlier.mean(),
                          "pct_resid_only_cells": 100 * c.resid_only[m].mean(), "pct_counts_outlier_cells": 100 * c.counts_outlier[m].mean()})
        # Q3 (as mad_celltype_loss.py: labeled cells, author CTA -> relabel subclass -> census family)
        ct_f = Path(ORGANISMS[o]["gemma_dir"]) / f"cell_type_assignments/{s}.celltypes.tsv"
        rl_f = META / f"relabel_{o}/{s}_relabel.tsv"
        inputs[str(ct_f)], inputs[str(rl_f)] = sha(ct_f), sha(rl_f)
        ct = pd.read_csv(ct_f, sep="\t", dtype=str, usecols=["sample_id", "cell_id", "cell_type"]).drop_duplicates(["sample_id", "cell_id"])
        rl = pd.read_csv(rl_f, sep="\t", dtype=str).set_index("cell_type")["subclass"]
        lab = c[~c.unlabeled].merge(ct, on=["sample_id", "cell_id"], how="left")
        lab["subclass"] = lab.cell_type.map(rl).fillna(lab.cell_type)
        lab["family"] = lab.subclass.map(lambda x: fam.get(x, x))
        overall = lab.counts_outlier.mean()
        for f_, t in lab.groupby("family"):
            if len(t) < MIN_CELLS or pd.isna(f_):
                continue
            fr = t.counts_outlier.mean()
            ctl.append({"organism": o, "study": s, "family": f_, "n_labeled": len(t), "n_unjoined": int(lab.cell_type.isna().sum()),
                        "pct_flagged": 100 * fr, "study_pct_labeled_flagged": 100 * overall,
                        "ratio": fr / overall if overall else np.nan})

val, aucs, youd, ronly, ctl = map(pd.DataFrame, (val, aucs, youd, ronly, ctl))
ma_all = pd.concat([pd.read_csv(ROOT / f"results/{o}/mad_sweep/mad_auc.tsv", sep="\t") for o in ORGS])
ma_all = ma_all[(ma_all.in_fig_s4.astype(str) == "True") & ~ma_all.study.str.startswith("pooled")]
auc_all = pd.concat([aucs, ma_all.drop(columns="in_fig_s4")], ignore_index=True)
auc_sum = summ(auc_all, ["organism", "metric"], ["auc_unlabeled_higher"])
auc_sum = auc_sum.merge(summ(aucs, ["organism", "metric"], ["mean_per_sample_auc"]).drop(columns="n_studies"), how="left")
outs = {"validation.tsv": val, "auc_per_study.tsv": auc_all, "auc_summary.tsv": auc_sum,
        "youden_per_study.tsv": youd,
        "youden_summary.tsv": summ(youd, ["organism"], ["optimal_k", "pct_labeled_flagged", "pct_unlabeled_flagged", "youden_j",
                                                        "pct_labeled_flagged_k5", "pct_unlabeled_flagged_k5"]),
        "residual_only_per_study.tsv": ronly,
        "residual_only_summary.tsv": summ(ronly, ["organism", "group"], ["pct_resid_only", "pct_counts_outlier"]),
        "celltype_per_study.tsv": ctl,
        "celltype_summary.tsv": summ(ctl, ["organism", "family"], ["pct_flagged", "ratio"])}
OUT.mkdir(parents=True, exist_ok=True)
for n, d in outs.items():
    d.to_csv(OUT / n, sep="\t", index=False, float_format="%.5g")
git = lambda *x: subprocess.run(["git", "-C", str(REPO), *x], capture_output=True, text=True).stdout.strip()
dv = {}
for o in ORGS:
    dv[f"qc_distribution_manifest_{o}"] = sha(REPO / f"cutoff_eval/results/{o}/qc_distribution/manifest.json")
    dv[f"mad_sweep_manifest_{o}"] = sha(ROOT / f"results/{o}/mad_sweep/manifest.json")
    for s in val[val.organism == o].study:
        dv[f"qc_counts_manifest_{s}"] = sha(ROOT / f"results/{o}/qc_counts/{s}_manifest.json")
man = {"timestamp": datetime.datetime.now().isoformat(timespec="seconds"), "git_commit": git("rev-parse", "HEAD"),
       "script_uncommitted_changes": bool(git("status", "--porcelain", str(Path(__file__)))),
       "script_sha256": sha(__file__), "k_default": K, "nmads": NMADS, "min_cells": MIN_CELLS,
       "reused_from": {"auc": str(BIN / "mad_sweep.py"), "youden_upper": str(BIN / "mad_optimal_k.py"),
                       "family_lookup": str(BIN / "mad_celltype_loss.py"), "nmads": str(BIN / "qc_counts_local.py")},
       "data_version": dv, "inputs": inputs, "outputs": {n: sha(OUT / n) for n in outs}}
(OUT / "manifest.json").write_text(json.dumps(man, indent=1))
pd.set_option("display.width", 250)
for n, d in outs.items():
    if "summary" in n or n == "validation.tsv":
        print(f"== {n}\n{d.round(4).to_string()}")
