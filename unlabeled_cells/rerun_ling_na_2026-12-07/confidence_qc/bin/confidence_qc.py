#!/usr/bin/env python
"""Does a classifier's confidence (top-class probability) follow cell QC metrics? Spearman rho per sample, summarized per study.

Run: PYTHONNOUSERSITE=1 /home/rschwartz/anaconda3/envs/scanpyenv/bin/python bin/confidence_qc.py
(after bin/cell_qc.py for both organisms). Inputs are listed in bin/sources.py.
For each classifier (scVI RF, scVI kNN, Seurat; whole_cortex reference, 500 cells per type, threshold 0) and each query
sample, Spearman rho between each cell's confidence and each QC metric of results/<organism>/cell_qc/cell_qc.tsv.gz:
log1p total counts, log1p detected genes and percent mitochondrial counts (Note 5 metrics; rho is the same for the
counts and for their logs), and the per-sample MAD distances of Note 5 (d_umi, d_genes two-sided, d_mito upper side,
d_resid the pipeline's genes-vs-counts residual (bin/cell_qc.py), d_combined the cutoff-normalized max
max(d_umi / 5, d_genes / 5, d_mito / 20, d_resid / 5) over the available distances, Rachel 2026-12-09). d_mito is NA for
samples without chrM genes (Ling-2024), so Ling has NA rho for d_mito; study x metric rows with no finite rho are
logged ("SKIP"). Cell sets ("variant"):
  labeled               deployed benchmark run, author-labeled cells (9 human, 7 mouse studies)
  labeled_unlabeled_run the Note 5 run, its labeled cells only (3 human, 7 mouse studies)
  with_unlabeled        the Note 5 run, labeled cells plus the sample's author-unlabeled cells at their native ratio
Scope "all": every cell of the sample (samples with at least MIN_CELLS cells). Scope "within_type": rho within each author
subclass with at least MIN_TYPE cells in the sample; cells of smaller subclasses are pooled by family, and families with at
least MIN_TYPE such cells get their own rho; the sample value is the median over these types. Author-unlabeled cells have no
author type, so they join the subclass and family the classifier predicted. Per study: median over its samples (no pooling of
cells across samples or studies). Per organism: median over studies.
Writes results/<organism>/confidence_qc/rho_by_sample.tsv, rho_by_study.tsv; results/rho_summary.tsv (median, min and max
over studies per organism, classifier, variant, scope and metric); results/figures/confidence_qc_scvi_rf.png with
layout_qa.json; results/manifest.json (input and output sha256, git commit, data_version, timestamp).
--from_cache (2026-12-09): read cells from results/conf_cache/<organism>.parquet (bin/build_conf_cache.py, one pass
over the prediction tables) instead of the prediction tables; the manifest then lists the cache and its manifest as inputs.
--combined unscaled (Rachel, 2026-12-17): d_combined is recomputed from the stored distances as the plain largest of the
four, max(d_umi, d_genes, d_mito, d_resid) over the available ones (no division by the pipeline defaults), for Figure S4E
with the unscaled combined filter. --results_in names the results folder to read (cell_qc, conf_cache; default
<code>/results, or $CQ_RESULTS) and --outdir a new folder for every output (default: the same folder).
"""
import argparse, datetime, glob, hashlib, json, os, subprocess, sys
import numpy as np, pandas as pd
from scipy.stats import spearmanr

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sources import ORG, METHODS, pred_files  # noqa: E402
BPH = "/space/grp/rschwartz/rschwartz/benchmark-post-hoc"
sys.path.insert(0, BPH)
import figstyle as fs  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ap = argparse.ArgumentParser(); ap.add_argument("--from_cache", action="store_true")
ap.add_argument("--combined", choices=["stored", "unscaled"], default="stored")
ap.add_argument("--results_in", default=os.environ.get("CQ_RESULTS", f"{ROOT}/results"))
ap.add_argument("--outdir", default=None); ARGS = ap.parse_args()
RES = ARGS.results_in
OUTRES = ARGS.outdir or RES
MIN_CELLS, MIN_TYPE = 20, 50
METRICS = ["log1p_total_counts", "log1p_n_genes", "pct_mito", "d_umi", "d_genes", "d_mito", "d_resid", "d_combined"]
MNAME = {"log1p_total_counts": "UMI counts", "log1p_n_genes": "Detected genes", "pct_mito": "% mitochondrial counts"}
VARIANTS = ["labeled", "labeled_unlabeled_run", "with_unlabeled"]
INPUTS = {}
CACHE_DIR = f"{RES}/conf_cache"
_CACHE = {}


def load_cache(org, run, method, study):
    """Same cells and columns as load(), from the local cache."""
    if org not in _CACHE:
        f = f"{CACHE_DIR}/{org}.parquet"
        INPUTS[f] = sha(f); INPUTS[f"{CACHE_DIR}/manifest.json"] = sha(f"{CACHE_DIR}/manifest.json")
        c = pd.read_parquet(f)
        for k in ["run", "method", "study", "subclass", "family"]: c[k] = c[k].astype(object)
        _CACHE[org] = {k: g.drop(columns=["run", "method"]) for k, g in c.groupby(["run", "method", "study"], sort=False)}
    d = _CACHE[org].get((run, method, study))
    return pd.DataFrame() if d is None else d.reset_index(drop=True)


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()


def load(org, run, method, study):
    """Cells of one run with confidence and the type used within type (author type; predicted type for unlabeled cells)."""
    out = []
    for f in pred_files(org, run, method, study):
        INPUTS[f] = sha(f)
        if run == "deployed":
            t = pd.read_csv(f, sep="\t", dtype={"sample_id": str, "cell_id": str},
                            usecols=["sample_id", "cell_id", "subclass", "family", "confidence"])
            t["author_unlabeled"] = False
        else:  # unlabeled_qc table; families from the sibling predicted_meta table (author and predicted)
            t = pd.read_csv(f, sep="\t", dtype={"sample_id": str, "cell_id": str},
                            usecols=["author_unlabeled", "sample_id", "cell_id", "subclass", "predicted_subclass", "confidence"])
            # rerun copy (2026-12-08): sibling predicted_meta file by name, no directory listing on /cosmos
            pm = [f.replace("/unlabeled_qc/", "/predicted_meta/").replace(".unlabeled_cells.0.0.tsv.gz", ".predictions.0.0.tsv.gz")]
            pm = [x for x in pm if os.path.exists(x)]
            fam = {}
            if pm:
                INPUTS[pm[0]] = sha(pm[0])
                p = pd.read_csv(pm[0], sep="\t", usecols=["subclass", "family", "predicted_subclass", "predicted_family"])
                fam = {**dict(zip(p.predicted_subclass, p.predicted_family)), **dict(zip(p.subclass, p.family))}
            t["author_unlabeled"] = t.author_unlabeled.astype(str) == "True"
            t.loc[t.author_unlabeled, "subclass"] = t.loc[t.author_unlabeled, "predicted_subclass"]
            t["family"] = t.subclass.map(fam)
            out.append(t.drop(columns="predicted_subclass")); continue
        out.append(t)
    d = pd.concat(out, ignore_index=True) if out else pd.DataFrame()
    return d.assign(study=study)


def rho(x, y):
    ok = np.isfinite(x) & np.isfinite(y)
    if ok.sum() < 3 or np.ptp(x[ok]) == 0 or np.ptp(y[ok]) == 0: return np.nan
    return spearmanr(x[ok], y[ok]).statistic


def per_sample(d):
    rows = []
    for sid, s in d.groupby("sample_id"):
        base = {"study": s.study.iloc[0], "sample_id": sid, "n_cells": len(s), "n_unlabeled": int(s.author_unlabeled.sum())}
        conf = s.confidence.values
        # within-type groups: subclasses with >= MIN_TYPE cells, the rest pooled by family
        n_sub = s.subclass.map(s.subclass.value_counts())
        big = n_sub >= MIN_TYPE
        groups = [g for _, g in s[big].groupby("subclass")]
        groups += [g for _, g in s[~big].groupby("family") if len(g) >= MIN_TYPE]
        for m in METRICS:
            v = s[m].values.astype(float)
            r_all = rho(conf, v) if len(s) >= MIN_CELLS else np.nan
            rt = [rho(g.confidence.values, g[m].values.astype(float)) for g in groups]
            rt = [r for r in rt if np.isfinite(r)]
            rows.append({**base, "metric": m, "scope": "all", "rho": r_all, "n_types": np.nan})
            rows.append({**base, "metric": m, "scope": "within_type", "rho": np.median(rt) if rt else np.nan, "n_types": len(rt),
                         "cells_in_types": int(sum(len(g) for g in groups))})
    return rows


by_sample = []
for org, o in ORG.items():
    qcf = f"{RES}/{org}/cell_qc/cell_qc.tsv.gz"; INPUTS[qcf] = sha(qcf)
    qc = pd.read_csv(qcf, sep="\t", dtype={"sample_id": str, "cell_id": str}).drop(columns=["study", "author_unlabeled"])
    if ARGS.combined == "unscaled":  # plain max of the available distances (2026-12-17)
        qc["d_combined"] = np.nanmax(qc[["d_umi", "d_genes", "d_mito", "d_resid"]].values.astype(float), axis=1)
    for m in METHODS:
        for variant in VARIANTS:
            run, studies = ("deployed", o["studies"]) if variant == "labeled" else ("unlabeled", o["unlabeled_studies"])
            for st in studies:
                d = (load_cache if ARGS.from_cache else load)(org, run, m, st)
                if d.empty: continue
                if variant == "labeled_unlabeled_run": d = d[~d.author_unlabeled]
                n0 = len(d)
                d = d.merge(qc, on=["sample_id", "cell_id"], how="inner")
                assert len(d) == n0, (org, m, variant, st, n0, len(d))  # every scored cell has QC (cell_qc manifest)
                for r in per_sample(d):
                    by_sample.append({"organism": org, "method": m, "variant": variant, **r})
        print(org, m, flush=True)
S = pd.DataFrame(by_sample)
agg = lambda g: pd.Series({"median_rho": g.rho.median(), "q25_rho": g.rho.quantile(0.25), "q75_rho": g.rho.quantile(0.75),
                           "n_samples": int(g.rho.notna().sum()), "n_cells": int(g.n_cells.sum()), "n_unlabeled": int(g.n_unlabeled.sum())})
K = ["organism", "method", "variant", "scope", "metric"]
B = S.groupby(K + ["study"]).apply(agg).reset_index()
for r in B[B.median_rho.isna()][K + ["study"]].drop_duplicates().itertuples(index=False):  # e.g. Ling-2024 d_mito, d_combined
    print("SKIP no finite rho:", *r, flush=True)
T = (B.groupby(K).median_rho.agg(median_over_studies="median", min_over_studies="min", max_over_studies="max",
                                 n_studies=lambda x: int(x.notna().sum())).reset_index())
outs = []
for org in ORG:
    od = f"{OUTRES}/{org}/confidence_qc"; os.makedirs(od, exist_ok=True)
    S[S.organism == org].to_csv(f"{od}/rho_by_sample.tsv", sep="\t", index=False, float_format="%.4g")
    B[B.organism == org].to_csv(f"{od}/rho_by_study.tsv", sep="\t", index=False, float_format="%.4g")
    outs += [f"{od}/rho_by_sample.tsv", f"{od}/rho_by_study.tsv"]
T.to_csv(f"{OUTRES}/rho_summary.tsv", sep="\t", index=False, float_format="%.4g"); outs.append(f"{OUTRES}/rho_summary.tsv")
print(T[(T.scope == "all") | (T.method == "scvi_rf")].query("metric in @MNAME").round(3).to_string())

# Figure: scVI RF, one panel per Note 5 metric; studies on x (human, then mouse), median rho over samples (marker) and
# interquartile range over samples (bar); labeled (deployed run) and with unlabeled cells side by side; filled = all cells,
# open = within type.
OFF = {"labeled": -0.17, "with_unlabeled": 0.17}
MK = {"labeled": "o", "with_unlabeled": "^"}
xs = [(org, s) for org in ORG for s in ORG[org]["studies"]]
fig, axes = plt.subplots(3, 1, figsize=(fs.FULL_W, 175 * fs.MM), sharex=True)
for ax, met in zip(axes, MNAME):
    for i, (org, st) in enumerate(xs):
        c = fs.ORGANISM_COLORS[org]
        for v in OFF:
            for scope, dx in (("all", -0.05), ("within_type", 0.05)):
                r = B[(B.organism == org) & (B.method == "scvi_rf") & (B.variant == v) & (B.scope == scope) & (B.metric == met) & (B.study == st)]
                if r.empty or not np.isfinite(r.median_rho.iloc[0]): continue
                x = i + OFF[v] + dx
                ax.plot([x, x], [r.q25_rho.iloc[0], r.q75_rho.iloc[0]], color=c, lw=1, alpha=0.6, zorder=2)
                ax.scatter(x, r.median_rho.iloc[0], marker=MK[v], s=34, zorder=3, linewidths=1.1,
                           facecolor=c if scope == "all" else "white", edgecolor=c)
    ax.axhline(0, color="#888888", lw=0.8, ls=":")
    ax.axvline(len(ORG["homo_sapiens"]["studies"]) - 0.5, color="#BBBBBB", lw=0.8)
    ax.set_ylabel(MNAME[met].replace("% mitochondrial counts", "% mito"))
    ax.set_ylim(-0.8, 0.8); ax.set_yticks([-0.5, 0, 0.5])
axes[-1].set_xticks(range(len(xs)), [s for _, s in xs], rotation=90)
fig.supylabel("Spearman rho, confidence vs. QC metric", fontsize=fs.AX)
axes[-1].set_xlim(-0.6, len(xs) - 0.4)
h = [Line2D([], [], marker="s", ls="", color=fs.ORGANISM_COLORS[o], ms=7, label={"homo_sapiens": "Human", "mus_musculus": "Mouse"}[o]) for o in ORG]
h += [Line2D([], [], marker=MK[v], ls="", color="#555555", ms=7, label={"labeled": "Labeled cells", "with_unlabeled": "With unlabeled cells"}[v]) for v in OFF]
h += [Line2D([], [], marker="o", ls="", markerfacecolor="#555555", markeredgecolor="#555555", ms=7, label="All cells"),
      Line2D([], [], marker="o", ls="", markerfacecolor="white", markeredgecolor="#555555", ms=7, label="Within type")]
fig.legend(handles=h, loc="upper center", ncol=3, bbox_to_anchor=(0.55, 1.0), columnspacing=1.2, handletextpad=0.3)
fig.tight_layout(rect=(0, 0, 1, 0.9))
for ax, L in zip(axes, "ABC"):
    ax.text(-0.02, 1.02, L, transform=ax.transAxes, fontsize=fs.LET, fontweight="bold", va="bottom", ha="right")
os.makedirs(f"{OUTRES}/figures", exist_ok=True)
png = f"{OUTRES}/figures/confidence_qc_scvi_rf.png"
fs.save(fig, png, qa_json=f"{OUTRES}/figures/layout_qa.json")
outs += [png]

git = lambda repo, *x: subprocess.run(["git", "-C", repo, *x], capture_output=True, text=True).stdout.strip()
json.dump({"timestamp": datetime.datetime.now().isoformat(timespec="seconds"), "git_commit": git(ROOT, "rev-parse", "HEAD"),
           "script_uncommitted_changes": bool(git(ROOT, "status", "--porcelain", "--", os.path.abspath(__file__))),
           "data_version": {org: {"deployed": o["deployed"], "unlabeled": o["unlabeled"], "reference": "whole_cortex",
                                  "ref_cells_per_type": 500, "cutoff": 0} for org, o in ORG.items()},
           "settings": {"from_cache": ARGS.from_cache, "combined": ARGS.combined, "results_in": RES, "min_cells": MIN_CELLS, "min_type_cells": MIN_TYPE, "metrics": METRICS},
           "outputs": {p: sha(p) for p in outs}, "n_inputs": len(INPUTS),
           "inputs": {**INPUTS, fs.PALETTE_TSV: sha(fs.PALETTE_TSV), f"{BPH}/figstyle.py": sha(f"{BPH}/figstyle.py")}},
          open(f"{OUTRES}/manifest.json", "w"), indent=1)
