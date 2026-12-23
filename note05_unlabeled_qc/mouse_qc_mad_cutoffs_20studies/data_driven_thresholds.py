#!/usr/bin/env python
"""Mouse QC cutoffs (MAD units) on the 20 mouse benchmark studies (2026-12-22).

Copy of sc-manuscript/documents/qc_audit/data_driven_thresholds/data_driven_thresholds.py (2026-12-17); rules, grid and
aggregation unchanged. Changed: study sets (all 20 studies, plus the original seven as a reproduction check), species (mouse
only), data paths, studies without unlabeled cells tolerated (unlabeled values NaN), and three added tables: per-study q1,
old vs new, and cells per metric. "recommended" holds the current cutoffs (2.5/2.5/2/6).
Run: PYTHONNOUSERSITE=1 /home/rschwartz/anaconda3/envs/scanpyenv/bin/python -I data_driven_thresholds.py
Input: mad_sweep_full/<study>/cell_distances.tsv.gz (logs/run_study.sh; raw Gemma MEX, per-sample MADs over all cells with
counts, labeled and unlabeled; a cell is labeled when its barcode is in the Gemma cell type assignment).
Aggregation: flagged fraction per sample, median over samples within study, median over studies. No cells are pooled.
q1: smallest k with that median <= 1% of labeled cells. Configuration cutoff = q1 rounded to the nearest 0.5 MAD (half up).
Mito: studies with chrM genes, without GSE247339.1/.2 (mt-Rnr1/2 only); "mito_all_chrM" keeps those two.
GSE280524 is also left out of "mito" (chrM genes listed, 28 UMIs in total, MAD 0); "mito_with_GSE280524" keeps it.
Outputs: results/*.tsv, manifest.json; figure by make_figure.py.
"""
import datetime, hashlib, json, subprocess, sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
import numpy as np, pandas as pd  # noqa: E402

WS = HERE.parents[2]
RR = HERE / "mad_sweep_full"
ORIG = WS / "sc-manuscript/documents/qc_audit/data_driven_thresholds/results/insample_cutoffs.tsv"
OLD7 = ["GSE124952", "GSE181021.2", "GSE185454", "GSE199460.2", "GSE214244.1", "GSE247339.1", "GSE247339.2"]
NEW13 = ["GSE162079", "GSE190012", "GSE204770.1", "GSE204770.2", "GSE216146", "GSE218572.1", "GSE267545.1", "GSE269482",
         "GSE270951.1", "GSE270951.3", "GSE272098.2", "GSE280524", "GSE287769"]
PIPE = WS / "sc-annotation-pipeline-rachel-dev"; PIPE_TAG = "v2.2.0"
OUT = HERE / "results"; OUT.mkdir(exist_ok=True)
ORGS = {"mus_musculus": OLD7 + NEW13, "mus_musculus_old7": OLD7}  # study sets
MITO_RRNA_ONLY = {"GSE247339.1", "GSE247339.2"}
MITO_NO_COUNTS = {"GSE280524"}  # 13 chrM genes listed but 28 of 30.8 M UMIs: median and MAD of % mito are 0 in every sample
METRICS = ["umi", "genes", "resid", "mito"]
DEF = {"umi": 5, "genes": 5, "resid": 5, "mito": 20, "combined": 5, "mito_all_chrM": 20, "mito_with_GSE280524": 20}
GRID = np.unique(np.round(np.r_[np.arange(-1, 30, 0.01), np.geomspace(30, 500, 150)], 4))
RULES = ["youden", "q1", "q5", "knee10", "knee20", "plateau", "default", "recommended"]
# recommended: current mouse cutoffs, from the seven-study run (fixed values, so LOSO = in-sample)
REC = {o: {"umi": 2.5, "genes": 2.5, "resid": 2, "mito": 6, "mito_all_chrM": 6, "mito_with_GSE280524": 6, "combined": 6} for o in ORGS}
ORG = None
inputs = {}


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()


def gt(x, k):
    return np.nan_to_num(x, nan=-np.inf) > k


def sample_curve(d, sid, grid=GRID):
    """Per-sample fraction with d > k on the grid, median over samples (NaN d never flagged)."""
    if not len(sid): return np.full(len(grid), np.nan)  # study without cells in this group
    rows = []
    for s in np.unique(sid):
        x = np.sort(np.nan_to_num(d[sid == s], nan=-np.inf))
        rows.append((len(x) - np.searchsorted(x, grid, side="right")) / len(x))
    return np.median(rows, axis=0)


def study_frac(sub, flag):
    """Per-sample flagged fraction, median over samples, for U and L of one study."""
    t = pd.DataFrame({"s": sub.sample_id.values, "u": sub.u.values, "f": flag})
    p = t.groupby(["s", "u"]).f.mean().reset_index()
    return p.loc[p.u, "f"].median(), p.loc[~p.u, "f"].median()


def kneedle(L, lo, hi):
    """Kneedle on a decreasing curve: k with the largest gap between the chord and the normalized curve."""
    i = (GRID >= lo) & (GRID <= hi); x, y = GRID[i], L[i]
    if y[0] - y[-1] <= 0: return np.nan
    xn, yn = (x - x[0]) / (x[-1] - x[0]), (y - y[-1]) / (y[0] - y[-1])
    return float(x[int(np.argmax(1 - xn - yn))])


def choose(rule, U, L, metric):
    """U, L: dict study -> curve on GRID, already restricted to training studies."""
    if rule == "default": return DEF[metric]
    if rule == "recommended": return REC[ORG][metric]
    mL = np.median(np.vstack(list(L.values())), axis=0)
    if rule == "youden":
        J = np.nanmedian(np.vstack([U[s] - L[s] for s in L]), axis=0); return float(GRID[int(np.nanargmax(J))]) if np.isfinite(J).any() else np.nan
    if rule in ("q1", "q5"):
        p = 0.01 if rule == "q1" else 0.05; ok = np.where(mL <= p)[0]; return float(GRID[ok[0]]) if len(ok) else np.nan
    if rule == "knee10": return kneedle(mL, 0, 10)
    if rule == "knee20": return kneedle(mL, 0, 20)
    if rule == "plateau":
        step = np.interp(GRID + 1, GRID, mL)
        ok = np.where((GRID >= 0) & (mL - step < 0.001))[0]; return float(GRID[ok[0]]) if len(ok) else np.nan


curves, insample, loso, orpan, perstudy, notes = [], [], [], [], [], {}
for org, sset in ORGS.items():
    ORG = org
    parts = []
    for s in sset:
        f = RR / s / "cell_distances.tsv.gz"; inputs[str(f)] = inputs.get(str(f)) or sha(f)
        parts.append(pd.read_csv(f, sep="\t", usecols=["study", "sample_id", "unlabeled", "d_umi", "d_genes", "d_mito", "d_resid"],
                                 dtype={"sample_id": str}))
    c = pd.concat(parts, ignore_index=True)
    c["u"] = c.unlabeled.astype(str) == "True"
    d = {m: c[f"d_{m}"].to_numpy(float) for m in METRICS}
    d["combined"] = np.fmax.reduce([d[m] for m in METRICS])
    studies = list(dict.fromkeys(c.study))
    has_mito = [s for s in studies if np.isfinite(d["mito"][c.study.values == s]).any()]
    mets = {m: studies for m in ["umi", "genes", "resid", "combined"]}
    d["mito_all_chrM"] = d["mito"]; mets["mito_all_chrM"] = has_mito
    mets["mito"] = [s for s in has_mito if s not in MITO_RRNA_ONLY | MITO_NO_COUNTS]
    d["mito_with_GSE280524"] = d["mito"]; mets["mito_with_GSE280524"] = [s for s in has_mito if s not in MITO_RRNA_ONLY]
    notes[org] = {"studies": studies, "cells": int(len(c)), "n_samples": int(c.groupby("study").sample_id.nunique().sum()),
                  "studies_by_metric": mets, "studies_without_chrM_genes": [s for s in studies if s not in has_mito]}
    idx = {s: np.where(c.study.values == s)[0] for s in studies}
    # per-study curves, per sample then median over samples
    U, L = {}, {}
    for m, ss in mets.items():
        U[m], L[m] = {}, {}
        for s in ss:
            i = idx[s]; uu = c.u.values[i]
            U[m][s] = sample_curve(d[m][i][uu], c.sample_id.values[i][uu])
            L[m][s] = sample_curve(d[m][i][~uu], c.sample_id.values[i][~uu])
            keep = (GRID >= 0) & (GRID <= 30) & (np.isclose(GRID * 10, np.round(GRID * 10)))
            curves.append(pd.DataFrame({"organism": org, "metric": m, "study": s, "k": GRID[keep],
                                        "pct_unlabeled": 100 * U[m][s][keep], "pct_labeled": 100 * L[m][s][keep]}))
        for s in ss:
            i = idx[s]; lb = ~c.u.values[i]
            perstudy.append({"organism": org, "metric": m, "study": s, "n_samples_labeled": len(np.unique(c.sample_id.values[i][lb])),
                             "n_labeled": int(lb.sum()), "n_unlabeled": int((~lb).sum()), "k_q1": choose("q1", U[m], {s: L[m][s]}, m),
                             "pct_labeled_at_old_cutoff": 100 * float(np.interp(REC[org][m], GRID, L[m][s]))})
        print(org, m, "curves done", flush=True)

    def evaluate(m, k, s):
        if not np.isfinite(k): return np.nan, np.nan
        return study_frac(c.iloc[idx[s]], gt(d[m][idx[s]], k))

    # (a)-(c), (e) in-sample: choose on all studies, evaluate every study, median over studies
    kin = {}
    for m, ss in mets.items():
        for r in RULES:
            k = choose(r, U[m], L[m], m); kin[(m, r)] = k
            fr = [evaluate(m, k, s) for s in ss]
            ps_k = [choose(r, {s: U[m][s]}, {s: L[m][s]}, m) for s in ss] if r == "youden" else []
            insample.append({"organism": org, "metric": m, "rule": r, "n_studies": len(ss), "k": k,
                             "pct_unlabeled": 100 * np.nanmedian([x[0] for x in fr]), "pct_labeled": 100 * np.nanmedian([x[1] for x in fr]),
                             "per_study_youden_k_min": min(ps_k) if ps_k else np.nan, "per_study_youden_k_max": max(ps_k) if ps_k else np.nan})
    # (d) leave one study out
    for m, ss in mets.items():
        for r in RULES:
            for s in ss:
                tr = [t for t in ss if t != s]
                if not tr: continue
                k = choose(r, {t: U[m][t] for t in tr}, {t: L[m][t] for t in tr}, m)
                pu, pl = evaluate(m, k, s)
                loso.append({"organism": org, "metric": m, "rule": r, "heldout_study": s, "n_train": len(tr), "k": k,
                             "pct_unlabeled": 100 * pu, "pct_labeled": 100 * pl})
    # OR panels: per-metric cutoffs of one rule (mito: chrM studies only; studies without chrM get no mito flag)
    for r in RULES:
        for mode in ("insample", "loso"):
            rows = []
            for s in studies:
                fl = np.zeros(len(idx[s]), bool); ks = {}
                for m in METRICS:
                    if s not in mets[m] and not (m == "mito" and s in has_mito): continue
                    if mode == "insample": k = kin[(m, r)]
                    else:
                        tr = [t for t in mets[m] if t != s]
                        k = choose(r, {t: U[m][t] for t in tr}, {t: L[m][t] for t in tr}, m) if tr else np.nan
                    ks[m] = k
                    if np.isfinite(k): fl |= gt(d[m][idx[s]], k)
                pu, pl = study_frac(c.iloc[idx[s]], fl)
                rows.append({"organism": org, "rule": r, "mode": mode, "study": s, **{f"k_{m}": ks.get(m, np.nan) for m in METRICS},
                             "pct_unlabeled": 100 * pu, "pct_labeled": 100 * pl})
            orpan += rows
    print(org, "done", flush=True)

IS = pd.DataFrame(insample); LO = pd.DataFrame(loso); OP = pd.DataFrame(orpan)
LS = (LO.groupby(["organism", "metric", "rule"], sort=False)
      .agg(n_heldout=("heldout_study", "size"), median_k=("k", "median"), min_k=("k", "min"), max_k=("k", "max"),
           pct_unlabeled=("pct_unlabeled", "median"), pct_labeled=("pct_labeled", "median")).reset_index())
OS = (OP.groupby(["organism", "rule", "mode"], sort=False)
      .agg(n_studies=("study", "size"), **{f"median_k_{m}": (f"k_{m}", "median") for m in METRICS},
           pct_unlabeled=("pct_unlabeled", "median"), pct_labeled=("pct_labeled", "median")).reset_index())
for df in (IS, LS, OS):
    df["J_pct"] = df.pct_unlabeled - df.pct_labeled
IS.to_csv(OUT / "insample_cutoffs.tsv", sep="\t", index=False, float_format="%.4g")
LO.to_csv(OUT / "loso_per_study.tsv", sep="\t", index=False, float_format="%.4g")
LS.to_csv(OUT / "loso_summary.tsv", sep="\t", index=False, float_format="%.4g")
OP.to_csv(OUT / "or_panel_per_study.tsv", sep="\t", index=False, float_format="%.4g")
OS.to_csv(OUT / "or_panel_summary.tsv", sep="\t", index=False, float_format="%.4g")
pd.concat(curves).to_csv(OUT / "curves_by_study.tsv.gz", sep="\t", index=False, float_format="%.4g")

PS = pd.DataFrame(perstudy); PS.to_csv(OUT / "per_study_q1.tsv", sep="\t", index=False, float_format="%.6g")
q1 = IS[IS.rule == "q1"].set_index(["organism", "metric"]); rec = IS[IS.rule == "recommended"].set_index(["organism", "metric"])
orig = pd.read_csv(ORIG, sep="\t").query("organism == 'mus_musculus' and rule == 'q1'").replace({"metric": {"mito_all7": "mito_all_chrM"}}).set_index("metric")
inputs[str(ORIG)] = sha(ORIG)
rows = []
for m in METRICS + ["combined", "mito_with_GSE280524", "mito_all_chrM"]:
    p = PS[(PS.organism == "mus_musculus") & (PS.metric == m)]; k = q1.loc[("mus_musculus", m), "k"]
    rows.append({"metric": m, "old_cutoff": REC["mus_musculus"][m], "old_q1_exact_published": orig.k.get(m, np.nan),
                 "old_q1_exact_reproduced": q1.loc[("mus_musculus_old7", m), "k"], "new_q1_exact": k,
                 "new_cutoff": float(np.floor(k * 2 + 0.5) / 2), "pct_labeled_at_old_cutoff_20": rec.loc[("mus_musculus", m), "pct_labeled"],
                 "per_study_q1_min": p.k_q1.min(), "per_study_q1_max": p.k_q1.max(), "n_studies": len(p),
                 "n_samples_labeled": p.n_samples_labeled.sum(), "n_labeled_cells": p.n_labeled.sum(), "studies": ",".join(p.study)})
ON = pd.DataFrame(rows); ON.to_csv(OUT / "old_vs_new.tsv", sep="\t", index=False, float_format="%.7g")
print(ON.drop(columns="studies").to_string())

git = lambda dd, *a: subprocess.run(["git", "-C", str(dd), *a], capture_output=True, text=True).stdout.strip()
qc_blob = subprocess.run(["git", "-C", str(PIPE), "show", f"{PIPE_TAG}:bin/qc_utils.py"], capture_output=True).stdout
man = {"timestamp": datetime.datetime.now().astimezone().isoformat(timespec="seconds"),
       "script": str(Path(__file__).resolve()), "script_sha256": sha(__file__), "script_commit": git(HERE, "rev-parse", "HEAD") or None,
       "script_uncommitted_changes": bool(git(HERE, "status", "--porcelain", "--", Path(__file__).name)),
       "data_version": {s: json.load(open(RR / s / "manifest.json"))["data_version"] for s in ORGS["mus_musculus"]},
       "distance_timestamps": {s: json.load(open(RR / s / "manifest.json"))["timestamp"] for s in ORGS["mus_musculus"]},
       "gemma_mex_ingest_timestamps": {s: datetime.datetime.fromtimestamp(max(Path(f).stat().st_mtime for f in
            json.load(open(RR / s / "manifest.json"))["inputs"] if f.endswith("matrix.mtx.gz"))).astimezone().isoformat(timespec="seconds")
            for s in ORGS["mus_musculus"]},
       "mito_genes_present_by_study": {s: json.load(open(RR / s / "manifest.json"))["mito_genes_present_by_study"].get(s) for s in ORGS["mus_musculus"]},
       "skipped_samples": {s: json.load(open(RR / s / "manifest.json"))["skipped_samples"] for s in ORGS["mus_musculus"]},
       "distance_manifests_sha256": {s: sha(RR / s / "manifest.json") for s in ORGS["mus_musculus"]},
       "pipeline": {"repo": str(PIPE), "tag": PIPE_TAG, "commit": git(PIPE, "rev-list", "-n1", PIPE_TAG),
                    "qc_utils_sha256_at_tag": hashlib.sha256(qc_blob).hexdigest()},
       "grid": f"{len(GRID)} k values, -1 to 30 step 0.01, 150 log-spaced 30 to 500", "notes": notes,
       "inputs": inputs, "outputs": {p.name: sha(p) for p in sorted(OUT.glob("*.tsv*"))}}
(HERE / "manifest.json").write_text(json.dumps(man, indent=1, default=str))
pd.set_option("display.width", 250)
print(IS.round(2).to_string()); print(LS.round(2).to_string()); print(OS.round(2).to_string())
