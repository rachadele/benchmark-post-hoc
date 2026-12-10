#!/usr/bin/env python
"""Optimal MAD threshold per study and metric (Youden's J), set beside the confidence-threshold optimum of Figure S4.

Run: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python bin/mad_optimal_k.py   (from qc_mask_overlap/; reads saved outputs only)
MAD: for each Figure S4 study (in_fig_s4 in results/<organism>/mad_sweep_full/mad_sweep_full.tsv) and metric (combined, umi,
genes, mito), a cell is flagged when its MAD distance > k. Two choices of k, both maximising J = TPR - FPR (TPR = unlabeled
cells flagged / unlabeled, FPR = labeled cells flagged / labeled):
  "exact": k over every observed distance in results/<organism>/mad_sweep_full/cell_distances.tsv.gz (the same rule as
           cutoff_eval/bin/optimal_threshold.py uses for confidence; mito excludes cells with NA % mito);
  "grid":  k over the finite rows of mad_sweep_full.tsv (0.05 steps to 10, then log steps).
Confidence: cutoff_eval/results/manuscript_figure/optimal_threshold.tsv (bin/optimal_threshold.py there), per classifier
and pooled over classifiers (every classifier-study row).
Writes results/mad_optimal_k/: mad_optimal_k_per_study.tsv, optimal_threshold_summary.tsv (median over studies, with
min and max, per organism, filter and method) and manifest.json.
Ling-2024 rule (2026-12-08, rerun copy): a study with no finite d_mito (no chrM genes in its Gemma matrices; Ling-2024)
is left out of mad_mito and of mad_combined, because its d_combined would silently omit mito. Any other study x metric
with no finite distance is skipped too. Skips go to stdout and to manifest.json ("skipped").
Combined (cutoff-normalized max, Rachel 2026-12-09): d_combined = max_i(d_i / c_i), c = 5 (UMI, genes, resid), 20 (mito),
as bin/mad_sweep.py. Its threshold is reported on the MAD-cutoff scale k of the sweep (flag when d_combined > k / 5), so
the exact rule stores 5 x the optimal d_combined cut and the grid rule the sweep's k; k = 5 is the pipeline default.
"""
import datetime, hashlib, json, subprocess
from pathlib import Path
import numpy as np, pandas as pd

ROOT = Path(__file__).resolve().parent.parent
REPO = ROOT.parent
ORGS = ["homo_sapiens", "mus_musculus"]
METRICS = ["combined", "umi", "genes", "mito"]
CONF = REPO / "cutoff_eval/results/manuscript_figure/optimal_threshold.tsv"
OUT = ROOT / "results/mad_optimal_k"


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()


def youden_upper(d, unl):
    """k over observed distances maximising TPR - FPR for the rule distance > k (k = next lower distance)."""
    order = np.argsort(-d, kind="mergesort")
    x, u = d[order], unl[order]
    tp, fp = np.cumsum(u), np.cumsum(~u)
    last = np.r_[x[1:] != x[:-1], True]
    tpr, fpr = tp[last] / u.sum(), fp[last] / (~u).sum()
    j = tpr - fpr
    i = int(np.argmax(j))
    xs = x[last]
    k = xs[i + 1] if i + 1 < len(xs) else -np.inf  # flag cells with distance > k, i.e. >= xs[i]
    return k, tpr[i], fpr[i], j[i]


rows, skipped, inputs = [], [], {str(CONF): sha(CONF)}
for o in ORGS:
    sw_f, cd_f = ROOT / f"results/{o}/mad_sweep_full/mad_sweep_full.tsv", ROOT / f"results/{o}/mad_sweep_full/cell_distances.tsv.gz"
    inputs[str(sw_f)], inputs[str(cd_f)] = sha(sw_f), sha(cd_f)
    sw = pd.read_csv(sw_f, sep="\t", dtype={"nmads": str})
    studies = sorted(sw.loc[sw.in_fig_s4.astype(str) == "True", "study"].unique())
    studies = [s for s in studies if not s.startswith("pooled")]
    cd = pd.read_csv(cd_f, sep="\t", dtype={"sample_id": str})
    cd["unlabeled"] = cd.unlabeled.astype(str) == "True"
    for s in studies:
        c = cd[cd.study == s]
        no_mito = not np.isfinite(c.d_mito.values.astype(float)).any()
        for m in METRICS:
            t = c[np.isfinite(c[f"d_{m}"].values.astype(float))]
            if t.empty or (no_mito and m == "combined"):
                why = "no finite values" if t.empty else "no finite d_mito, so d_combined would omit mito"
                print(f"SKIP {o} {s} mad_{m}: {why}", flush=True)
                skipped.append({"organism": o, "study": s, "filter": f"mad_{m}", "reason": why})
                continue
            k, tpr, fpr, j = youden_upper(t[f"d_{m}"].values, t.unlabeled.values)
            if m == "combined":
                k = 5 * k  # d_combined > k_norm  <=>  MAD cutoff k = 5 * k_norm (mad_sweep.py K_REF)
            rows.append({"organism": o, "study": s, "filter": f"mad_{m}", "rule": "exact", "threshold": k,
                         "pct_unlabeled_flagged": 100 * tpr, "pct_labeled_flagged": 100 * fpr, "youden_j": j})
            g = sw[(sw.study == s) & (sw.metric == m) & ~sw.nmads.isin(["default", "inf", "-inf"])].copy()
            g["k"] = g.nmads.astype(float)
            g = g[np.isfinite(g.k)]
            r = g.loc[(g.tpr_unlabeled_flagged - g.fpr_labeled_flagged).idxmax()]
            rows.append({"organism": o, "study": s, "filter": f"mad_{m}", "rule": "grid", "threshold": r.k,
                         "pct_unlabeled_flagged": 100 * r.tpr_unlabeled_flagged, "pct_labeled_flagged": 100 * r.fpr_labeled_flagged,
                         "youden_j": r.tpr_unlabeled_flagged - r.fpr_labeled_flagged})
conf = pd.read_csv(CONF, sep="\t")
for r in conf.itertuples():
    rows.append({"organism": r.organism, "study": r.study, "filter": f"confidence_{r.method}", "rule": "exact",
                 "threshold": r.optimal_threshold, "pct_unlabeled_flagged": 100 * r.tpr_unlabeled_unknown,
                 "pct_labeled_flagged": 100 * r.fpr_labeled_unknown, "youden_j": r.youden_j})
    rows.append({"organism": r.organism, "study": r.study, "filter": "confidence_pooled", "rule": "exact",
                 "threshold": r.optimal_threshold, "pct_unlabeled_flagged": 100 * r.tpr_unlabeled_unknown,
                 "pct_labeled_flagged": 100 * r.fpr_labeled_unknown, "youden_j": r.youden_j})
ps = pd.DataFrame(rows)
summ = []
for (o, f, ru), g in ps.groupby(["organism", "filter", "rule"], sort=False):
    d = {"organism": o, "filter": f, "rule": ru, "n_rows": len(g), "n_studies": g.study.nunique()}
    for c in ("threshold", "pct_labeled_flagged", "pct_unlabeled_flagged", "youden_j"):
        d[f"median_{c}"], d[f"min_{c}"], d[f"max_{c}"] = g[c].median(), g[c].min(), g[c].max()
    summ.append(d)
summ = pd.DataFrame(summ)
OUT.mkdir(parents=True, exist_ok=True)
ps.to_csv(OUT / "mad_optimal_k_per_study.tsv", sep="\t", index=False, float_format="%.5g")
summ.to_csv(OUT / "optimal_threshold_summary.tsv", sep="\t", index=False, float_format="%.5g")
git = lambda *x: subprocess.run(["git", "-C", str(REPO), *x], capture_output=True, text=True).stdout.strip()
man = {"timestamp": datetime.datetime.now().isoformat(timespec="seconds"), "git_commit": git("rev-parse", "HEAD"),
       "script_sha256": sha(__file__), "data_version": {"mad_sweep_full_manifest": {o: sha(ROOT / f"results/{o}/mad_sweep_full/manifest.json") for o in ORGS}},
       "skipped": skipped, "inputs": inputs, "outputs": {n: sha(OUT / n) for n in ("mad_optimal_k_per_study.tsv", "optimal_threshold_summary.tsv")}}
(OUT / "manifest.json").write_text(json.dumps(man, indent=1))
pd.set_option("display.width", 250)
print(summ[["organism", "filter", "rule", "n_studies", "median_threshold", "min_threshold", "max_threshold",
            "median_pct_labeled_flagged", "median_pct_unlabeled_flagged", "median_youden_j"]].round(3).to_string())
