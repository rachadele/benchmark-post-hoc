#!/usr/bin/env python
"""MAD and Scrublet numbers of Supplementary Note 5 with the current and the variant author-unlabeled group.

Run: PYTHONNOUSERSITE=1 python -I bin/qc_old_vs_new.py --organism homo_sapiens|mus_musculus
MAD distances and Scrublet calls are per sample over every barcode, so they do not depend on the grouping; only the
unlabeled flag of the unknown-mapped cells changes. Grouping "old" = current analysis, "new" = unknown-mapped added.
Functions youden_upper, auc: qc_audit/s4_unscaled_combined.py; sample_curve, GRID, rounding: all_human_cutoffs.py.
Combined = plain largest of the available distances (unscaled, Figure S4 rule; without mito where no chrM genes exist).
AUC and Youden k: cells pooled within a study, then over studies (the rule behind the quoted text values); every flagged
fraction: per sample, median within study, median over studies. auc_sample_mean: per sample, mean within study.
"""
import argparse, sys
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from common import *
import numpy as np
from scipy.stats import rankdata

org = argparse.ArgumentParser(); org.add_argument("--organism", required=True, choices=sorted(ORG)); org = org.parse_args().organism
BPH = WS / "benchmark-post-hoc/note05_unlabeled_qc/unlabeled_cells"; RR = BPH / "rerun_ling_na_2026-12-07/qc_mask_overlap/results" / org
OLDR = BPH / "qc_mask_overlap/results" / org
DDT = WS / "sc-manuscript/documents/qc_audit/data_driven_thresholds"; AH = DDT / "all_human"
RUNS = WS / "benchmark-tracking/unattended/runs/ling_counts_20261208T1838/qc_mask_overlap/results" / org
S4_OLD = {"homo_sapiens": ["GSE157827", "GSE211870", "GSE237718", "Ling-2024"], "mus_musculus": STUDIES["mus_musculus"]}[org]
ADD = {"homo_sapiens": ["GSE144136", "GSE180928.1"], "mus_musculus": []}[org]
NEW5 = ["CMC", "GSE144136", "GSE174332", "GSE180928.1", "Mathys-2023"]
M = ["umi", "genes", "resid", "mito"]; ALLM = M + ["combined"]
GRID = np.unique(np.round(np.r_[np.arange(-1, 30, 0.01), np.geomspace(30, 500, 150)], 4))
MIN_AUC = 20
inputs = {}
def reg(p): p = need(p); inputs[str(p)] = sha(p); return p
def auc(score, unl):
    r = rankdata(score); n1, n0 = unl.sum(), (~unl).sum()
    return (r[unl].sum() - n1 * (n1 + 1) / 2) / (n1 * n0) if n1 and n0 else np.nan
def youden_upper(d, unl):
    o = np.argsort(-d, kind="mergesort"); x, u = d[o], unl[o]
    tp, fp = np.cumsum(u), np.cumsum(~u); last = np.r_[x[1:] != x[:-1], True]
    j = tp[last] / u.sum() - fp[last] / (~u).sum(); i = int(np.argmax(j)); xs = x[last]
    return (xs[i + 1] if i + 1 < len(xs) else -np.inf), j[i]
def sample_curve(d, sid):
    rows = []
    for g in pd.Series(np.nan_to_num(d, nan=-np.inf)).groupby(sid):
        x = np.sort(g[1].values); rows.append((len(x) - np.searchsorted(x, GRID, side="right")) / len(x))
    return np.median(rows, axis=0)

ID = {"study": str, "sample_id": str, "cell_id": str}
USE = ["study", "sample_id", "cell_id", "unlabeled", "d_umi", "d_genes", "d_mito", "d_resid"]
c = pd.read_csv(reg(RR / "mad_sweep_full/cell_distances.tsv.gz"), sep="\t", usecols=USE, dtype=ID)
c = c[c.study.isin(S4_OLD)]
if org == "homo_sapiens":
    n = pd.read_csv(reg(AH / "mad_sweep_full/cell_distances.tsv.gz"), sep="\t", usecols=USE, dtype=ID)
    c = pd.concat([c, n[n.study.isin(NEW5)]], ignore_index=True)
if set(c.study) != set(STUDIES[org]): sys.exit(f"ERROR: studies {set(c.study) ^ set(STUDIES[org])}")
fl = []
for s in STUDIES[org]:
    f = [p for p in ((AH / "qc_counts" if s in NEW5 else RR / "qc_counts") / f"{s}_cell_flags.tsv.gz", OLDR / f"qc_counts/{s}_cell_flags.tsv.gz") if p.exists()]
    if not f: sys.exit(f"ERROR: no QC_COUNTS flags for {s}")
    fl.append(pd.read_csv(reg(f[0]), sep="\t", usecols=["study", "sample_id", "cell_id", "predicted_doublet"], dtype=ID))
c = c.merge(pd.concat(fl).drop_duplicates(["study", "sample_id", "cell_id"]), on=["study", "sample_id", "cell_id"], how="left", validate="1:1")
if c.predicted_doublet.isna().any(): sys.exit("ERROR: cells without a Scrublet flag")
c["dbl"] = c.predicted_doublet.astype(str) == "True"
c["u_old"] = c.unlabeled.astype(str) == "True"
c["unk"] = False
for s in STUDIES[org]:
    lab = unknown_labels(org, s) - {"NA", ""}
    a = read_cta(org, s); inputs[f"{ORG[org]['src']}/cell_type_assignments/{s}.celltypes.tsv"] = sha(ORG[org]["src"] / f"cell_type_assignments/{s}.celltypes.tsv")
    a = a[a.cell_type.str.strip().isin(lab)]
    if len(a):
        i = c.study.values == s; k = pd.MultiIndex.from_arrays([c.sample_id[i], c.cell_id[i]]).isin(pd.MultiIndex.from_frame(a[["sample_id", "cell_id"]]))
        c.loc[i, "unk"] = k; print(s, "unknown-mapped", len(a), "with distances", int(k.sum()), "already unlabeled", int((k & c.u_old[i].values).sum()), flush=True)
c["u_new"] = c.u_old | c.unk
c["d_combined"] = np.fmax.reduce([c[f"d_{m}"].to_numpy(float) for m in M])
st = c.study.values; sid = c.sample_id.values

# configuration cutoffs from disk
if org == "homo_sapiens":
    t = pd.read_csv(reg(AH / "results/cutoffs_by_rate.tsv"), sep="\t").query("chosen_on == 'all9' and rate_pct == 1 and study == 'median_over_studies'")
    K = dict(zip(t.metric, t.k_configuration))
else:
    t = pd.read_csv(reg(DDT / "checks/results/full_mask_summary.tsv"), sep="\t")
    t = t[(t.organism == org) & (t.cutoffs == "new") & (t.rule == "full_mask") & (t.aggregation == "sample_median")]
    K = {m: float(t[f"k_{m}"].iloc[0]) for m in M}
if sorted(K) != sorted(M): sys.exit(f"ERROR: configuration cutoffs {K}")
print("configuration cutoffs", K, flush=True)
gt = lambda x, k: np.nan_to_num(np.asarray(x, float), nan=-np.inf) > k
F = pd.DataFrame({m: gt(c[f"d_{m}"], K[m]) for m in M}); F["mad_or"] = F[M].any(axis=1); F["doublet"] = c.dbl.values; F["full_mask"] = F.mad_or | F.doublet
has_mito = {s for s in STUDIES[org] if np.isfinite(c.d_mito.values[st == s].astype(float)).any()}

ds = {}
for s in S4_OLD + ADD:
    p = [q for q in (OUT / "scrublet/results" / org / "doublet_scores" / f"{s}_doublet_scores.tsv.gz", RUNS / f"doublet_scores/{s}_doublet_scores.tsv.gz",
                     RR / f"doublet_scores/{s}_doublet_scores.tsv.gz", OLDR / f"doublet_scores/{s}_doublet_scores.tsv.gz") if q.exists()]
    if not p: sys.exit(f"ERROR: no doublet scores for {s}")
    ds[s] = pd.read_csv(reg(p[0]), sep="\t", usecols=["study", "sample_id", "cell_id", "doublet_score"], dtype=ID)
c = c.merge(pd.concat(ds.values()).drop_duplicates(["study", "sample_id", "cell_id"]), on=["study", "sample_id", "cell_id"], how="left", validate="1:1")

per, fr, cut = [], [], []
for g in ("old", "new"):
    u = c[f"u_{g}"].values
    s4 = S4_OLD + (ADD if g == "new" else [])
    for s in s4:
        i = st == s
        for m in ALLM:
            if m == "mito" and s not in has_mito: continue
            d, uu = c[f"d_{m}"].values[i].astype(float), u[i]; ok = np.isfinite(d) | np.isposinf(d); d, uu, ss = d[ok], uu[ok], sid[i][ok]
            k, j = youden_upper(d, uu)
            ps = pd.DataFrame({"s": ss, "u": uu, "f": d > k}).groupby(["s", "u"]).f.mean().reset_index()
            sa = [auc(q.d.values, q.u.values) for _, q in pd.DataFrame({"s": ss, "u": uu, "d": d}).groupby("s") if q.u.sum() >= MIN_AUC and (~q.u).sum() >= MIN_AUC]
            per.append(dict(organism=org, grouping=g, study=s, metric=m, n_unlabeled=int(uu.sum()), n_labeled=int((~uu).sum()), auc=auc(d, uu),
                            auc_sample_mean=np.mean(sa) if sa else np.nan, n_samples_auc=len(sa), k_optimal=k, youden_j=j,
                            pct_unlabeled_at_optimum=100 * ps[ps.u].f.median(), pct_labeled_at_optimum=100 * ps[~ps.u].f.median()))
        t = c[i & c.doublet_score.notna().values]
        sa = [auc(q.doublet_score.values, q[f"u_{g}"].values) for _, q in t.groupby("sample_id") if q[f"u_{g}"].sum() >= MIN_AUC and (~q[f"u_{g}"]).sum() >= MIN_AUC]
        per.append(dict(organism=org, grouping=g, study=s, metric="doublet_score", n_unlabeled=int(t[f"u_{g}"].sum()), n_labeled=int((~t[f"u_{g}"]).sum()),
                        auc=np.mean(sa) if sa else auc(t.doublet_score.values, t[f"u_{g}"].values), n_samples_auc=len(sa)))
    # fractions flagged at the configuration cutoffs
    sets = [("unlabeled", u), ("labeled", ~u)] + ([("unknown_mapped_only", c.unk.values)] if g == "new" else [])
    for name, mask in sets:
        t = F[mask].groupby([st[mask], sid[mask]])
        a = t.mean(); a.index.names = ["study", "sample_id"]
        for agg in ("median", "mean"):
            b = getattr(a.groupby("study"), agg)()
            for s, r in b.iterrows():
                for col in F.columns:
                    if col == "mito" and s not in has_mito: continue
                    fr.append(dict(organism=org, grouping=g, group=name, study=s, in_s4=s in s4, rule=col, sample_aggregation=agg, pct=100 * r[col], n_samples=int((a.index.get_level_values(0) == s).sum())))
    # does the 1%-of-labeled rule still give the same configuration cutoffs?
    for m in M:
        on = [s for s in STUDIES[org] if m != "mito" or s in has_mito]
        if org == "mus_musculus" and m == "mito": on = [s for s in on if not s.startswith("GSE247339")]  # mt-Rnr1/2 only: left out when choosing k (data_driven_thresholds README)
        L = np.median([sample_curve(c[f"d_{m}"].values[(st == s) & ~u].astype(float), sid[(st == s) & ~u]) for s in on], axis=0)
        k = float(GRID[np.where(L <= 0.01)[0][0]])
        cut.append(dict(organism=org, grouping=g, metric=m, n_studies=len(on), k_exact=k, k_rounded=float(np.floor(k * 2 + 0.5) / 2), k_configuration=K[m]))
    print(g, "done", flush=True)
P, FR, CU = map(pd.DataFrame, (per, fr, cut))
o = OUT / "results" / org; o.mkdir(parents=True, exist_ok=True)
P.to_csv(o / "mad_per_study.tsv", sep="\t", index=False, float_format="%.6g")
FR.to_csv(o / "configuration_flags_per_study.tsv", sep="\t", index=False, float_format="%.6g")
CU.to_csv(o / "labeled_1pct_cutoffs.tsv", sep="\t", index=False, float_format="%.6g")
import json, datetime
json.dump({"timestamp": datetime.datetime.now().astimezone().isoformat(timespec="seconds"), "script_sha256": sha(__file__), "data_version": ORG[org]["src"].name, "inputs": inputs}, open(o / "qc_manifest.json", "w"), indent=1)
print(P.groupby(["grouping", "metric"]).agg(n=("study", "size"), auc=("auc", "mean"), k=("k_optimal", "median"), U=("pct_unlabeled_at_optimum", "median"), L=("pct_labeled_at_optimum", "median")).round(3).to_string())
x = FR[FR.sample_aggregation == "median"]; print(x[x.in_s4].groupby(["grouping", "group", "rule"]).pct.median().unstack().round(3).to_string())
print("labeled, every benchmark study:"); print(x[x.group == "labeled"].groupby(["grouping", "rule"]).pct.median().unstack().round(3).to_string()); print(CU.to_string())
