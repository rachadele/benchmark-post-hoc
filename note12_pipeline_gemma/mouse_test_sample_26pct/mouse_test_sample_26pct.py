"""Why the mouse QC check sample (GSE185454 GSM5615602, sample_id 1010394) flagged 26.3% of cells at the mouse
configuration (umi 2.5, genes 2.5, residual 2, mito 6). Read only. Aggregate counts only.

Runs the draft pipeline's own qc_utils (branch qc-data-driven-mads, imported, not edited) on
  A. the h5ad used by tests/test_mito_genes.py and the pipeline_mads_draft check (author-labeled cells only),
  B. the full sample from the MEX matrix (all barcodes, labeled and unlabeled),
  C. the labeled cells of B (same cells as A; checks that A differs from B only by the cell set).
Then reads the audit per-cell distances (all 7 mouse studies) for the per-sample flagged distribution.
Writes per_metric.tsv, mad_stats.tsv, audit_sample_1010394.tsv, audit_per_sample.tsv, audit_distribution.tsv, manifest.json.
"""
import datetime, hashlib, json, os, sys
from pathlib import Path
import numpy as np, pandas as pd, scanpy as sc
from scipy.stats import median_abs_deviation

REPO = Path("/space/grp/rschwartz/rschwartz/release_prep/pipeline_mads/repo")
sys.path.insert(0, str(REPO / "bin"))
from qc_utils import read_query, get_qc_metrics, run_scrublet_per_sample  # noqa: E402

G = Path("/space/grp/rschwartz/rschwartz/get_gemma_data.nf/study_names_mouse.txt_author_true_process_samples_true")
H5 = G / "h5ad/GSE185454/GSE185454_1010394_GSM5615602.h5ad"
MEX = G / "mex/GSE185454/1010394_GSM5615602"
GENES = REPO / "assets/gemma_genes.tsv"
RR = Path("/space/grp/rschwartz/rschwartz/benchmark-post-hoc/note05_unlabeled_qc/unlabeled_cells/rerun_ling_na_2026-12-07/qc_mask_overlap/results/mus_musculus")
CD = RR / "mad_sweep_full/cell_distances.tsv.gz"
OUT = Path(__file__).resolve().parent
OLD = {"umi": 5, "genes": 5, "counts": 5, "mito": 20}
NEW = {"umi": 2.5, "genes": 2.5, "counts": 2, "mito": 6}
CFG = {"old_5_5_5_20": OLD, "new_mouse_2.5_2.5_2_6": NEW}
FL = ["umi_outlier", "genes_outlier", "counts_outlier", "mito_outlier"]
inputs = {}


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()


def stats(q, set_name):
    """Per metric: median, MAD, cutoff and flagged counts, recomputed with qc_utils' rule and checked against its flags."""
    o = q.obs; rows = []
    x, y = o.log1p_total_counts.to_numpy(), o.log1p_n_genes_by_counts.to_numpy()
    slope, icpt = np.polyfit(x, y, 1); res = y - (icpt + slope * x)
    for key, col in (("umi", "log1p_total_counts"), ("genes", "log1p_n_genes_by_counts"), ("mito", "pct_counts_mito"), ("counts", None)):
        if col:
            v = o[col].to_numpy(float); med, mad = np.median(v), median_abs_deviation(v); unit = "MAD (unscaled)"
        else:
            v = res; med, mad = np.median(res), median_abs_deviation(res, scale="normal"); unit = "MAD x1.4826 of residual"
        rows.append({"set": set_name, "metric": key, "metric_column": col or "residual log1p genes ~ log1p UMI",
                     "n_cells": len(v), "median": round(med, 4), "mad": round(mad, 4), "mad_units": unit,
                     "q01": round(np.quantile(v, .01), 4), "q99": round(np.quantile(v, .99), 4)})
    return rows


def flag_rows(q_by_cfg, set_name, doublet):
    rows = []
    for cfg, q in q_by_cfg.items():
        o = q.obs; n = len(o); r = {"set": set_name, "configuration": cfg, "n_cells": n}
        for f in FL:
            r[f] = int(o[f].sum()); r[f + "_pct"] = round(100 * o[f].mean(), 2)
        any4 = o[FL].any(axis=1).to_numpy()
        r["mad_or"] = int(any4.sum()); r["mad_or_pct"] = round(100 * any4.mean(), 2)
        r["predicted_doublet"] = int(doublet.sum())
        full = any4 | doublet
        r["full_mask"] = int(full.sum()); r["full_mask_pct"] = round(100 * full.mean(), 2)
        # flagged by only one metric (no other MAD metric, no doublet)
        for f in FL:
            others = [g for g in FL if g != f]
            r[f + "_only"] = int((o[f] & ~o[others].any(axis=1) & ~doublet).sum())
        rows.append(r)
    return rows


def thresholds(q, cfg, set_name):
    o = q.obs; rows = []
    for key, col in (("umi", "log1p_total_counts"), ("genes", "log1p_n_genes_by_counts"), ("mito", "pct_counts_mito")):
        v = o[col].to_numpy(float); med, mad = np.median(v), median_abs_deviation(v); k = CFG[cfg][key]
        lo, hi = med - k * mad, med + k * mad
        rows.append({"set": set_name, "configuration": cfg, "metric": key, "k": k, "lower": round(lo, 4), "upper": round(hi, 4),
                     "lower_raw": round(float(np.expm1(lo)), 1) if key != "mito" else np.nan,
                     "upper_raw": round(float(np.expm1(hi)), 1) if key != "mito" else np.nan,
                     "n_low": int((v < lo).sum()) if key != "mito" else 0, "n_high": int((v > hi).sum())})
    return rows


# A. h5ad used by the draft check (same calls as check_fractions.py)
raw = sc.read_h5ad(H5); inputs[str(H5)] = sha(H5)
meta = raw.obs[["sample_id", "cell_id"]].astype(str).copy()
sm = pd.DataFrame({"sample_id": meta.sample_id.unique(), "sample_name": meta.sample_id.unique()})
labeled_ids = set(meta.cell_id)
h5_label_na = int(raw.obs["cell_type"].isna().sum())
qA = {}
for cfg, nm in CFG.items():
    q = read_query(str(H5), gene_mapping=None, new_meta=meta.copy(), sample_meta=sm.copy()); q.raw = q.copy()
    qA[cfg] = get_qc_metrics(q, nmads=nm)
dA = qA["old_5_5_5_20"].copy(); dA.obs["sample_id"] = dA.obs["sample_id"].astype(str)
run_scrublet_per_sample(dA); dblA = dA.obs.predicted_doublet.to_numpy(bool)

# B, C. Full sample from MEX, as the audit qc_counts_local.py reads it (scrublet on the counts, then normalize)
gm = pd.read_csv(GENES, sep=None, engine="python", header=0).dropna(subset=["ENSEMBL_ID", "OFFICIAL_SYMBOL"])
gm = gm.drop_duplicates(subset="ENSEMBL_ID").set_index("ENSEMBL_ID"); inputs[str(GENES)] = sha(GENES)
for f in ("matrix.mtx.gz", "features.tsv.gz", "barcodes.tsv.gz"): inputs[str(MEX / f)] = sha(MEX / f)
a = sc.read_10x_mtx(MEX); a = a[:, a.var_names.notna()].copy(); a.var_names_make_unique()
a.obs["cell_id"] = a.obs.index.astype(str); a.obs["sample_id"] = "1010394"
a.var = a.var.merge(gm["OFFICIAL_SYMBOL"], left_index=True, right_index=True, how="left").rename(columns={"OFFICIAL_SYMBOL": "feature_name"})
a.raw = a.copy()
lab = a.obs.cell_id.isin(labeled_ids).to_numpy()
aC = a[lab].copy(); run_scrublet_per_sample(aC); dblC = aC.obs.predicted_doublet.to_numpy(bool)
run_scrublet_per_sample(a); dblB = a.obs.predicted_doublet.to_numpy(bool)
sc.pp.normalize_total(a, target_sum=1e4); sc.pp.log1p(a)
qB = {cfg: get_qc_metrics(a.copy(), nmads=nm) for cfg, nm in CFG.items()}
qC = {cfg: get_qc_metrics(a[lab].copy(), nmads=nm) for cfg, nm in CFG.items()}
# B restricted to labeled cells: flags from full-sample MADs, read on labeled cells only (what the audit 6.8% measures)
qBl = {cfg: q[lab].copy() for cfg, q in qB.items()}
# same counts check: total UMI of labeled cells in A vs C
umiA = float(qA["old_5_5_5_20"].obs.total_counts.sum()); umiC = float(qC["old_5_5_5_20"].obs.total_counts.sum())

pm = (flag_rows(qA, "A_h5ad_labeled_only_own_MAD", dblA) + flag_rows(qB, "B_full_sample_all_cells", dblB)
      + flag_rows(qBl, "B_full_sample_MAD_labeled_cells", dblB[lab]) + flag_rows(qC, "C_mex_labeled_only_own_MAD", dblC))
pd.DataFrame(pm).to_csv(OUT / "per_metric.tsv", sep="\t", index=False)
ms = stats(qA["old_5_5_5_20"], "A_h5ad_labeled_only") + stats(qB["old_5_5_5_20"], "B_full_sample_all_cells") + stats(qC["old_5_5_5_20"], "C_mex_labeled_only")
pd.DataFrame(ms).to_csv(OUT / "mad_stats.tsv", sep="\t", index=False)
th = []
for cfg in CFG:
    th += thresholds(qA[cfg], cfg, "A_h5ad_labeled_only") + thresholds(qB[cfg], cfg, "B_full_sample_all_cells")
pd.DataFrame(th).to_csv(OUT / "thresholds.tsv", sep="\t", index=False)

# D. Audit per-cell distances: per-sample flagged fraction at each configuration, all 7 mouse studies
inputs[str(CD)] = sha(CD)
c = pd.read_csv(CD, sep="\t", dtype={"sample_id": str, "cell_id": str},
                usecols=["study", "sample_id", "cell_id", "unlabeled", "d_umi", "d_genes", "d_mito", "d_resid"])
c["u"] = c.unlabeled.astype(str) == "True"
fl = []
for s in c.study.unique():
    p = RR / "qc_counts" / f"{s}_cell_flags.tsv.gz"; inputs[str(p)] = sha(p)
    fl.append(pd.read_csv(p, sep="\t", dtype={"sample_id": str, "cell_id": str}, usecols=["study", "sample_id", "cell_id", "predicted_doublet"]))
fl = pd.concat(fl).drop_duplicates(["study", "sample_id", "cell_id"])
c = c.merge(fl, on=["study", "sample_id", "cell_id"], how="left", validate="1:1")
c["dbl"] = c.predicted_doublet.astype(str) == "True"
gt = lambda x, k: np.nan_to_num(x.to_numpy(float), nan=-np.inf) > k
rows = []
for cfg, k in CFG.items():
    t = c[["study", "sample_id", "u", "dbl"]].copy()
    t["umi"], t["genes"], t["resid"], t["mito"] = gt(c.d_umi, k["umi"]), gt(c.d_genes, k["genes"]), gt(c.d_resid, k["counts"]), gt(c.d_mito, k["mito"])
    t["mad_or"] = t[["umi", "genes", "resid", "mito"]].any(axis=1); t["full_mask"] = t.mad_or | t.dbl
    for grp, m in (("all_cells", np.ones(len(t), bool)), ("labeled", ~t.u.to_numpy())):
        g = t[m].groupby(["study", "sample_id"])
        r = g[["umi", "genes", "resid", "mito", "mad_or", "full_mask"]].mean().mul(100).round(2)
        r["n_cells"] = g.size(); r = r.reset_index(); r.insert(0, "group", grp); r.insert(0, "configuration", cfg)
        rows.append(r)
ps = pd.concat(rows); ps.to_csv(OUT / "audit_per_sample.tsv", sep="\t", index=False)
ps[ps.sample_id == "1010394"].to_csv(OUT / "audit_sample_1010394.tsv", sep="\t", index=False)
dist = []
for (cfg, grp), d in ps.groupby(["configuration", "group"]):
    for st, dd in list(d.groupby("study")) + [("ALL_SAMPLES", d)]:
        for col in ("mad_or", "full_mask"):
            v = dd[col]
            dist.append({"configuration": cfg, "group": grp, "study": st, "flag": col, "n_samples": len(v),
                         "min": v.min(), "median": round(v.median(), 2), "max": v.max(),
                         "n_samples_ge_26.3": int((v >= 26.3).sum())})
dist = pd.DataFrame(dist)
# study-level: median within study, then min/median/max over studies
for (cfg, grp), d in ps.groupby(["configuration", "group"]):
    for col in ("mad_or", "full_mask"):
        sm_ = d.groupby("study")[col].median()
        dist.loc[len(dist)] = {"configuration": cfg, "group": grp, "study": "STUDY_MEDIANS", "flag": col, "n_samples": len(sm_),
                               "min": sm_.min(), "median": round(sm_.median(), 2), "max": sm_.max(), "n_samples_ge_26.3": int((sm_ >= 26.3).sum())}
dist.to_csv(OUT / "audit_distribution.tsv", sep="\t", index=False)

outs = {p.name: sha(p) for p in sorted(OUT.glob("*.tsv"))}
json.dump({"script": str(Path(__file__).resolve()), "script_sha256": sha(Path(__file__).resolve()),
           "created": datetime.datetime.now().isoformat(timespec="seconds"),
           "data_version": "get_gemma_data.nf h5ad and mex as on disk; audit cell_distances rerun_ling_na_2026-12-07",
           "pipeline_repo": str(REPO), "pipeline_commit": os.popen(f"git -C {REPO} rev-parse HEAD").read().strip(),
           "inputs_sha256": inputs, "outputs_sha256": outs,
           "checks": {"h5ad_cells": int(raw.n_obs), "mex_barcodes": int(a.n_obs), "labeled_in_mex": int(lab.sum()),
                      "h5ad_cell_type_na": h5_label_na, "total_umi_A": umiA, "total_umi_C": umiC}},
          open(OUT / "manifest.json", "w"), indent=1)
print(pd.DataFrame(pm).to_string()); print(pd.DataFrame(ms).to_string()); print(pd.DataFrame(th).to_string())
print(ps[ps.sample_id == "1010394"].to_string()); print(dist[dist.study.isin(["ALL_SAMPLES", "STUDY_MEDIANS", "GSE185454"])].to_string())
