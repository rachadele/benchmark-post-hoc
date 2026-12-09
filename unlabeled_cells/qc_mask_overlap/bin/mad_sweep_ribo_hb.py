#!/usr/bin/env python
"""Copy of mad_sweep.py with percent ribosomal and percent hemoglobin counts added as upper sided MAD metrics.
New metrics: ribo, hb (every gene of assets/ribo_hb_genes_{hs,mm}.tsv present in the sample, by Ensembl ID) and combined_ribo_hb
(largest of the five distances). The original combined metric (UMI, genes, mito) is kept unchanged. Default k for ribo and hb
is 5, an assumption (the pipeline has no ribo or hb setting). Outputs go to results/<organism>/mad_sweep_ribo_hb[_full]/; the
results of mad_sweep.py are not touched. Original description follows.

Does MAD-based QC filtering flag author-unlabeled cells? A sweep framed like the confidence-threshold ROC of Figure S4A.

Run: part of main.nf (MAD_SWEEP); standalone: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python bin/mad_sweep.py --organism <org>
Reads the raw Gemma mex matrices and author CTAs. Scored samples: non-empty matrix and at least one author label; cells with
zero counts are dropped, as the pipeline does. Per sample, as in qc_utils.is_outlier (unscaled MAD), each cell gets a MAD
distance per metric: |x - median| / MAD for log1p UMIs and log1p detected genes (two-sided), (x - median) / MAD for percent
mitochondrial counts (upper side only; every chrM gene of the pipeline's assets/mito_genes_{hs,mm}.tsv present in the sample, by Ensembl
ID: the 13 protein-coding genes in most studies, only mt-Rnr1/2 in GSE247339.1/.2, recorded per study in the manifest).
Distances are per sample and the TPR/FPR comparison is within study, so the differing gene sets do not mix; a sample with no
listed chrM gene would get NA % mito and drop out of the mito metric. A cell is flagged at nmads k when
its distance exceeds k; "combined" flags a cell when any available metric exceeds k, and its score is the largest distance. Settings: k from 1 to 5 in steps of 0.5, plus the pipeline defaults (UMI 5, genes 5,
mito 20; combined = any of these). "pipeline_mask" is the full pipeline mask at defaults from QC_COUNTS
(results/<organism>/qc_counts/<study>_cell_flags.tsv.gz: also the genes-vs-counts band and scrublet).
TPR = unlabeled cells flagged / unlabeled cells; FPR = labeled cells flagged / labeled cells (as Figure S4A: unlabeled vs
labeled cells called unknown). AUC = P(score of an unlabeled cell > score of a labeled cell), ties count half.
Writes to results/<organism>/mad_sweep/: mad_sweep.tsv (per study and pooled, per metric and setting), mad_auc.tsv (per study
and pooled), mad_sweep_summary.tsv (median over the Figure S4 studies: TPR and FPR at defaults, TPR at FPR 0.27 interpolated
along each study's curve, AUC) and manifest.json.
With --full_roc the curve covers every threshold, not only nmads 1 to 5. Outputs go to results/<organism>/mad_sweep_full/
instead (results/<organism>/mad_sweep/ is left alone): cell_distances.tsv.gz (per cell: study, sample_id, cell_id, unlabeled,
d_umi, d_genes, d_mito, d_combined, pipeline_mask), mad_sweep_full.tsv (as mad_sweep.tsv on a dense k grid: -inf, so every
cell is flagged and the curve reaches (1, 1); a step-0.05 grid from below the smallest finite distance to 10 (mito distances
are negative below the median); 100 log-spaced k from 10 to past the largest finite distance; +inf, so no cell is flagged
and the curve reaches (0, 0); plus the "default" rows), mad_auc.tsv (rank AUC, the same statistic as in mad_sweep/, and
auc_trapezoid, the area under each study's dense curve as a check), mad_sweep_summary.tsv and manifest.json.
"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2] / "lib"))
import paths  # noqa: E402  path roots: config/paths.env
import argparse, glob, os, subprocess, json, hashlib, datetime
from studies import add_organism_args, resolve
import scipy.io, pandas as pd, numpy as np
from scipy.stats import median_abs_deviation, rankdata

NMADS = list(np.arange(1, 5.01, 0.5))
DEFAULTS = {"umi": 5, "genes": 5, "mito": 20, "ribo": 5, "hb": 5}
METRICS = ["umi", "genes", "mito", "ribo", "hb", "combined", "combined_ribo_hb"]
FPR_REF = 0.27  # median labeled-cell FPR at each study's Youden-optimal confidence threshold (Supplementary Note 5)
FIG_S4_EXCLUDE = {"GSE180670"}  # human study with unlabeled cells that Figure S4 does not use (not in the eval-pipeline run)
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PIPE = paths.SC_PIPELINE_DIR
MITO_FILES = [f"{PIPE}/assets/mito_genes_{o}.tsv" for o in ("hs", "mm")]
RH_FILES = [f"{ROOT}/assets/ribo_hb_genes_{o}.tsv" for o in ("hs", "mm")]
ap = argparse.ArgumentParser()
ap.add_argument("--outdir", help="default: results/<organism>/mad_sweep (mad_sweep_full with --full_roc)")
ap.add_argument("--full_roc", action="store_true", help="dense k grid over the full distance range, per-cell distances saved")
ap.add_argument("--qc-counts", help="QC_COUNTS flags (default: results/<organism>/qc_counts)")
add_organism_args(ap)
args = ap.parse_args()
G, STUDIES = resolve(args)
OUT = args.outdir or f"{ROOT}/results/{args.organism}/mad_sweep_ribo_hb" + ("_full" if args.full_roc else "")
QCC = os.path.realpath(args.qc_counts or f"{ROOT}/results/{args.organism}/qc_counts")
os.makedirs(OUT, exist_ok=True)


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()


def mad_dist(v, upper_only=False):
    med, mad = np.median(v), median_abs_deviation(v)
    dev = v - med if upper_only else np.abs(v - med)
    if mad == 0:  # pipeline rule x > med + k * 0 flags every cell beyond the median at any k
        return np.where(dev > 0, np.inf, 0.0)
    return dev / mad


def auc(score, unl):
    r = rankdata(score)  # average ranks: ties count half
    n1, n0 = unl.sum(), (~unl).sum()
    return (r[unl].sum() - n1 * (n1 + 1) / 2) / (n1 * n0) if n1 and n0 else np.nan


manifest = {"timestamp": datetime.datetime.now().isoformat(timespec="seconds"), "mito_rule": "ensembl_id",
            "nmads": NMADS, "defaults": DEFAULTS, "fpr_ref": FPR_REF, "skipped_samples": [],
            "inputs": {f: sha(f) for f in MITO_FILES + RH_FILES}}
_mt = pd.concat([pd.read_csv(f, sep="\t", dtype=str) for f in MITO_FILES]).set_index("ensembl_id")
MITO_IDS = set(_mt.index)
_rh = pd.concat([pd.read_csv(f, sep="\t", dtype=str) for f in RH_FILES]).set_index("ensembl_id")
RIBO_IDS = set(_rh.index[_rh.group == "ribo"]); HB_IDS = set(_rh.index[_rh.group == "hb"])
manifest["ribo_hb_genes_present_by_study"] = {}
manifest["mito_rule"] = "ensembl_id, every chrM gene in assets/mito_genes_{hs,mm}.tsv present in the sample"
manifest["mito_genes_present_by_study"] = {}
manifest["samples_without_mito_genes"] = []  # % mito NA, left out of the mito metric
cells = []
for s in STUDIES:
    ap_ = f"{G}/cell_type_assignments/{s}.celltypes.tsv"; manifest["inputs"][ap_] = sha(ap_)
    a = pd.read_csv(ap_, sep="\t", dtype=str)
    qf = f"{QCC}/{s}_cell_flags.tsv.gz"; manifest["inputs"][qf] = sha(qf)
    mask = pd.read_csv(qf, sep="\t", dtype={"sample_id": str, "cell_id": str}, usecols=["sample_id", "cell_id", "masked"])
    mask = mask.drop_duplicates(["sample_id", "cell_id"]).set_index(["sample_id", "cell_id"])["masked"]
    for d in sorted(glob.glob(f"{G}/mex/{s}/*/")):
        sid = os.path.basename(d.rstrip("/")).split("_")[0]
        X = scipy.io.mmread(f"{d}matrix.mtx.gz").tocsc()
        bc = pd.read_csv(f"{d}barcodes.tsv.gz", header=None)[0].astype(str)
        lab = bc.isin(a.loc[a["sample_id"] == sid, "cell_id"]).values
        if X.nnz == 0 or not lab.any():
            manifest["skipped_samples"].append(f"{s}/{sid}: " + ("empty matrix" if X.nnz == 0 else "no author labels"))
            continue
        for f in ("matrix.mtx.gz", "barcodes.tsv.gz", "features.tsv.gz"): manifest["inputs"][d + f] = sha(d + f)
        fid = pd.read_csv(f"{d}features.tsv.gz", header=None, sep="\t")[1]
        mito = fid.isin(MITO_IDS).values
        present = manifest["mito_genes_present_by_study"].setdefault(s, [])
        present[:] = sorted(set(present) | set(_mt.loc[fid[mito], "symbol"]))
        ribo, hb = fid.isin(RIBO_IDS).values, fid.isin(HB_IDS).values
        rh = manifest["ribo_hb_genes_present_by_study"].setdefault(s, {"ribo": set(), "hb": set()})
        rh["ribo"] |= set(_rh.loc[fid[ribo], "symbol"]); rh["hb"] |= set(_rh.loc[fid[hb], "symbol"])
        umi = np.asarray(X.sum(0)).ravel(); genes = np.diff(X.indptr)
        keep = umi > 0
        pm = 100 * np.asarray(X[mito].sum(0)).ravel()[keep] / umi[keep]
        pr = 100 * np.asarray(X[ribo].sum(0)).ravel()[keep] / umi[keep]
        ph = 100 * np.asarray(X[hb].sum(0)).ravel()[keep] / umi[keep]
        if not mito.any():
            manifest["samples_without_mito_genes"].append(f"{s}/{sid}")
        c = pd.DataFrame({"study": s, "sample_id": sid, "cell_id": bc[keep].values, "unlabeled": ~lab[keep],
                          "d_umi": mad_dist(np.log1p(umi[keep])), "d_genes": mad_dist(np.log1p(genes[keep])),
                          "d_mito": mad_dist(pm, upper_only=True) if mito.any() else np.nan,
                          "d_ribo": mad_dist(pr, upper_only=True) if ribo.any() else np.nan,
                          "d_hb": mad_dist(ph, upper_only=True) if hb.any() else np.nan})
        c["d_combined"] = c[["d_umi", "d_genes", "d_mito"]].max(axis=1)
        c["d_combined_ribo_hb"] = c[["d_umi", "d_genes", "d_mito", "d_ribo", "d_hb"]].max(axis=1)
        c["pipeline_mask"] = mask.reindex(pd.MultiIndex.from_arrays([c.sample_id, c.cell_id])).values
        cells.append(c)
        print(s, sid, f"{keep.sum()} cells", flush=True)
c = pd.concat(cells, ignore_index=True)
manifest["pipeline_mask_unmatched_cells"] = int(c["pipeline_mask"].isna().sum())
c["pipeline_mask"] = c["pipeline_mask"].fillna(False).astype(bool)
if args.full_roc:
    D_COLS = [f"d_{m}" for m in METRICS]
    fin = c[D_COLS].to_numpy(); fin = fin[np.isfinite(fin)]
    lo, hi = np.floor(fin.min() * 20) / 20 - 0.05, fin.max()
    NMADS = [-np.inf] + list(np.round(np.arange(lo, 10, 0.05), 2)) + list(np.geomspace(10, max(hi * 1.01, 11), 100)) + [np.inf]
    manifest["nmads"] = f"full grid, {len(NMADS)} values: -inf, {lo:.2f} to 10 step 0.05, 100 log-spaced 10 to {max(hi * 1.01, 11):.1f}, +inf"
    manifest["largest_finite_distance"], manifest["smallest_finite_distance"] = float(hi), float(fin.min())
    manifest["infinite_distance_cells"] = {m: int(np.isinf(c[m]).sum()) for m in D_COLS}
    c.to_csv(f"{OUT}/cell_distances.tsv.gz", sep="\t", index=False, float_format="%.6g")


def flags(t, metric, k):
    if k == "default":
        if metric == "combined":
            return (t.d_umi > DEFAULTS["umi"]) | (t.d_genes > DEFAULTS["genes"]) | (t.d_mito > DEFAULTS["mito"])
        if metric == "combined_ribo_hb":
            return flags(t, "combined", k) | (t.d_ribo > DEFAULTS["ribo"]) | (t.d_hb > DEFAULTS["hb"])
        return t[f"d_{metric}"] > DEFAULTS[metric]
    return t[f"d_{metric}"] > k


rows, aucs = [], []
groups = [(s, t) for s, t in c.groupby("study", sort=False)] + [("pooled_fig_s4", c[~c.study.isin(FIG_S4_EXCLUDE)])]
for s, t in groups:
    t_all = t
    for metric in METRICS:
        t = t_all[t_all[f"d_{metric}"].notna()] if metric in ("mito", "ribo", "hb") else t_all
        if t.empty:  # no protein-coding chrM genes in this study
            continue
        u = t.unlabeled.values
        d = t[f"d_{metric}"].values
        du, dl = np.sort(d[u]), np.sort(d[~u])  # share of cells with distance > k, by binary search (same as d > k)
        for k in NMADS + ["default"]:
            if k == "default":
                m = flags(t, metric, k).values; tp, fp = m[u].mean(), m[~u].mean()
            else:
                tp = 1 - np.searchsorted(du, k, side="right") / len(du); fp = 1 - np.searchsorted(dl, k, side="right") / len(dl)
            rows.append({"study": s, "metric": metric, "nmads": k, "n_labeled": int((~u).sum()), "n_unlabeled": int(u.sum()),
                         "tpr_unlabeled_flagged": tp, "fpr_labeled_flagged": fp})
        aucs.append({"study": s, "metric": metric, "auc_unlabeled_higher": auc(d, u)})
        if args.full_roc:  # area under the dense curve; matches the rank AUC when the grid separates the distinct distances
            r_ = pd.DataFrame(rows[-len(NMADS) - 1:-1])
            aucs[-1]["auc_trapezoid"] = getattr(np, "trapezoid", getattr(np, "trapz", None))(r_.tpr_unlabeled_flagged.values[::-1], r_.fpr_labeled_flagged.values[::-1])
    t = t_all; u = t.unlabeled.values
    m = t.pipeline_mask.values
    rows.append({"study": s, "metric": "pipeline_mask", "nmads": "default", "n_labeled": int((~u).sum()),
                 "n_unlabeled": int(u.sum()), "tpr_unlabeled_flagged": m[u].mean(), "fpr_labeled_flagged": m[~u].mean()})
df = pd.DataFrame(rows); df.insert(0, "organism", args.organism)
df["in_fig_s4"] = ~df.study.isin(FIG_S4_EXCLUDE)
df.to_csv(f"{OUT}/mad_sweep{'_full' if args.full_roc else ''}.tsv", sep="\t", index=False)
A = pd.DataFrame(aucs); A.insert(0, "organism", args.organism); A["in_fig_s4"] = ~A.study.isin(FIG_S4_EXCLUDE)
A.to_csv(f"{OUT}/mad_auc.tsv", sep="\t", index=False)


def tpr_at(t, fpr):  # along one study's curve, from (0, 0) at k = infinity to the smallest k
    t = t.sort_values("fpr_labeled_flagged")
    x = np.r_[0, t.fpr_labeled_flagged.values]; y = np.r_[0, t.tpr_unlabeled_flagged.values]
    return np.interp(fpr, x, y) if fpr <= x.max() else np.nan  # nan: the sweep never costs that many labeled cells


ps = df[df.in_fig_s4 & (df.study != "pooled_fig_s4")]
summ = []
for metric in METRICS + ["pipeline_mask"]:
    t = ps[ps.metric == metric]
    dft = t[t.nmads == "default"]
    sw = t[t.nmads != "default"]
    at = sw.groupby("study")[["fpr_labeled_flagged", "tpr_unlabeled_flagged"]].apply(lambda x: tpr_at(x, FPR_REF)) if len(sw) else pd.Series(dtype=float)
    au = A[A.in_fig_s4 & (A.study != "pooled_fig_s4") & (A.metric == metric)].auc_unlabeled_higher
    summ.append({"organism": args.organism, "metric": metric, "n_studies": dft.study.nunique(),
                 "median_tpr_default": dft.tpr_unlabeled_flagged.median(), "median_fpr_default": dft.fpr_labeled_flagged.median(),
                 f"median_tpr_at_fpr_{FPR_REF}": at.median() if len(at) else np.nan,
                 f"studies_reaching_fpr_{FPR_REF}": int(at.notna().sum()),
                 "median_auc": au.median() if len(au) else np.nan, "min_auc": au.min() if len(au) else np.nan,
                 "max_auc": au.max() if len(au) else np.nan})
S = pd.DataFrame(summ)
S.to_csv(f"{OUT}/mad_sweep_summary.tsv", sep="\t", index=False)
print(S.round(3).to_string())

git = lambda *a: subprocess.run(["git", "-C", ROOT, *a], capture_output=True, text=True).stdout.strip()
manifest["git_commit"] = git("rev-parse", "HEAD")
manifest["script_uncommitted_changes"] = bool(git("status", "--porcelain", "--", os.path.abspath(__file__)))
manifest["data_version"] = os.path.basename(G)
manifest["ribo_hb_genes_present_by_study"] = {k: {g: sorted(v) for g, v in d.items()} for k, d in manifest["ribo_hb_genes_present_by_study"].items()}
json.dump(manifest, open(f"{OUT}/manifest.json", "w"), indent=1)
