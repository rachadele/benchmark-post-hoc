"""Which benchmark query studies arrive already filtered by their authors? Read-only investigation.

For every sample (all barcodes of the Gemma MEX matrix, never the labeled-only h5ad) of the nine human and seven mouse
QC-audit studies we computed per-barcode UMI, detected genes and % mito (chrM genes of the pipeline's
assets/mito_genes_{hs,mm}.tsv, matched by Ensembl ID, as in the QC audit), the author-label status, and MAD flags at the
configuration cutoffs (human umi 3, genes 3.5, residual 3, mito 10; mouse 2.5, 2.5, 2, 6), with the audit's distance rule
(bin/mad_sweep.py of benchmark-post-hoc/note05_unlabeled_qc/unlabeled_cells: unscaled MAD of log1p UMI and log1p genes, two-sided; % mito
upper side; genes-vs-UMI residual with scaled MAD). Statistics are per sample; study values are medians over samples.
Cells are never pooled across samples.

Writes per_sample.tsv, per_study.tsv, rule_eval.tsv, audit_check.tsv and manifest.json to the output folder.
"""
import argparse, datetime, glob, hashlib, json, os, sys
from multiprocessing import Pool
import numpy as np, pandas as pd, scipy.io
from scipy.stats import median_abs_deviation

sys.path.insert(0, "/space/grp/rschwartz/rschwartz/sc-manuscript/scripts")
import paths_config  # noqa: E402

WS = paths_config.get("WORKSPACE")
GD = f"{WS}/get_gemma_data.nf"
ASSETS = f"{WS}/sc-manuscript/documents/qc_audit/data_driven_thresholds/all_human/pipeline_v2.2.0/assets"
AUDIT_MM = f"{WS}/benchmark-post-hoc/note12_pipeline_gemma/mouse_test_sample_26pct/audit_per_sample.tsv"
ORG = {
    "homo_sapiens": {"gemma_dir": f"{GD}/all_homo_sapiens_samples", "mito": f"{ASSETS}/mito_genes_hs.tsv",
                     "k": {"umi": 3, "genes": 3.5, "resid": 3, "mito": 10},
                     "studies": ["CMC", "GSE144136", "GSE157827", "GSE174332", "GSE180928.1", "GSE211870",
                                 "GSE237718", "Ling-2024", "Mathys-2023"]},
    "mus_musculus": {"gemma_dir": f"{GD}/study_names_mouse.txt_author_true_process_samples_true",
                     "mito": f"{ASSETS}/mito_genes_mm.tsv",
                     "k": {"umi": 2.5, "genes": 2.5, "resid": 2, "mito": 6},
                     "studies": ["GSE124952", "GSE181021.2", "GSE185454", "GSE199460.2", "GSE214244.1",
                                 "GSE247339.1", "GSE247339.2"]},
}
# Source deposit Gemma loaded (top-level listing of /space/gemmaData/download/singleCellData, 2026-12-19)
DEPOSIT = {"CMC": "author per-donor MEX (Synapse, PsychENCODE brainSCOPE)", "GSE144136": "author h5ad",
           "GSE174332": "author h5ad", "GSE180928.1": "author object (Gemma local folder, format not listed)",
           "Ling-2024": "author h5ad", "Mathys-2023": "author per-donor MEX (Synapse, ROSMAP)"}
GENE_FLOORS, UMI_FLOORS, MITO_CAPS = (200, 500, 1000), (500, 1000), (5, 10, 20)


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()


def mad_dist(v, upper_only=False):  # as bin/mad_sweep.py
    med, mad = np.median(v), median_abs_deviation(v)
    dev = v - med if upper_only else np.abs(v - med)
    if mad == 0:
        return np.where(dev > 0, np.inf, 0.0)
    return dev / mad


def resid_dist(x, y):  # as bin/mad_sweep.py (pipeline qc_utils.get_lm, scale="normal")
    slope, icpt = np.polyfit(x, y, 1)
    res = y - (icpt + slope * x)
    med, M = np.median(res), median_abs_deviation(res, scale="normal")
    if M == 0:
        return np.where(np.abs(res) > med, np.inf, 0.0)
    return (np.abs(res) - med) / M


def edge(v):
    """Hard-edge score at the minimum: cells in [min, 1.1 min) over cells in [1.1 min, 1.21 min).
    A natural low tail gives a small ratio; a cut through a dense part of the distribution gives about 1 or more."""
    m = v.min()
    if m <= 0:
        return np.nan
    a = ((v >= m) & (v < 1.1 * m)).sum(); b = ((v >= 1.1 * m) & (v < 1.21 * m)).sum()
    return a / b if b else np.nan


def one_sample(job):
    org, study, d, labeled_ids, mito_ids, k = job
    sid = os.path.basename(d.rstrip("/")).split("_")[0]
    X = scipy.io.mmread(f"{d}matrix.mtx.gz").tocsc()
    bc = pd.read_csv(f"{d}barcodes.tsv.gz", header=None)[0].astype(str).values
    fid = pd.read_csv(f"{d}features.tsv.gz", header=None, sep="\t")[1]
    mito = fid.isin(mito_ids).values
    umi = np.asarray(X.sum(0)).ravel(); genes = np.diff(X.indptr)
    lab = np.isin(bc, labeled_ids)
    r = {"organism": org, "study": study, "sample_id": sid, "sample_dir": d, "n_barcodes": len(bc),
         "n_zero_umi": int((umi == 0).sum()), "n_labeled": int(lab.sum()), "n_unlabeled": int((~lab).sum()),
         "unlabeled_share": (~lab).mean() if len(bc) else np.nan, "n_mito_genes": int(mito.sum())}
    keep = umi > 0
    if keep.sum() < 10:
        r["note"] = "fewer than 10 barcodes with counts"; return r
    u, g = umi[keep].astype(float), genes[keep].astype(float); lk = lab[keep]
    pm = 100 * np.asarray(X[mito].sum(0)).ravel()[keep] / u if mito.any() else None
    r.update({"umi_min": u.min(), "umi_p01": np.quantile(u, .01), "umi_median": np.median(u), "umi_max": u.max(),
              "genes_min": g.min(), "genes_p01": np.quantile(g, .01), "genes_median": np.median(g), "genes_max": g.max(),
              "n_at_genes_min": int((g == g.min()).sum()), "n_at_umi_min": int((u == u.min()).sum()),
              "edge_genes": edge(g), "edge_umi": edge(u)})
    for f in GENE_FLOORS: r[f"share_genes_lt{f}"] = (g < f).mean()
    for f in UMI_FLOORS: r[f"share_umi_lt{f}"] = (u < f).mean()
    if pm is not None:
        r.update({"mito_max": pm.max(), "mito_p99": np.quantile(pm, .99), "mito_median": np.median(pm)})
        for c in MITO_CAPS: r[f"share_mito_gt{c}"] = (pm > c).mean()
    # labeled cells only: is the authors' retained set itself cut at a floor?
    if lk.any():
        r.update({"lab_genes_min": g[lk].min(), "lab_umi_min": u[lk].min(),
                  "lab_mito_max": pm[lk].max() if pm is not None else np.nan})
    # MAD flags at the configuration cutoffs, distances computed on all barcodes with counts (as the audit)
    lu, lg = np.log1p(u), np.log1p(g)
    fl = (mad_dist(lu) > k["umi"]) | (mad_dist(lg) > k["genes"]) | (resid_dist(lu, lg) > k["resid"])
    if pm is not None:
        fl |= mad_dist(pm, upper_only=True) > k["mito"]
    r["flag_share_all"] = fl.mean()
    r["flag_share_labeled"] = fl[lk].mean() if lk.any() else np.nan
    r["flag_share_unlabeled"] = fl[~lk].mean() if (~lk).any() else np.nan
    return r


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--outdir", required=True); ap.add_argument("--workers", type=int, default=12)
    ap.add_argument("--only", nargs="*", help="restrict to these studies (smoke test)")
    a = ap.parse_args(); os.makedirs(a.outdir, exist_ok=True)
    if a.only:
        for o in ORG.values(): o["studies"] = [s for s in o["studies"] if s in a.only]
    man = {"timestamp_start": datetime.datetime.now().isoformat(timespec="seconds"), "script": os.path.abspath(__file__),
           "script_sha256": sha(os.path.abspath(__file__)), "cutoffs": {o: v["k"] for o, v in ORG.items()},
           "data_version": {"homo_sapiens": "get_gemma_data.nf/all_homo_sapiens_samples (mex, cell_type_assignments)",
                            "mus_musculus": "get_gemma_data.nf/study_names_mouse.txt_author_true_process_samples_true (mex, cell_type_assignments)"},
           "inputs": {}, "input_mtime": {}}
    jobs = []
    for org, o in ORG.items():
        for p in (o["mito"],):
            man["inputs"][p] = sha(p)
        mito_ids = set(pd.read_csv(o["mito"], sep="\t", dtype=str)["ensembl_id"])
        for s in o["studies"]:
            cta = f"{o['gemma_dir']}/cell_type_assignments/{s}.celltypes.tsv"
            dirs = sorted(glob.glob(f"{o['gemma_dir']}/mex/{s}/*/"))
            if not os.path.exists(cta) or not dirs:
                sys.exit(f"ERROR: missing input for {org}/{s}: cta={os.path.exists(cta)} mex_dirs={len(dirs)}")
            man["inputs"][cta] = sha(cta)
            man["input_mtime"][cta] = datetime.datetime.fromtimestamp(os.path.getmtime(cta)).isoformat(timespec="seconds")
            t = pd.read_csv(cta, sep="\t", dtype=str)
            t = t[t["cell_type"].notna() & ~t["cell_type"].str.strip().isin(["", "NA"])]
            by = {sid: g["cell_id"].values for sid, g in t.groupby("sample_id")}
            for d in dirs:
                for f in ("matrix.mtx.gz", "barcodes.tsv.gz", "features.tsv.gz"):
                    if not os.path.exists(d + f): sys.exit(f"ERROR: missing {d + f}")
                sid = os.path.basename(d.rstrip("/")).split("_")[0]
                jobs.append((org, s, d, by.get(sid, np.array([], dtype=str)), mito_ids, o["k"]))
    print(f"{len(jobs)} samples", flush=True)
    with Pool(a.workers) as pool:
        rows = []
        for i, r in enumerate(pool.imap_unordered(one_sample, jobs, chunksize=1)):
            rows.append(r)
            if i % 25 == 0: print(f"{i + 1}/{len(jobs)} {r['study']} {r['sample_id']}", flush=True)
    # sha256 of the matrices: matrix files are large, so record size + mtime and sha256 of barcodes (cheap, identity of cells)
    for j in jobs:
        d = j[2]; bcf = d + "barcodes.tsv.gz"; m = d + "matrix.mtx.gz"
        man["inputs"][bcf] = sha(bcf)
        man["input_mtime"][m] = {"bytes": os.path.getsize(m),
                                 "mtime": datetime.datetime.fromtimestamp(os.path.getmtime(m)).isoformat(timespec="seconds")}
    ps = pd.DataFrame(rows).sort_values(["organism", "study", "sample_id"])
    ps["input_type"] = ps.study.map(DEPOSIT).fillna("GEO per-GSM MEX")
    ps["author_object"] = ps.study.isin(list(DEPOSIT))
    ps.to_csv(f"{a.outdir}/per_sample.tsv", sep="\t", index=False, float_format="%.6g")

    # per study: median over samples (samples with counts); min/max of sample minima for the floor columns
    num = [c for c in ps.columns if ps[c].dtype.kind in "fi" and c not in ("n_barcodes",)]
    sc = ps[ps.umi_min.notna()]
    st = sc.groupby(["organism", "study"])[num].median().add_prefix("med_")
    st["n_samples"] = ps.groupby(["organism", "study"]).size()
    st["n_samples_scored"] = sc.groupby(["organism", "study"]).size()
    st["n_samples_no_labels"] = ps[ps.n_labeled == 0].groupby(["organism", "study"]).size()
    st["n_samples_no_labels"] = st["n_samples_no_labels"].fillna(0).astype(int)
    for c in ("genes_min", "umi_min", "lab_genes_min", "lab_umi_min"):
        st[f"min_{c}"] = sc.groupby(["organism", "study"])[c].min(); st[f"max_{c}"] = sc.groupby(["organism", "study"])[c].max()
    st["max_mito_max"] = sc.groupby(["organism", "study"])["mito_max"].max()
    st["share_samples_with_unlabeled"] = ps.assign(x=ps.n_unlabeled > 0).groupby(["organism", "study"]).x.mean()
    st["input_type"] = ps.groupby(["organism", "study"]).input_type.first()
    st["author_object"] = ps.groupby(["organism", "study"]).author_object.first()
    st = st.reset_index()

    # candidate rules, called per study on per-sample medians; truth = author object (labels only for retained cells)
    k_unl = [0.01, 0.05, 0.10, 0.20]; k_floor = [100, 200, 500]
    rules = {}
    for x in k_unl: rules[f"unlabeled_share_lt_{x}"] = lambda d, x=x: d.med_unlabeled_share < x
    for x in k_floor: rules[f"genes_min_ge_{x}"] = lambda d, x=x: d.med_genes_min >= x
    rules["edge_genes_ge_0.5"] = lambda d: d.med_edge_genes >= 0.5
    rules["unlabeled_share_lt_0.05_or_genes_min_ge_200"] = lambda d: (d.med_unlabeled_share < 0.05) | (d.med_genes_min >= 200)
    # label-free rules (usable on new data, which has no author labels)
    rules["labelfree_no_chrM_genes"] = lambda d: d.med_n_mito_genes == 0
    for x in (20, 25):
        rules[f"labelfree_mito_max_le_{x}_or_no_chrM"] = lambda d, x=x: (d.med_mito_max <= x) | d.med_mito_max.isna()
    rules["labelfree_mito_max_le_25_and_genes_min_ge_200_or_no_chrM"] = lambda d: ((d.med_mito_max <= 25) & (d.med_genes_min >= 200)) | d.med_mito_max.isna()
    ev = []
    for name, f in rules.items():
        call = f(st).fillna(False).astype(bool); truth = st.author_object.astype(bool)
        ev.append({"rule": name, "n_studies": len(st), "tp": int((call & truth).sum()), "fp": int((call & ~truth).sum()),
                   "fn": int((~call & truth).sum()), "tn": int((~call & ~truth).sum()),
                   "called_filtered": ",".join(st.study[call]), "missed_author_objects": ",".join(st.study[~call & truth]),
                   "false_calls": ",".join(st.study[call & ~truth])})
        st[f"rule_{name}"] = call
    st.to_csv(f"{a.outdir}/per_study.tsv", sep="\t", index=False, float_format="%.6g")
    ev = pd.DataFrame(ev)
    # sample-level version of the two simple rules (does a single sample suffice?)
    for name, f in (("unlabeled_share_lt_0.01", lambda d: d.unlabeled_share < 0.01),
                    ("unlabeled_share_lt_0.05", lambda d: d.unlabeled_share < 0.05), ("genes_min_ge_200", lambda d: d.genes_min >= 200),
                    ("labelfree_mito_max_le_25_or_no_chrM", lambda d: (d.mito_max <= 25) | d.mito_max.isna())):
        c = f(sc).astype(bool); t = sc.author_object.astype(bool)
        ev.loc[ev.rule == name, "sample_tp_fp_fn_tn"] = f"{int((c & t).sum())}/{int((c & ~t).sum())}/{int((~c & t).sum())}/{int((~c & ~t).sum())}"
    ev.to_csv(f"{a.outdir}/rule_eval.tsv", sep="\t", index=False)

    # check: mouse all-cell MAD-OR share per sample vs the audit (mouse_test_sample_26pct/audit_per_sample.tsv)
    man["inputs"][AUDIT_MM] = sha(AUDIT_MM)
    au = pd.read_csv(AUDIT_MM, sep="\t", dtype={"sample_id": str})
    au = au[(au.configuration == "new_mouse_2.5_2.5_2_6") & (au.group == "all_cells")][["study", "sample_id", "mad_or", "n_cells"]]
    m = sc[sc.organism == "mus_musculus"][["study", "sample_id", "flag_share_all", "n_barcodes", "n_zero_umi"]].merge(au, on=["study", "sample_id"])
    m["ours_pct"] = 100 * m.flag_share_all; m["diff_pct"] = m.ours_pct - m.mad_or
    m.to_csv(f"{a.outdir}/audit_check.tsv", sep="\t", index=False, float_format="%.4g")
    man["audit_check"] = {"n_samples": len(m), "max_abs_diff_pct": float(m.diff_pct.abs().max()) if len(m) else None}
    man["timestamp_end"] = datetime.datetime.now().isoformat(timespec="seconds")
    man["outputs"] = {f: sha(f"{a.outdir}/{f}") for f in ("per_sample.tsv", "per_study.tsv", "rule_eval.tsv", "audit_check.tsv")}
    json.dump(man, open(f"{a.outdir}/manifest.json", "w"), indent=1)
    print("done", flush=True)


if __name__ == "__main__":
    main()
