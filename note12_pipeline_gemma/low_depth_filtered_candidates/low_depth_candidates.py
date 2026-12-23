"""Per-sample depth statistics of the Gemma MEX matrices that the annotation benchmark started from (Gemma issue #1704).

For each sample we read every barcode of the Gemma-exported MEX (before any of our QC) and computed the number of
barcodes, barcodes with zero UMIs, median UMI, UMI quantiles, the share of barcodes under 500 UMIs (the 10x
unfiltered-detection statistic, cutoff 0.2), detected-gene medians, and the share of barcodes carrying a Gemma cell-type
label. Where Gemma's GEO download folder holds the same GSM we also counted the depositor's barcodes, to tell
depositor filtering from Gemma filtering. Statistics are per sample; study values are medians over samples.
"""
import argparse, datetime, glob, gzip, hashlib, json, os, re, sys
from multiprocessing import Pool
import numpy as np, pandas as pd, scipy.io

GD = "/space/grp/rschwartz/rschwartz/get_gemma_data.nf"
GEO = "/space/gemmaData/download/singleCellData/GEO"
SETS = [  # (organism, set label, gemma dir, in benchmark query set)
    ("homo_sapiens", "benchmark_human", f"{GD}/all_homo_sapiens_samples", True),
    ("mus_musculus", "benchmark_mouse", f"{GD}/study_names_mouse.txt_author_true_process_samples_true", True),
    ("mus_musculus", "mouse_extra_2026-12-17", f"{GD}/mouse_extra_studies_2026-12-17_author_true_process_samples_true", False),
]


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()


def count_lines_gz(p):
    with gzip.open(p, "rb") as f:
        return sum(1 for _ in f)


def one(job):
    org, setl, study, d, labeled, bench = job
    base = os.path.basename(d.rstrip("/")); sid = base.split("_")[0]
    gsm = re.search(r"GSM\d+", base)
    X = scipy.io.mmread(f"{d}matrix.mtx.gz").tocsc()
    bc = pd.read_csv(f"{d}barcodes.tsv.gz", header=None)[0].astype(str).values
    umi = np.asarray(X.sum(0)).ravel(); genes = np.diff(X.indptr)
    lab = np.isin(bc, labeled)
    n = len(bc)
    r = {"organism": org, "set": setl, "in_benchmark": bench, "study": study, "sample_id": sid, "sample_name": base,
         "gsm": gsm.group(0) if gsm else "", "n_barcodes": n, "n_genes_matrix": X.shape[0],
         "n_zero_umi": int((umi == 0).sum()), "n_labeled": int(lab.sum()), "labeled_share": lab.mean() if n else np.nan}
    if n:
        q = np.quantile(umi, [0, .01, .1, .25, .5, .75])
        r.update({"umi_min": q[0], "umi_p01": q[1], "umi_p10": q[2], "umi_p25": q[3], "umi_median": q[4], "umi_p75": q[5],
                  "share_umi_lt500": (umi < 500).mean(), "share_umi_lt200": (umi < 200).mean(),
                  "share_umi_lt1000": (umi < 1000).mean(), "genes_min": genes.min(), "genes_median": np.median(genes)})
        if lab.any():
            r.update({"lab_umi_min": umi[lab].min(), "lab_umi_median": np.median(umi[lab]),
                      "lab_share_umi_lt500": (umi[lab] < 500).mean()})
    if gsm:
        p = f"{GEO}/{study.split('.')[0]}/{gsm.group(0)}/barcodes.tsv.gz"
        if os.path.exists(p):
            r["geo_n_barcodes"] = count_lines_gz(p)
    return r


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--outdir", required=True); ap.add_argument("--workers", type=int, default=16)
    a = ap.parse_args(); os.makedirs(a.outdir, exist_ok=True)
    man = {"timestamp_start": datetime.datetime.now().isoformat(timespec="seconds"), "script": os.path.abspath(__file__),
           "script_sha256": sha(os.path.abspath(__file__)),
           "data_version": {s[1]: s[2] for s in SETS}, "inputs_sha256": {}, "input_mtime": {}}
    jobs = []
    for org, setl, gdir, bench in SETS:
        for sdir in sorted(glob.glob(f"{gdir}/mex/*/")):
            study = os.path.basename(sdir.rstrip("/"))
            cta = f"{gdir}/cell_type_assignments/{study}.celltypes.tsv"
            by = {}
            if os.path.exists(cta):
                man["inputs_sha256"][cta] = sha(cta)
                man["input_mtime"][cta] = datetime.datetime.fromtimestamp(os.path.getmtime(cta)).isoformat(timespec="seconds")
                t = pd.read_csv(cta, sep="\t", dtype=str)
                t = t[t["cell_type"].notna() & ~t["cell_type"].str.strip().isin(["", "NA"])]
                by = {sid: g["cell_id"].values for sid, g in t.groupby("sample_id")}
            for d in sorted(glob.glob(f"{sdir}*/")):
                if not all(os.path.exists(d + f) for f in ("matrix.mtx.gz", "barcodes.tsv.gz", "features.tsv.gz")):
                    sys.exit(f"ERROR: incomplete MEX {d}")
                sid = os.path.basename(d.rstrip("/")).split("_")[0]
                jobs.append((org, setl, study, d, by.get(sid, np.array([], dtype=str)), bench))
    print(f"{len(jobs)} samples", flush=True)
    rows = []
    with Pool(a.workers) as pool:
        for i, r in enumerate(pool.imap_unordered(one, jobs, chunksize=1)):
            rows.append(r)
            if i % 50 == 0: print(f"{i + 1}/{len(jobs)} {r['study']} {r['sample_id']}", flush=True)
    for j in jobs:
        d = j[3]; m = d + "matrix.mtx.gz"
        man["inputs_sha256"][d + "barcodes.tsv.gz"] = sha(d + "barcodes.tsv.gz")
        man["input_mtime"][m] = {"bytes": os.path.getsize(m),
                                 "mtime": datetime.datetime.fromtimestamp(os.path.getmtime(m)).isoformat(timespec="seconds")}
    ps = pd.DataFrame(rows).sort_values(["organism", "set", "study", "sample_id"])
    ps["gemma_vs_geo_barcodes"] = ps.n_barcodes / ps.geo_n_barcodes
    ps["rule_unfiltered"] = ps.share_umi_lt500 > 0.2
    ps.to_csv(f"{a.outdir}/per_sample.tsv", sep="\t", index=False, float_format="%.6g")
    g = ps.groupby(["organism", "set", "in_benchmark", "study"])
    st = g[["n_barcodes", "n_zero_umi", "labeled_share", "umi_min", "umi_p10", "umi_median", "share_umi_lt500",
            "share_umi_lt200", "genes_min", "genes_median", "lab_umi_min", "lab_umi_median", "geo_n_barcodes",
            "gemma_vs_geo_barcodes"]].median().add_prefix("med_")
    st["n_samples"] = g.size()
    st["min_share_umi_lt500"] = g.share_umi_lt500.min(); st["max_share_umi_lt500"] = g.share_umi_lt500.max()
    st["min_umi_median"] = g.umi_median.min(); st["max_umi_median"] = g.umi_median.max()
    st["n_samples_rule_unfiltered"] = g.rule_unfiltered.sum()
    st["n_samples_share_0.2_0.45"] = g.share_umi_lt500.apply(lambda s: ((s > 0.2) & (s <= 0.45)).sum())
    st["n_samples_median_lt500"] = g.umi_median.apply(lambda s: (s < 500).sum())
    st["n_samples_with_geo_barcodes"] = g.geo_n_barcodes.count()
    st = st.reset_index()
    st.to_csv(f"{a.outdir}/per_study.tsv", sep="\t", index=False, float_format="%.6g")
    man["timestamp_end"] = datetime.datetime.now().isoformat(timespec="seconds")
    man["outputs_sha256"] = {f: sha(f"{a.outdir}/{f}") for f in ("per_sample.tsv", "per_study.tsv")}
    man["n_samples"] = len(ps); man["n_studies"] = len(st)
    json.dump(man, open(f"{a.outdir}/manifest.json", "w"), indent=1)
    print("done", flush=True)


if __name__ == "__main__":
    main()
