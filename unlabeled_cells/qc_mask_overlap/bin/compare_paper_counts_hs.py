#!/usr/bin/env python
"""Human counterpart of compare_paper_counts.py: paper-reported final cell counts vs author-labeled and total
barcodes on disk, for the nine human query studies plus the PsychENCODE cohorts (Emani 2024 Table S2).

Run: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python bin/compare_paper_counts_hs.py
Paper numbers: assets/paper_reported_counts_hs.tsv (from bin/curate_paper_counts_hs.py; page + quote per number).
Disk numbers: results/homo_sapiens/label_coverage/label_coverage_by_sample.tsv (barcodes and author labels per
sample, the same Gemma download the mouse comparison reads). The script re-hashes the barcode and CTA files that
label_coverage hashed and records any drift in the manifest. Velmeshev-2019 sums Gemma's .1 and .2 splits.
pct_diff = 100 * (disk - paper) / paper. Comparisons are per study; cells are never pooled across studies.
Writes results/homo_sapiens/paper_counts/paper_vs_disk.tsv and manifest.json.
"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2] / "lib"))
import paths  # noqa: E402  path roots: config/paths.env
import argparse, os, json, hashlib, datetime, subprocess, glob
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
G = f"{paths.WORKSPACE}/get_gemma_data.nf/all_homo_sapiens_samples"
ap = argparse.ArgumentParser()
ap.add_argument("--outdir", default=f"{ROOT}/results/homo_sapiens/paper_counts")
ap.add_argument("--paper", default=f"{ROOT}/assets/paper_reported_counts_hs.tsv")
ap.add_argument("--cov", default=f"{ROOT}/results/homo_sapiens/label_coverage/label_coverage_by_sample.tsv")
args = ap.parse_args()
os.makedirs(args.outdir, exist_ok=True)
GROUP = {"Velmeshev-2019": ["Velmeshev-2019.1", "Velmeshev-2019.2"]}  # paper cohort -> Gemma splits

def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()

mtime = lambda p: datetime.datetime.fromtimestamp(os.path.getmtime(p)).isoformat(timespec="seconds")
paper = pd.read_csv(args.paper, sep="\t", dtype={"paper_final_cells": "Int64"})
cov = pd.read_csv(args.cov, sep="\t")
rows, ingest = [], {}
for _, p in paper.iterrows():
    splits = GROUP.get(p["study"], [p["study"]])
    d = cov[cov["study"].isin(splits)]
    for s in splits:
        cta = f"{G}/cell_type_assignments/{s}.celltypes.tsv"
        bcs = sorted(glob.glob(f"{G}/mex/{s}/*/barcodes.tsv.gz"))
        ingest[s] = {"cta_mtime": mtime(cta), "barcodes_mtime_min": min(map(mtime, bcs)), "barcodes_mtime_max": max(map(mtime, bcs))}
    n = p["paper_final_cells"]
    lab, tot = int(d["n_labeled"].sum()), int(d["n_barcodes"].sum())
    pct = lambda x: round(100 * (x - n) / n, 2) if pd.notna(n) else pd.NA
    rows.append({"study": p["study"], "gemma_splits": ",".join(splits), "paper": p["paper"], "paper_final_cells": n,
                 "count_page": p["count_page"], "comparable": p["comparable"], "disk_samples": len(d),
                 "disk_samples_with_labels": int((d["n_labeled"] > 0).sum()), "disk_labeled": lab, "disk_total": tot,
                 "frac_labeled": round(lab / tot, 4), "labeled_minus_paper": (lab - n) if pd.notna(n) else pd.NA,
                 "pct_diff_labeled": pct(lab), "pct_diff_total": pct(tot), "paper_scope": p["paper_scope"]})
m = pd.DataFrame(rows)
out = f"{args.outdir}/paper_vs_disk.tsv"
m.to_csv(out, sep="\t", index=False)

# drift check: do the files label_coverage hashed still match?
lc = json.load(open(os.path.join(os.path.dirname(args.cov), "manifest.json")))
studies = {s for v in m["gemma_splits"] for s in v.split(",")}
checked = {k: v for k, v in lc["inputs"].items() if any(f"/{s}." in k or f"/mex/{s}/" in k for s in studies)}
drift = [k for k, v in checked.items() if sha(k) != v]
git = lambda *a: subprocess.run(["git", "-C", ROOT, *a], capture_output=True, text=True).stdout.strip()
json.dump({"timestamp": datetime.datetime.now().isoformat(timespec="seconds"),
           "script": os.path.abspath(__file__), "git_commit": git("rev-parse", "HEAD"),
           "script_uncommitted_changes": bool(git("status", "--porcelain", "--", os.path.abspath(__file__))),
           "data_version": os.path.basename(G), "label_coverage_timestamp": lc["timestamp"],
           "inputs": {args.paper: sha(args.paper), args.cov: sha(args.cov)},
           "outputs": {out: sha(out)},
           "label_coverage_inputs_rechecked": len(checked), "label_coverage_inputs_changed": drift,
           "ingest_timestamps": ingest},
          open(f"{args.outdir}/manifest.json", "w"), indent=1)
print(m.drop(columns=["paper_scope", "gemma_splits"]).to_string(index=False))
print("label_coverage inputs re-checked:", len(checked), "changed:", len(drift))
