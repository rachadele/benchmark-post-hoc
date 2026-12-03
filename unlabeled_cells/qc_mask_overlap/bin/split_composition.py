#!/usr/bin/env python
"""Which samples (region, time point, treatment, genotype) does each Gemma split hold, and how many labeled cells each?

Run: part of main.nf (nextflow run main.nf); standalone: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python bin/split_composition.py
Joins Gemma's standardized sample metadata with per-sample labeled/unlabeled counts from
results/qc_labeled_vs_unlabeled/qc_labeled_vs_unlabeled.tsv, so split contents can be matched to the
per-region or per-sample counts in the papers (docs/mouse_study_qc_from_papers.md).
Also adds, for GSE247339, labeled cells per sample in the Gemma CTA saved before the 2026-09-02 ground-truth swap.
Writes results/paper_counts/split_sample_composition.tsv (one row per sample),
split_group_counts.tsv (labeled cells per study x region x time point) and split_manifest.json.
"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2] / "lib"))
import paths  # noqa: E402  path roots: config/paths.env
import argparse, os, json, hashlib, datetime, subprocess
import pandas as pd

G = f"{paths.WORKSPACE}/get_gemma_data.nf/study_names_mouse.txt_author_true_process_samples_true"
STUDIES = ["GSE124952", "GSE181021.2", "GSE185454", "GSE199460.2", "GSE214244.1", "GSE247339.1", "GSE247339.2"]
KEEP = ["region", "BioSource", "age", "time point", "treatment", "genotype", "disease", "cell type"]
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ap = argparse.ArgumentParser()
ap.add_argument("--outdir", default=f"{ROOT}/results/mus_musculus/paper_counts", help="tables + manifest")
ap.add_argument("--qc", default=f"{ROOT}/results/mus_musculus/qc_labeled_vs_unlabeled/qc_labeled_vs_unlabeled.tsv", help="from qc_labeled_vs_unlabeled.py")
args = ap.parse_args()
OUT = args.outdir
os.makedirs(OUT, exist_ok=True)
QC = args.qc
# Gemma CTA files saved before the GSE247339 author ground truth replaced them on 2026-09-02
BACKUP = f"{paths.WORKSPACE}/get_gemma_data.nf/GSE247339_pre_groundtruth_backup_20260902/cell_type_assignments"

def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()

inputs = {QC: sha(QC)}
qc = pd.read_csv(QC, sep="\t", dtype={"sample_id": str})
rows = []
for s in STUDIES:
    mp = f"{G}/metadata_standardized/{s}/{s}_sample_meta_std.tsv"; inputs[mp] = sha(mp)
    m = pd.read_csv(mp, sep="\t", dtype=str)
    m = m[["sample_id", "sample_name"] + [c for c in KEEP if c in m.columns]].assign(study=s)
    rows.append(m.merge(qc.loc[qc["study"] == s, ["sample_id", "n_cells", "n_labeled", "n_unlabeled", "matrix_empty"]],
                        on="sample_id", how="left"))
df = pd.concat(rows)
# labeled cells per sample in the pre-2026-09-02 CTA, to spot samples the current ground truth dropped
bk = []
for s in ["GSE247339.1", "GSE247339.2"]:
    bp = f"{BACKUP}/{s}.celltypes.tsv"; inputs[bp] = sha(bp)
    b = pd.read_csv(bp, sep="\t", dtype=str)
    bk.append(b.groupby("sample_id").size().rename("n_labeled_pre_groundtruth").reset_index().assign(study=s))
df = df.merge(pd.concat(bk), on=["study", "sample_id"], how="left")
cols = ["study", "sample_id", "sample_name"] + [c for c in KEEP if c in df.columns] + \
       ["n_cells", "n_labeled", "n_unlabeled", "matrix_empty", "n_labeled_pre_groundtruth"]
df = df[cols].sort_values(["study", "sample_name"])
df.to_csv(f"{OUT}/split_sample_composition.tsv", sep="\t", index=False)

grp = [c for c in ["region", "age", "time point", "treatment", "genotype"] if c in df.columns]
g = df.fillna({c: "" for c in grp}).groupby(["study"] + grp, dropna=False).agg(
    samples=("sample_id", "size"), labeled=("n_labeled", "sum"), barcodes=("n_cells", "sum")).reset_index()
g = g.loc[:, [c for c in g.columns if not (g[c] == "").all()]]
g.to_csv(f"{OUT}/split_group_counts.tsv", sep="\t", index=False)

git = lambda *a: subprocess.run(["git", "-C", ROOT, *a], capture_output=True, text=True).stdout.strip()
json.dump({"timestamp": datetime.datetime.now().isoformat(timespec="seconds"), "inputs": inputs,
           "data_version": os.path.basename(G), "git_commit": git("rev-parse", "HEAD"),
           "script_uncommitted_changes": bool(git("status", "--porcelain", "--", os.path.abspath(__file__))),
           "ingest_timestamps": {k: datetime.datetime.fromtimestamp(os.path.getmtime(k)).isoformat(timespec="seconds") for k in inputs},
           "outputs": {f"{OUT}/{f}": sha(f"{OUT}/{f}") for f in ("split_sample_composition.tsv", "split_group_counts.tsv")}},
          open(f"{OUT}/split_manifest.json", "w"), indent=1)
print(g.to_string(index=False))
