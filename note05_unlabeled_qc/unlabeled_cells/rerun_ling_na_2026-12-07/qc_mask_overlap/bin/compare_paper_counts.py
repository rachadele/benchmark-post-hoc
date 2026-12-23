#!/usr/bin/env python
"""Compare author-labeled cell counts on disk with the final cell counts reported in each paper.

Run: part of main.nf (nextflow run main.nf); standalone: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python bin/compare_paper_counts.py
Paper numbers are hand-curated in assets/paper_reported_counts.tsv (read from the PDFs by the
laptop Zotero session; see the source column). Disk counts come from
results/qc_labeled_vs_unlabeled/qc_labeled_vs_unlabeled.tsv, summed over all non-empty samples (labeled or not). labeled_paper_comparable sums labeled cells over
the samples the paper covers (PAPER_SUBSET), counting empty-matrix samples' author labels too.
Writes results/paper_counts/paper_vs_disk.tsv and manifest.json.
"""
import argparse, os, json, hashlib, datetime, subprocess
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ap = argparse.ArgumentParser()
ap.add_argument("--outdir", default=f"{ROOT}/results/mus_musculus/paper_counts", help="tables + manifest")
ap.add_argument("--paper", default=f"{ROOT}/assets/paper_reported_counts.tsv", help="hand-curated from the paper PDFs")
ap.add_argument("--qc", default=f"{ROOT}/results/mus_musculus/qc_labeled_vs_unlabeled/qc_labeled_vs_unlabeled.tsv", help="from qc_labeled_vs_unlabeled.py")
ap.add_argument("--split", default=f"{ROOT}/results/mus_musculus/paper_counts/split_sample_composition.tsv", help="from split_composition.py")
args = ap.parse_args()
OUT = args.outdir
os.makedirs(OUT, exist_ok=True)
PAPER, DISK, SPLIT = args.paper, args.qc, args.split
# samples comparable to the paper's count (all labeled samples, empty-matrix ones included, unless listed here)
PAPER_SUBSET = {"GSE124952": ("age", "!=", "3 weeks")}  # paper covers adults only; Gemma adds 3 P21 samples

def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()

paper = pd.read_csv(PAPER, sep="\t")
d = pd.read_csv(DISK, sep="\t")
d = d[~d["matrix_empty"]]
disk = d.groupby("study").agg(disk_samples=("sample_id", "size"), disk_samples_with_labels=("n_labeled", lambda x: int((x > 0).sum())),
                              disk_barcodes=("n_cells", "sum"), disk_labeled=("n_labeled", "sum")).reset_index()
m = paper[["study", "paper", "paper_final_cells", "paper_scope"]].merge(disk, on="study", how="left")
sp = pd.read_csv(SPLIT, sep="\t", dtype=str).astype({"n_labeled": float})
def comparable(st):
    t = sp[sp["study"] == st]
    if st in PAPER_SUBSET:
        col, op, val = PAPER_SUBSET[st]
        t = t[(t[col] != val) if op == "!=" else (t[col] == val)]
    return int(t["n_labeled"].sum())
m["labeled_paper_comparable"] = m["study"].map(comparable)
m["comparable_over_paper"] = m["labeled_paper_comparable"] / m["paper_final_cells"]
m["labeled_minus_paper"] = m["disk_labeled"] - m["paper_final_cells"]
m["labeled_over_paper"] = m["disk_labeled"] / m["paper_final_cells"]
m.to_csv(f"{OUT}/paper_vs_disk.tsv", sep="\t", index=False)

git = lambda *a: subprocess.run(["git", "-C", ROOT, *a], capture_output=True, text=True).stdout.strip()
up = json.load(open(os.path.join(os.path.dirname(DISK), "manifest.json")))  # qc_labeled_vs_unlabeled manifest
mt = lambda p: datetime.datetime.fromtimestamp(os.path.getmtime(p)).isoformat(timespec="seconds")
json.dump({"timestamp": datetime.datetime.now().isoformat(timespec="seconds"),
           "inputs": {PAPER: sha(PAPER), DISK: sha(DISK), SPLIT: sha(SPLIT)}, "git_commit": git("rev-parse", "HEAD"),
           "script_uncommitted_changes": bool(git("status", "--porcelain", "--", os.path.abspath(__file__))),
           "data_version": up.get("data_version", "study_names_mouse.txt_author_true_process_samples_true"),
           "ingest_timestamps": {DISK: mt(DISK), SPLIT: mt(SPLIT), "qc_labeled_vs_unlabeled_run": up.get("timestamp")},
           "outputs": {f"{OUT}/paper_vs_disk.tsv": sha(f"{OUT}/paper_vs_disk.tsv")}},
          open(f"{OUT}/manifest.json", "w"), indent=1)
print(m.drop(columns=["paper_scope"]).to_string(index=False))
