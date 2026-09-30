#!/usr/bin/env python
"""Compare author-labeled cell counts on disk with the final cell counts reported in each paper.

Run: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python scripts/compare_paper_counts.py
Paper numbers are hand-curated in results/paper_counts/paper_reported_counts.tsv (read from the PDFs by the
laptop Zotero session; see the source column). Disk counts come from
results/qc_labeled_vs_unlabeled/qc_labeled_vs_unlabeled.tsv, summed over all non-empty samples (labeled or not).
Writes results/paper_counts/paper_vs_disk.tsv and manifest.json.
"""
import os, json, hashlib, datetime, subprocess
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = f"{ROOT}/results/paper_counts"
PAPER = f"{OUT}/paper_reported_counts.tsv"
DISK = f"{ROOT}/results/qc_labeled_vs_unlabeled/qc_labeled_vs_unlabeled.tsv"

def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()

paper = pd.read_csv(PAPER, sep="\t")
d = pd.read_csv(DISK, sep="\t")
d = d[~d["matrix_empty"]]
disk = d.groupby("study").agg(disk_samples=("sample_id", "size"), disk_samples_with_labels=("n_labeled", lambda x: int((x > 0).sum())),
                              disk_barcodes=("n_cells", "sum"), disk_labeled=("n_labeled", "sum")).reset_index()
m = paper[["study", "paper", "paper_final_cells", "paper_scope"]].merge(disk, on="study", how="left")
m["labeled_minus_paper"] = m["disk_labeled"] - m["paper_final_cells"]
m["labeled_over_paper"] = m["disk_labeled"] / m["paper_final_cells"]
m.to_csv(f"{OUT}/paper_vs_disk.tsv", sep="\t", index=False)

git = lambda *a: subprocess.run(["git", "-C", ROOT, *a], capture_output=True, text=True).stdout.strip()
json.dump({"timestamp": datetime.datetime.now().isoformat(timespec="seconds"),
           "inputs": {PAPER: sha(PAPER), DISK: sha(DISK)}, "git_commit": git("rev-parse", "HEAD"),
           "script_uncommitted_changes": bool(git("status", "--porcelain", "--", os.path.abspath(__file__)))},
          open(f"{OUT}/manifest.json", "w"), indent=1)
print(m.drop(columns=["paper_scope"]).to_string(index=False))
