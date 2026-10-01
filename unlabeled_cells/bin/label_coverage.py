#!/usr/bin/env python
"""How many Gemma barcodes per study carry an author label? Cheap screen (barcodes + CTA only, no matrices).

Run: part of main.nf; standalone: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python bin/label_coverage.py --organism <org>
Screens every study in the organism's get_gemma_data outdir; the human screen picked the human study set in
bin/studies.py. A cell is labeled if its (sample_id, cell_id) appears in the author CTA with a
non-empty, non-"unknown" label. Writes label_coverage_by_sample.tsv, label_coverage_by_study.tsv and manifest.json.
"""
import argparse, glob, gzip, os, json, hashlib, datetime, subprocess
import pandas as pd
from studies import ORGANISMS

UNANNOT = {"", "na", "nan", "none", "unknown", "unassigned", "unlabeled", "unlabelled", "not annotated"}
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ap = argparse.ArgumentParser()
ap.add_argument("--organism", default="homo_sapiens", choices=sorted(ORGANISMS))
ap.add_argument("--gemma-dir", help="default: the organism's get_gemma_data outdir (bin/studies.py)")
ap.add_argument("--studies", nargs="*", help="default: every study with a mex folder")
ap.add_argument("--outdir", help="default: results/<organism>/label_coverage")
args = ap.parse_args()
G = args.gemma_dir or ORGANISMS[args.organism]["gemma_dir"]
args.outdir = args.outdir or f"{ROOT}/results/{args.organism}/label_coverage"
os.makedirs(args.outdir, exist_ok=True)

def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()

studies = args.studies or sorted(os.listdir(f"{G}/mex"))
inputs, rows = {}, []
for s in studies:
    cp = f"{G}/cell_type_assignments/{s}.celltypes.tsv"; inputs[cp] = sha(cp)
    a = pd.read_csv(cp, sep="\t", dtype=str, keep_default_na=False, usecols=["sample_id", "cell_id", "cell_type"])
    a = a[~a["cell_type"].str.strip().str.lower().isin(UNANNOT)]
    lab = a.groupby("sample_id")["cell_id"].apply(set).to_dict()
    for d in sorted(glob.glob(f"{G}/mex/{s}/*/")):
        sid = os.path.basename(d.rstrip("/")).split("_")[0]
        bp = f"{d}barcodes.tsv.gz"; inputs[bp] = sha(bp)
        with gzip.open(bp, "rt") as f:
            bcs = {l.strip() for l in f if l.strip()}
        n_lab = len(bcs & lab.get(sid, set()))
        rows.append({"study": s, "sample_id": sid, "n_barcodes": len(bcs), "n_labeled": n_lab,
                     "n_labels_not_in_barcodes": len(lab.get(sid, set()) - bcs)})
    print(s, "done", flush=True)

df = pd.DataFrame(rows)
df.to_csv(f"{args.outdir}/label_coverage_by_sample.tsv", sep="\t", index=False)
st = df.groupby("study", sort=False).agg(samples=("sample_id", "size"),
                                          samples_no_labels=("n_labeled", lambda x: int((x == 0).sum())),
                                          barcodes=("n_barcodes", "sum"), labeled=("n_labeled", "sum"),
                                          labels_not_in_barcodes=("n_labels_not_in_barcodes", "sum"))
st["frac_labeled"] = st["labeled"] / st["barcodes"]
st.to_csv(f"{args.outdir}/label_coverage_by_study.tsv", sep="\t")
git = lambda *a: subprocess.run(["git", "-C", ROOT, *a], capture_output=True, text=True).stdout.strip()
json.dump({"timestamp": datetime.datetime.now().isoformat(timespec="seconds"), "inputs": inputs,
           "data_version": os.path.basename(G), "git_commit": git("rev-parse", "HEAD"),
           "script_uncommitted_changes": bool(git("status", "--porcelain", "--", os.path.abspath(__file__)))},
          open(f"{args.outdir}/manifest.json", "w"), indent=1)
print(st.round(3).to_string())
