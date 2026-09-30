#!/usr/bin/env python
"""Match the GEO author cell annotations for GSE199460 (CD31-enriched ECs) to Gemma's GSE199460.2 barcodes.

Run (one-off, not part of main.nf): /home/rschwartz/anaconda3/envs/scanpyenv/bin/python oneoff/gse199460/1_match_labels.py
Input: external/GSE199460/GSE199460_cell_annotation.meta_data.cd31_selection.csv.gz, downloaded from
https://ftp.ncbi.nlm.nih.gov/geo/series/GSE199nnn/GSE199460/suppl/ (Seurat meta.data; row names are
<sample>_<barcode>). The file names its fifth sample "EAE3", but the only remaining CD31 EAE library is
EAE2_CD31 (GSM5973623).
Samples are matched by barcodes, not names: each GEO sample goes to the Gemma sample holding most of its
barcodes. Name-based matching ("<prefix>_CD31") is wrong for 4 of 5 samples (the names are swapped between the
author file and Gemma/GEO), and it is what produced Gemma's current 283 labels, which are chance barcode collisions.
Writes to results/gse199460/:
  GSE199460.2.celltypes.from_geo.tsv  labels in Gemma CTA format (sample_id, cell_id, cell_type), matched cells only
  match_per_sample.tsv                per GEO sample: author condition, name-based vs barcode-based Gemma sample,
                                      cells matched, current Gemma labels overlapping
  cross_match.tsv                     barcodes of each GEO sample found in each Gemma sample (sample swap check)
  manifest.json
"""
import argparse, os, glob, gzip, json, hashlib, datetime, subprocess
import pandas as pd

G = "/space/grp/rschwartz/rschwartz/get_gemma_data.nf/study_names_mouse.txt_author_true_process_samples_true"
STUDY = "GSE199460.2"
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
ap = argparse.ArgumentParser()
ap.add_argument("--outdir", default=f"{ROOT}/results/gse199460", help="tables + manifest")
ap.add_argument("--geo", default=f"{ROOT}/external/GSE199460/GSE199460_cell_annotation.meta_data.cd31_selection.csv.gz")
args = ap.parse_args()
OUT = args.outdir
os.makedirs(OUT, exist_ok=True)
GEO = args.geo
SAMPLE_ALIAS = {"EAE3": "EAE2"}  # GEO file's fifth CD31 sample; see docstring
os.makedirs(OUT, exist_ok=True)

def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()

inputs = {GEO: sha(GEO)}
geo = pd.read_csv(GEO, index_col=0)
geo["geo_prefix"] = geo.index.str.split("_").str[0]
geo["cell_id"] = geo.index.str.split("_", n=1).str[1]
geo["sample_name_by_name"] = geo["geo_prefix"].replace(SAMPLE_ALIAS) + "_CD31"  # naive name-based mapping

mp = f"{G}/metadata_standardized/{STUDY}/{STUDY}_sample_meta_std.tsv"; inputs[mp] = sha(mp)
meta = pd.read_csv(mp, sep="\t", dtype=str)[["sample_id", "sample_name"]]

# Gemma barcodes per sample
bcs = []
for d in sorted(glob.glob(f"{G}/mex/{STUDY}/*/")):
    sid = os.path.basename(d.rstrip("/")).split("_")[0]
    bp = f"{d}barcodes.tsv.gz"; inputs[bp] = sha(bp)
    with gzip.open(bp, "rt") as f:
        bcs += [(sid, l.strip()) for l in f if l.strip()]
mex = pd.DataFrame(bcs, columns=["sample_id", "cell_id"]).assign(in_gemma=True)

# map each GEO sample to the Gemma sample holding most of its barcodes (names disagree for 4 of 5 samples)
ov = geo[["geo_prefix", "cell_id"]].merge(mex[["sample_id", "cell_id"]], on="cell_id").groupby(["geo_prefix", "sample_id"]).size()
best = ov.groupby(level=0).idxmax().map(lambda t: t[1])
geo["sample_id"] = geo["geo_prefix"].map(best)
geo = geo.merge(meta, on="sample_id", how="left")
geo["name_swapped"] = geo["sample_name"] != geo["sample_name_by_name"]

cp = f"{G}/cell_type_assignments/{STUDY}.celltypes.tsv"; inputs[cp] = sha(cp)
cur = pd.read_csv(cp, sep="\t", dtype=str)[["sample_id", "cell_id", "cell_type"]].rename(columns={"cell_type": "gemma_label"})

m = geo.merge(mex, on=["sample_id", "cell_id"], how="left").merge(cur, on=["sample_id", "cell_id"], how="left")
m["in_gemma"] = m["in_gemma"].eq(True)
m.loc[m["in_gemma"], ["sample_id", "cell_id", "cell_types"]].rename(columns={"cell_types": "cell_type"}) \
    .to_csv(f"{OUT}/{STUDY}.celltypes.from_geo.tsv", sep="\t", index=False)

per = m.groupby(["geo_prefix", "condition", "sample_name_by_name", "sample_name", "sample_id", "name_swapped"], dropna=False).agg(
    geo_cells=("cell_id", "size"), matched=("in_gemma", "sum"),
    gemma_labeled_overlap=("gemma_label", lambda x: int(x.notna().sum()))).reset_index()
per["unmatched"] = per["geo_cells"] - per["matched"]
per = per.merge(mex.groupby("sample_id").size().rename("gemma_barcodes").reset_index(), on="sample_id", how="left")
per = per.merge(cur.groupby("sample_id").size().rename("gemma_labels_current").reset_index(), on="sample_id", how="left")
per.to_csv(f"{OUT}/match_per_sample.tsv", sep="\t", index=False)

# cross-match table: barcodes of each GEO sample found in each Gemma sample (detects sample swaps; chance overlap
# between two 10x libraries is ~1% of cells)
gemma_names = dict(zip(meta["sample_id"], meta["sample_name"]))
x = geo[["geo_prefix", "cell_id"]].merge(mex[["sample_id", "cell_id"]], on="cell_id")
x["gemma_sample"] = x["sample_id"].map(gemma_names) + " (" + x["sample_id"] + ")"
cross = pd.crosstab(x["geo_prefix"], x["gemma_sample"])
cross.insert(0, "geo_cells", geo.groupby("geo_prefix").size())
cross.to_csv(f"{OUT}/cross_match.tsv", sep="\t")

git = lambda *a: subprocess.run(["git", "-C", ROOT, *a], capture_output=True, text=True).stdout.strip()
json.dump({"timestamp": datetime.datetime.now().isoformat(timespec="seconds"), "inputs": inputs,
           "sample_alias": SAMPLE_ALIAS, "data_version": os.path.basename(G),
           "geo_source": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE199nnn/GSE199460/suppl/",
           "git_commit": git("rev-parse", "HEAD"),
           "script_uncommitted_changes": bool(git("status", "--porcelain", "--", os.path.abspath(__file__)))},
          open(f"{OUT}/manifest.json", "w"), indent=1)
print(per.to_string(index=False)); print(cross.to_string())
