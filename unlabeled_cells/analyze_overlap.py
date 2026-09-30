#!/usr/bin/env python
"""Overlap of author un-annotated cells with pipeline QC masked cells, mouse benchmarking studies.

Run: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python analyze_overlap.py
Universe of cells per study = barcodes in the Gemma mex folders (sample_id = folder prefix before '_').
The author file lists annotated cells only, so a cell is un-annotated if it is absent from the file
or has an empty/NA/unknown label. Masks are read from the pipeline results (qc/<study>_mask.tsv).
"""
import glob, os, sys, gzip, json, hashlib, datetime
import pandas as pd, numpy as np
from scipy.stats import fisher_exact
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

R = "/space/grp/rschwartz/rschwartz"
G = f"{R}/get_gemma_data.nf/study_names_mouse.txt_author_true_process_samples_true"
PIPE = f"{R}/sc-annotation-pipeline-rachel-dev/results"
STUDIES = ["GSE124952", "GSE181021.2", "GSE185454", "GSE199460.2", "GSE214244.1", "GSE247339.1", "GSE247339.2"]
UNANNOT = {"", "na", "nan", "none", "unknown", "unassigned", "unlabeled", "unlabelled", "not annotated"}
OUT = os.path.dirname(os.path.abspath(__file__))

def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()

manifest = {"timestamp": datetime.datetime.now().isoformat(timespec="seconds"),
            "unannotated_values_counted": sorted(UNANNOT) + ["cell absent from author file"],
            "inputs": {}}
def reg(p, study):
    manifest["inputs"].setdefault(study, {})[p] = sha(p)

rows, labels_seen = [], {}
for s in STUDIES:
    r = {"study": s}
    # universe from mex barcodes
    univ = []
    for d in sorted(glob.glob(f"{G}/mex/{s}/*/")):
        bc = f"{d}barcodes.tsv.gz"
        reg(bc, s)
        sid = os.path.basename(d.rstrip("/")).split("_")[0]
        with gzip.open(bc, "rt") as f:
            univ += [(sid, l.strip()) for l in f if l.strip()]
    mex = pd.DataFrame(univ, columns=["sample_id", "cell_id"])
    r["n_mex_cells"] = len(mex)
    r["n_mex_dup_keys"] = int(mex.duplicated().sum())
    # author annotations
    ap = f"{G}/cell_type_assignments/{s}.celltypes.tsv"; reg(ap, s)
    a = pd.read_csv(ap, sep="\t", dtype=str, keep_default_na=False)
    r["n_author_rows"] = len(a)
    a["lab"] = a["cell_type"].str.strip().str.lower()
    bad = a["lab"].isin(UNANNOT)
    r["n_author_rows_empty_label"] = int(bad.sum())
    labels_seen[s] = sorted(a.loc[bad, "cell_type"].unique().tolist())
    ann = a.loc[~bad, ["sample_id", "cell_id"]].drop_duplicates()
    ann["annotated"] = True
    r["n_author_annotated_unique"] = len(ann)
    m = mex.drop_duplicates().merge(ann, on=["sample_id", "cell_id"], how="left")
    r["n_annotated_not_in_mex"] = len(ann) - int(m["annotated"].eq(True).sum())
    m["unannotated"] = ~m["annotated"].eq(True)
    r["n_unannotated_mex"] = int(m["unannotated"].sum())
    r["frac_unannotated_mex"] = r["n_unannotated_mex"] / len(m)
    # mask
    cands = sorted(glob.glob(f"{PIPE}/*/{s}/qc/{s}_mask.tsv"))
    if not cands:
        r["mask_file"] = "MISSING"; rows.append(r); continue
    mp = cands[-1]; reg(mp, s); r["mask_file"] = mp
    k = pd.read_csv(mp, sep="\t", dtype=str)
    k = k[k["category"] == "mask"].copy()
    k["masked"] = k["value"].str.lower() == "true"
    r["n_mask_rows"] = len(k); r["n_mask_dup_keys"] = int(k.duplicated(["sample_id", "cell_id"]).sum())
    k = k.drop_duplicates(["sample_id", "cell_id"])[["sample_id", "cell_id", "masked"]]
    j = m.merge(k, on=["sample_id", "cell_id"], how="outer", indicator=True)
    r["n_mex_not_in_mask"] = int((j["_merge"] == "left_only").sum())
    r["n_mask_not_in_mex"] = int((j["_merge"] == "right_only").sum())
    j = j[j["_merge"] == "both"]
    r["n_matched"] = len(j)
    mk, un = j["masked"].astype(bool), j["unannotated"].astype(bool)
    a11, a10, a01, a00 = int((mk & un).sum()), int((mk & ~un).sum()), int((~mk & un).sum()), int((~mk & ~un).sum())
    r.update(masked_unannotated=a11, masked_annotated=a10, unmasked_unannotated=a01, unmasked_annotated=a00,
             n_masked=a11 + a10, n_unannotated=a11 + a01,
             frac_unannotated_masked=a11 / (a11 + a01) if a11 + a01 else np.nan,
             frac_masked_unannotated=a11 / (a11 + a10) if a11 + a10 else np.nan,
             frac_all_masked=(a11 + a10) / len(j))
    r["odds_ratio"], r["fisher_p"] = fisher_exact([[a11, a10], [a01, a00]]) if len(j) else (np.nan, np.nan)
    rows.append(r)

df = pd.DataFrame(rows)
df.to_csv(f"{OUT}/overlap_per_study.tsv", sep="\t", index=False)
manifest["empty_or_na_labels_found_in_author_files"] = labels_seen
manifest["script_sha256"] = sha(os.path.abspath(__file__))
json.dump(manifest, open(f"{OUT}/manifest.json", "w"), indent=1)

# figure
fig, ax = plt.subplots(figsize=(6.5, 3.5))
x = np.arange(len(STUDIES)); w = 0.38
have = df["frac_all_masked"].notna() if "frac_all_masked" in df else pd.Series(False, index=df.index)
ax.bar(x - w/2, df.get("frac_all_masked", pd.Series(np.nan, index=df.index)).fillna(0), w, label="all cells masked", color="#8c8c8c")
ax.bar(x + w/2, df.get("frac_unannotated_masked", pd.Series(np.nan, index=df.index)).fillna(0), w, label="unannotated cells masked", color="#d95f02")
for i, ok in enumerate(have):
    if not ok: ax.text(i, 0.02, "no mask", rotation=90, ha="center", va="bottom", fontsize=8)
ax.set_xticks(x); ax.set_xticklabels(STUDIES, rotation=35, ha="right"); ax.set_ylabel("fraction of cells")
ax.legend(frameon=False); ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout(); fig.savefig(f"{OUT}/fraction_masked.png", dpi=200)
print(df.T.to_string())
