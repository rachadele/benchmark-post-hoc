#!/usr/bin/env python
"""Author-unannotated cells in the mouse benchmarking studies: how many are QC-masked, and what the pipeline predicts them to be.

Run: part of main.nf (nextflow run main.nf); standalone: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python bin/unannotated_cells.py
Universe of cells per study = barcodes in the Gemma mex folders (sample_id = folder prefix before '_').
The author file lists annotated cells only, so a cell is unannotated if it is absent from the file
or has an empty/NA/unknown label. Masks and predicted cell types come from the same pipeline results dir;
when a study has no pipeline output, the mask comes from qc_counts/<study>_cell_flags.tsv.gz (no predictions).

Outputs (tables + manifest in results/gemma_qc/unannotated/, figures in <outdir>/figures/):
  unannotated_masked_counts.tsv       per study: unannotated cells masked vs unmasked (question 1);
                                      masked cells unannotated vs annotated (question 3)
  unannotated_predicted_celltypes.tsv per study, level, predicted type, mask status: cell counts (question 2)
  unannotated_masked.png (q1), masked_unannotated.png (q3), unannotated_predicted/unannotated_predicted_<level>.png (q2)
  manifest.json                       sha256 of every input, git commit, data version, timestamp
"""
import argparse, glob, os, subprocess, gzip, json, hashlib, datetime
import pandas as pd, numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

R = "/space/grp/rschwartz/rschwartz"
G = f"{R}/get_gemma_data.nf/study_names_mouse.txt_author_true_process_samples_true"
PIPE = f"{R}/sc-annotation-pipeline-rachel-dev/results"
STUDIES = ["GSE124952", "GSE181021.2", "GSE185454", "GSE199460.2", "GSE214244.1", "GSE247339.1", "GSE247339.2"]
LEVELS = ["family", "class", "subclass"]
UNANNOT = {"", "na", "nan", "none", "unknown", "unassigned", "unlabeled", "unlabelled", "not annotated"}
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ap = argparse.ArgumentParser()
ap.add_argument("--outdir", default=f"{ROOT}/results/gemma_qc/unannotated", help="tables + manifest")
ap.add_argument("--figdir", default=f"{ROOT}/results/gemma_qc/unannotated/figures")
ap.add_argument("--qc-counts", default=f"{ROOT}/qc_counts", help="local QC flags, used when a study has no pipeline mask")
args = ap.parse_args()
OUT = args.outdir
FIG = args.figdir
os.makedirs(OUT, exist_ok=True)
os.makedirs(FIG, exist_ok=True)
QCC = os.path.realpath(args.qc_counts)  # resolve Nextflow staging symlink so manifests show the real path
os.makedirs(f"{FIG}/predicted", exist_ok=True)
KEY = ["sample_id", "cell_id"]
C_MASK, C_UNMASK = "#d95f02", "#8c8c8c"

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

def mtx_empty(p):
    """True if the MatrixMarket header reports zero non-zero entries."""
    with gzip.open(p, "rt") as f:
        for l in f:
            if not l.startswith("%"): return int(l.split()[2]) == 0

def unannotated_cells(s):
    univ = []
    for d in sorted(glob.glob(f"{G}/mex/{s}/*/")):
        bc = f"{d}barcodes.tsv.gz"; reg(bc, s)
        sid = os.path.basename(d.rstrip("/")).split("_")[0]
        if mtx_empty(f"{d}matrix.mtx.gz"):  # all-zero matrix from Gemma, not in the benchmark h5ads
            manifest.setdefault("empty_matrix_samples_skipped", []).append(f"{s}/{sid}"); continue
        with gzip.open(bc, "rt") as f:
            univ += [(sid, l.strip()) for l in f if l.strip()]
    mex = pd.DataFrame(univ, columns=KEY).drop_duplicates()
    ap = f"{G}/cell_type_assignments/{s}.celltypes.tsv"; reg(ap, s)
    a = pd.read_csv(ap, sep="\t", dtype=str, keep_default_na=False)
    ann = a.loc[~a["cell_type"].str.strip().str.lower().isin(UNANNOT), KEY].drop_duplicates()
    m = mex.merge(ann.assign(annotated=True), on=KEY, how="left")
    return mex, m.loc[~m["annotated"].eq(True), KEY]

def pipeline_dir(s):
    """Latest results dir holding both the mask and the predicted cell types for a study."""
    for d in sorted(glob.glob(f"{PIPE}/*/{s}"), reverse=True):
        if os.path.exists(f"{d}/qc/{s}_mask.tsv") and all(
                os.path.exists(f"{d}/predicted_celltypes/{s}_{l}_cell_type.tsv") for l in LEVELS):
            return d
    return None

count_rows, type_rows = [], []
for s in STUDIES:
    mex, un = unannotated_cells(s)
    r = {"study": s, "n_cells": len(mex), "n_unannotated": len(un)}
    d = pipeline_dir(s)
    qp = f"{QCC}/{s}_cell_flags.tsv.gz"
    r["results_dir"] = d if d else "MISSING"
    if d:
        # pipeline mask (qc/<study>_mask.tsv)
        mp = f"{d}/qc/{s}_mask.tsv"; reg(mp, s)
        k = pd.read_csv(mp, sep="\t", dtype=str)
        k = k[k["category"] == "mask"].drop_duplicates(KEY)
        k["masked"] = k["value"].str.lower() == "true"
        r["mask_source"] = mp
    elif os.path.exists(qp):
        # same QC logic run locally on the mex folders (qc_counts/qc_counts_local.py), no predictions
        reg(qp, s)
        k = pd.read_csv(qp, sep="\t", dtype=str).drop_duplicates(KEY)
        k["masked"] = k["masked"].str.lower() == "true"
        r["mask_source"] = qp
    else:
        r["mask_source"] = "MISSING"; count_rows.append(r); continue
    u = un.merge(k[KEY + ["masked"]], on=KEY, how="left")
    r["n_unannotated_not_in_mask"] = int(u["masked"].isna().sum())
    u = u.dropna(subset=["masked"])
    r["unannotated_masked"] = int(u["masked"].sum())
    r["unannotated_unmasked"] = int((~u["masked"].astype(bool)).sum())
    r["frac_unannotated_masked"] = r["unannotated_masked"] / len(u) if len(u) else np.nan
    # question 3: of all masked cells (among mex cells), how many are unannotated
    mk_all = mex.merge(k.loc[k["masked"], KEY], on=KEY, how="inner")
    r["n_masked"] = len(mk_all)
    r["masked_annotated"] = r["n_masked"] - r["unannotated_masked"]
    r["frac_masked_unannotated"] = r["unannotated_masked"] / r["n_masked"] if r["n_masked"] else np.nan
    for l in (LEVELS if d else []):
        pp = f"{d}/predicted_celltypes/{s}_{l}_cell_type.tsv"; reg(pp, s)
        p = pd.read_csv(pp, sep="\t", dtype=str).drop_duplicates(KEY)
        up = u.merge(p[KEY + ["cell_type"]], on=KEY, how="left")
        r[f"n_unannotated_no_prediction_{l}"] = int(up["cell_type"].isna().sum())
        up["cell_type"] = up["cell_type"].fillna("no prediction")
        up["mask_status"] = np.where(up["masked"].astype(bool), "masked", "unmasked")
        g = up.groupby(["cell_type", "mask_status"]).size().rename("n_cells").reset_index()
        type_rows.append(g.assign(study=s, level=l))
    count_rows.append(r)

counts = pd.DataFrame(count_rows)
counts.to_csv(f"{OUT}/unannotated_masked_counts.tsv", sep="\t", index=False)
types = pd.concat(type_rows)[["study", "level", "cell_type", "mask_status", "n_cells"]] if type_rows else \
    pd.DataFrame(columns=["study", "level", "cell_type", "mask_status", "n_cells"])
types.to_csv(f"{OUT}/unannotated_predicted_celltypes.tsv", sep="\t", index=False)
# code version comes from git; inputs outside the repo are tracked by sha256 above
git = lambda *a: subprocess.run(["git", "-C", ROOT, *a], capture_output=True, text=True).stdout.strip()
manifest["git_commit"] = git("rev-parse", "HEAD")
manifest["script_uncommitted_changes"] = bool(git("status", "--porcelain", "--", os.path.abspath(__file__)))
manifest["data_version"] = os.path.basename(G)  # Gemma download the inputs come from
json.dump(manifest, open(f"{OUT}/manifest.json", "w"), indent=1)

# figure 1: unannotated cells per study, split into masked and unmasked
have = counts["mask_source"].ne("MISSING")
fig, ax = plt.subplots(figsize=(7, 3.8))
y = np.arange(len(counts))[::-1]
mk = counts.get("unannotated_masked", pd.Series(0, index=counts.index)).fillna(0)
um = counts.get("unannotated_unmasked", pd.Series(0, index=counts.index)).fillna(0)
ax.barh(y, mk, color=C_MASK, label="masked")
ax.barh(y, um, left=mk, color=C_UNMASK, label="unmasked")
for yi, (_, row) in zip(y, counts.iterrows()):
    if row["mask_source"] == "MISSING":
        ax.text(0, yi, f"  no mask ({int(row['n_unannotated']):,} unannotated)", va="center", fontsize=8)
    else:
        ax.text(row["unannotated_masked"] + row["unannotated_unmasked"], yi,
                f"  {int(row['unannotated_masked']):,} masked / {int(row['unannotated_unmasked']):,} unmasked"
                f" ({row['frac_unannotated_masked']:.0%} masked)", va="center", fontsize=8)
ax.set_yticks(y); ax.set_yticklabels(counts["study"])
ax.set_xlabel("unannotated cells"); ax.set_xlim(0, max(1, (mk + um).max()) * 1.9)
ax.set_title("Unannotated cells: masked vs unmasked by pipeline QC", fontsize=10)
ax.legend(frameon=False, fontsize=8, loc="upper right"); ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout(); fig.savefig(f"{FIG}/unannotated_masked.png", dpi=200); plt.close(fig)

# figure 3: masked cells per study, split into unannotated and annotated
fig, ax = plt.subplots(figsize=(7, 3.8))
mu = counts.get("unannotated_masked", pd.Series(0, index=counts.index)).fillna(0)
ma = counts.get("masked_annotated", pd.Series(0, index=counts.index)).fillna(0)
ax.barh(y, mu, color=C_MASK, label="unannotated")
ax.barh(y, ma, left=mu, color="#1b9e77", label="annotated")
for yi, (_, row) in zip(y, counts.iterrows()):
    if row["mask_source"] == "MISSING":
        ax.text(0, yi, "  no mask", va="center", fontsize=8)
    else:
        ax.text(row["n_masked"], yi, f"  {int(row['unannotated_masked']):,} unannotated / {int(row['masked_annotated']):,} annotated"
                f" ({row['frac_masked_unannotated']:.0%} unannotated)", va="center", fontsize=8)
ax.set_yticks(y); ax.set_yticklabels(counts["study"])
ax.set_xlabel("masked cells"); ax.set_xlim(0, max(1, (mu + ma).max()) * 2.6)
ax.set_title("Masked cells: unannotated vs annotated by authors", fontsize=10)
ax.legend(frameon=False, fontsize=8, loc="upper right"); ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout(); fig.savefig(f"{FIG}/masked_unannotated.png", dpi=200); plt.close(fig)

# figure 2: predicted cell type of unannotated cells, one panel per study with results, per level
for l in LEVELS:
    t = types[types["level"] == l]
    studies = [s for s in STUDIES if s in set(t["study"])]
    if not studies: continue
    fig, axes = plt.subplots(1, len(studies), figsize=(10 * len(studies), 0.35 * t["cell_type"].nunique() + 1.5),
                             squeeze=False)
    for ax, s in zip(axes[0], studies):
        w = t[t["study"] == s].pivot_table(index="cell_type", columns="mask_status", values="n_cells",
                                           aggfunc="sum", fill_value=0)
        for c in ["masked", "unmasked"]:
            if c not in w: w[c] = 0
        w = w.assign(total=w["masked"] + w["unmasked"]).sort_values("total")
        yy = np.arange(len(w))
        ax.barh(yy, w["masked"], color=C_MASK, label="masked")
        ax.barh(yy, w["unmasked"], left=w["masked"], color=C_UNMASK, label="unmasked")
        n = w["total"].sum()
        for yi, (tot, m_) in enumerate(zip(w["total"], w["masked"])):
            ax.text(tot, yi, f"  {tot:,} ({tot / n:.0%}; {m_ / tot:.0%} masked)", va="center", fontsize=7)
        ax.set_yticks(yy); ax.set_yticklabels(w.index, fontsize=8)
        ax.set_xlim(0, w["total"].max() * 1.8); ax.set_xlabel("unannotated cells")
        ax.set_title(f"{s}: predicted {l} of {n:,} unannotated cells", fontsize=10)
        ax.legend(frameon=False, fontsize=8, loc="lower right"); ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout(); fig.savefig(f"{FIG}/predicted/unannotated_predicted_{l}.png", dpi=200); plt.close(fig)

print(counts.T.to_string())
