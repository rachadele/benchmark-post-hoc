#!/usr/bin/env python
"""Are author-unlabeled cells low quality? Compare UMI and detected-gene counts of labeled vs unlabeled cells.

Run: part of main.nf (nextflow run main.nf); standalone: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python bin/qc_labeled_vs_unlabeled.py
Reads the raw Gemma mex matrices (genes x cells) and the author CTA files. A cell is labeled if its
(sample_id, cell_id) appears in the author file. Writes per-sample percentiles (10/50/90) to
qc_labeled_vs_unlabeled.tsv, a per-study summary to qc_labeled_vs_unlabeled_by_study.tsv, per-study
unlabeled:labeled ratios (benchmark samples only) to unlabeled_ratio_by_study.tsv and .png, the figure
qc_labeled_vs_unlabeled.png (per-cell UMI and gene distributions), and input sha256s, git commit and data version to manifest.json. Tables and manifest go to results/qc_labeled_vs_unlabeled/, figures to <outdir>/figures/.
"""
import argparse, glob, os, subprocess, json, hashlib, datetime
from studies import add_organism_args, resolve
import scipy.io, pandas as pd, numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.ticker
import matplotlib.pyplot as plt

# sc-annotation pipeline checkout whose assets/mito_genes_{hs,mm}.tsv list the chrM genes by Ensembl ID with gene_type
# (PR #57 branch mito-gene-list-producer until it merges; main.nf sets SC_PIPELINE_DIR from params.pipeline_dir).
# % mito uses every listed chrM gene present in the sample: the 13 protein-coding genes in most studies, only mt-Rnr1/2 in
# GSE247339.1/.2. Within-study labeled vs unlabeled comparisons hold; pooling % mito across studies mixes gene sets.
PIPE = os.environ.get("SC_PIPELINE_DIR", "/space/grp/rschwartz/rschwartz/sc-annotation-pipeline-mito-fix")
MITO_FILES = [f"{PIPE}/assets/mito_genes_{o}.tsv" for o in ("hs", "mm")]
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ap = argparse.ArgumentParser()
ap.add_argument("--outdir", help="tables + manifest (default: results/<organism>/qc_labeled_vs_unlabeled)")
ap.add_argument("--figdir", help="default: <outdir>/figures")
add_organism_args(ap)
args = ap.parse_args()
G, STUDIES = resolve(args)
args.outdir = args.outdir or f"{ROOT}/results/{args.organism}/qc_labeled_vs_unlabeled"
if hasattr(args, "figdir"): args.figdir = args.figdir or f"{args.outdir}/figures"
if hasattr(args, "qc_counts"): args.qc_counts = args.qc_counts or f"{ROOT}/qc_counts/{args.organism}"
OUT = args.outdir
FIG = args.figdir
os.makedirs(OUT, exist_ok=True)
os.makedirs(FIG, exist_ok=True)

def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()

manifest = {"timestamp": datetime.datetime.now().isoformat(timespec="seconds"), "inputs": {f: sha(f) for f in MITO_FILES},
            "mito_rule": "ensembl_id, every chrM gene in assets/mito_genes_{hs,mm}.tsv present in the sample",
            "mito_genes_present_by_study": {}, "samples_without_mito_genes": []}
_mt = pd.concat([pd.read_csv(f, sep="\t", dtype=str) for f in MITO_FILES]).set_index("ensembl_id")
MITO_IDS = set(_mt.index)
rows, cells = [], []
for s in STUDIES:
    ap = f"{G}/cell_type_assignments/{s}.celltypes.tsv"; manifest["inputs"][ap] = sha(ap)
    a = pd.read_csv(ap, sep="\t", dtype=str)
    a = a[a["cell_type"].notna() & ~a["cell_type"].str.strip().isin(["", "NA"])]  # rerun_ling_na: empty or "NA" label = unlabeled
    for d in sorted(glob.glob(f"{G}/mex/{s}/*/")):
        sid = os.path.basename(d.rstrip("/")).split("_")[0]
        for f in ("matrix.mtx.gz", "barcodes.tsv.gz"): manifest["inputs"][d + f] = sha(d + f)
        X = scipy.io.mmread(f"{d}matrix.mtx.gz").tocsc()
        bc = pd.read_csv(f"{d}barcodes.tsv.gz", header=None)[0].astype(str)
        umi = np.asarray(X.sum(0)).ravel(); genes = np.diff(X.indptr)
        # percent mito, same rule as qc_utils.flag_mito_genes: Ensembl id (features.tsv column 2) in the chrM list.
        # Gemma symbols for chrM genes are bare names (COX1, ND4), so the old MT/mt/Mt prefix rule found none.
        fid = pd.read_csv(f"{d}features.tsv.gz", header=None, sep="\t")[1]
        mito = fid.isin(MITO_IDS).values
        pct_mito = np.divide(100 * np.asarray(X[mito].sum(0)).ravel(), umi, out=np.zeros(len(umi)), where=umi > 0)
        present = manifest["mito_genes_present_by_study"].setdefault(s, [])
        present[:] = sorted(set(present) | set(_mt.loc[fid[mito], "symbol"]))
        if not mito.any():  # no listed chrM gene: % mito undefined
            pct_mito[:] = np.nan; manifest["samples_without_mito_genes"].append(f"{s}/{sid}")
        # genes-vs-counts residual, as in qc_utils.get_lm (fit on log1p, per sample)
        lu, lg = np.log1p(umi), np.log1p(genes)
        ok = umi > 0
        slope, icpt = np.polyfit(lu[ok], lg[ok], 1) if ok.sum() > 2 else (np.nan, np.nan)
        resid = lg - (icpt + slope * lu)
        lab = bc.isin(a.loc[a["sample_id"] == sid, "cell_id"]).values
        r = {"study": s, "sample_id": sid, "n_cells": len(lab), "n_labeled": int(lab.sum()),
             "n_unlabeled": int((~lab).sum()), "matrix_empty": X.nnz == 0}
        if X.nnz == 0:  # Gemma served an all-zero matrix (e.g. GSE214244.1 1161367); not in the benchmark h5ads
            rows.append(r); print(s, sid, "empty matrix, skipped", flush=True); continue
        for name, v in (("umi", umi), ("genes", genes), ("pct_mito", pct_mito), ("genes_counts_resid", resid)):
            for grp, m in (("labeled", lab), ("unlabeled", ~lab)):
                for p in (10, 50, 90):
                    r[f"{name}_{grp}_p{p}"] = float(np.percentile(v[m], p)) if m.any() and not np.isnan(v[m]).all() else np.nan
        rows.append(r)
        cells.append(pd.DataFrame({"study": s, "labeled": lab, "umi": umi, "genes": genes, "pct_mito": pct_mito,
                                   "genes_counts_resid": resid}))
        print(s, sid, "done", flush=True)

df = pd.DataFrame(rows)
df.to_csv(f"{OUT}/qc_labeled_vs_unlabeled.tsv", sep="\t", index=False)
# code version comes from git; inputs outside the repo are tracked by sha256 above
git = lambda *a: subprocess.run(["git", "-C", ROOT, *a], capture_output=True, text=True).stdout.strip()
manifest["git_commit"] = git("rev-parse", "HEAD")
manifest["script_uncommitted_changes"] = bool(git("status", "--porcelain", "--", os.path.abspath(__file__)))
manifest["data_version"] = os.path.basename(G)  # Gemma download the inputs come from
json.dump(manifest, open(f"{OUT}/manifest.json", "w"), indent=1)

# per-study summary over samples with non-empty matrices: medians across samples of the per-sample medians
summ = df[~df["matrix_empty"]].groupby("study", sort=False).agg(
    samples=("sample_id", "size"), samples_no_labels=("n_labeled", lambda x: int((x == 0).sum())),
    cells=("n_cells", "sum"), labeled=("n_labeled", "sum"),
    umi_median_labeled=("umi_labeled_p50", "median"), umi_median_unlabeled=("umi_unlabeled_p50", "median"),
    genes_median_labeled=("genes_labeled_p50", "median"), genes_median_unlabeled=("genes_unlabeled_p50", "median"),
    pct_mito_median_labeled=("pct_mito_labeled_p50", "median"), pct_mito_median_unlabeled=("pct_mito_unlabeled_p50", "median"),
    resid_median_labeled=("genes_counts_resid_labeled_p50", "median"),
    resid_median_unlabeled=("genes_counts_resid_unlabeled_p50", "median"))
summ["frac_labeled"] = summ["labeled"] / summ["cells"]
summ.to_csv(f"{OUT}/qc_labeled_vs_unlabeled_by_study.tsv", sep="\t")

# unlabeled:labeled ratio per study, over samples that go into the benchmark (non-empty matrix, >=1 author label).
# Used to build the augmented eval-pipeline queries at each study's native ratio.
b = df[~df["matrix_empty"] & (df["n_labeled"] > 0)].assign(ratio=lambda x: x["n_unlabeled"] / x["n_labeled"])
ratio = b.groupby("study", sort=False).agg(samples=("sample_id", "size"), labeled=("n_labeled", "sum"),
                                           unlabeled=("n_unlabeled", "sum"), sample_ratio_min=("ratio", "min"),
                                           sample_ratio_max=("ratio", "max"))
ratio.insert(3, "ratio", ratio["unlabeled"] / ratio["labeled"])
ratio.to_csv(f"{OUT}/unlabeled_ratio_by_study.tsv", sep="\t")

# figure: unlabeled:labeled ratio per study (bar) with one dot per sample, log scale
fig, ax = plt.subplots(figsize=(9, 5.5))
xs = np.arange(len(ratio))
ax.bar(xs, ratio["ratio"], color="#d95f02", alpha=0.6, width=0.6, label="study (pooled over samples)")
for xi, st in zip(xs, ratio.index):
    r = b.loc[b["study"] == st, "ratio"].values
    ax.scatter(xi + np.random.default_rng(0).uniform(-0.18, 0.18, len(r)), r, s=22, color="black", zorder=3,
               label="sample" if xi == 0 else None)
ax.axhline(1, color="grey", lw=1, ls=":")
ax.set_yscale("log"); ax.set_ylabel("unlabeled cells per labeled cell")
ax.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}"))  # 0.1, 1, 10 rather than 10^n
ax.set_xticks(xs); ax.set_xticklabels([f"{st} ({v:.2f})" for st, v in ratio["ratio"].items()], fontsize=11, rotation=35, ha="right")
ax.set_title("Unlabeled:labeled cell ratio per study (samples with author labels)", fontsize=13)
ax.legend(frameon=False, fontsize=11); ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout(); fig.savefig(f"{FIG}/unlabeled_ratio_by_study.png", dpi=200); plt.close(fig)
print(summ.round(2).to_string())

# figure: per-cell QC metrics used by the pipeline mask, labeled vs unlabeled, per study
# (boxes: 25-75%, whiskers: 5-95%)
c = pd.concat(cells)
plt.rcParams.update({"font.size": 13})
fig, axes = plt.subplots(2, 2, figsize=(16, 10))
x = np.arange(len(STUDIES)); w = 0.38
metrics = [("umi", "UMIs per cell", True), ("genes", "detected genes per cell", True),
           ("pct_mito", "% mitochondrial counts", False),
           ("genes_counts_resid", "genes vs counts residual (log1p)", False)]
for ax, (col, lab_, logy) in zip(axes.ravel(), metrics):
    for off, flag, color, name in ((-w / 2, True, "#1b9e77", "labeled"), (w / 2, False, "#d95f02", "unlabeled")):
        data = [c.loc[(c["study"] == s) & (c["labeled"] == flag), col].values for s in STUDIES]
        if logy: data = [np.maximum(d, 1) for d in data]
        pos = [xi + off for xi, d in zip(x, data) if len(d)]
        bp = ax.boxplot([d for d in data if len(d)], positions=pos, widths=w * 0.9, whis=(5, 95),
                        showfliers=False, patch_artist=True, medianprops={"color": "black"})
        for b in bp["boxes"]: b.set_facecolor(color)
        ax.plot([], [], "s", color=color, label=name)
    if logy: ax.set_yscale("log")
    if col == "genes_counts_resid": ax.axhline(0, color="grey", lw=0.8, ls=":")
    ax.set_title(lab_ + ": author-labeled vs unlabeled", fontsize=14)
    ax.set_xticks(x); ax.set_xticklabels(STUDIES, rotation=35, ha="right")
    ax.spines[["top", "right"]].set_visible(False)
axes[0, 0].legend(frameon=False)
fig.tight_layout(); fig.savefig(f"{FIG}/qc_labeled_vs_unlabeled.png", dpi=200); plt.close(fig)
