#!/usr/bin/env python
"""QC outlier flags and mask for mouse studies from local mex folders, without scVI or classification.

Reuses the sc-annotation pipeline's bin/qc_utils.py from SC_PIPELINE_DIR (same outlier definitions and nmads as PROCESS_QC):
per sample MAD outliers on umi, genes, mito, a counts vs genes line, and scrublet doublets. The mask is true
when a cell is an outlier in any category, as in process_QC.write_mask_file. Cell keys follow the pipeline:
sample_id is the mex folder name up to the first underscore, cell_id is the barcode.

Run: part of main.nf (QC_COUNTS, one SLURM job per study in the scanpyenv container, published and cached in results/<organism>/qc_counts/).
Standalone: singularity exec -B /space,/scratch <scanpyenv img> python bin/qc_counts_local.py STUDY [STUDY ...] [--gemma-dir <dir>] [--outdir <dir>]
"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2] / "lib"))
import paths  # noqa: E402  path roots: config/paths.env
import gzip
import hashlib
import json
import os
import sys
import warnings
from datetime import datetime, timezone
from pathlib import Path

warnings.filterwarnings("ignore")
import anndata as ad
import pandas as pd
import scanpy as sc

# sc-annotation pipeline checkout to import qc_utils from. Default: PR #56 branch (fix/mito-genes-by-ensembl, mito genes
# by Ensembl ID) until it merges; main.nf sets SC_PIPELINE_DIR from params.pipeline_dir.
PIPE = Path(paths.SC_PIPELINE_DIR)
sys.path.insert(0, str(PIPE / "bin"))
from qc_utils import get_qc_metrics  # noqa: E402

MEX = None  # set from --gemma-dir in __main__
GENES = PIPE / "assets/gemma_genes.tsv"
NMADS = {"mito": 20, "umi": 5, "genes": 5, "counts": 5}  # nextflow.config default
OUT = None  # set from --outdir in __main__
MITO_RULES = set()  # rule(s) qc_utils used to flag mito genes, recorded in the manifest
FLAGS = ["counts_outlier", "mito_outlier", "umi_outlier", "genes_outlier", "predicted_doublet"]


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def read_study(study):
    parts = {}
    inputs = {}
    skipped = []
    for sample_dir in sorted(os.listdir(MEX / study)):
        p = MEX / study / sample_dir
        if not p.is_dir():  # e.g. mex/GSE214244.1/sample_meta.tsv (added 2026-10-14)
            continue
        a = sc.read_10x_mtx(p)
        if a.X.nnz == 0:  # all zero count matrix (e.g. GSE214244.1 sample 1161367): MAD is meaningless, skip
            skipped.append({"sample_dir": sample_dir, "n_barcodes": int(a.n_obs), "reason": "all zero count matrix"})
            continue
        a = a[:, a.var_names.notna()].copy()
        a.var_names_make_unique()
        a.obs_names_make_unique()
        parts[sample_dir.split("_")[0]] = a
        for f in ("matrix.mtx.gz", "features.tsv.gz", "barcodes.tsv.gz"):
            inputs[str(p / f)] = sha256(p / f)
    return sc.concat(parts, label="sample_id", join="inner"), inputs, skipped


def run_study(study, gene_mapping):
    MITO_RULES.clear()
    adata, inputs, skipped = read_study(study)
    adata.obs["cell_id"] = adata.obs.index
    adata.obs_names = adata.obs["cell_id"].astype(str) + "_" + adata.obs["sample_id"].astype(str)
    adata.var = adata.var.merge(gene_mapping["OFFICIAL_SYMBOL"], left_index=True, right_index=True, how="left")
    adata.var.rename(columns={"OFFICIAL_SYMBOL": "feature_name"}, inplace=True)
    adata.raw = adata.copy()  # raw counts, as in process_QC

    # scrublet as in qc_preprocess (batch key unless a sample has fewer than 30 cells)
    doublet_status = "ok"
    batch_key = None if (adata.obs["sample_id"].value_counts() < 30).any() else "sample_id"
    try:
        sc.pp.scrublet(adata, batch_key=batch_key)
    except Exception as e:  # the pipeline also falls back to all False
        doublet_status = f"scrublet failed: {type(e).__name__}: {str(e)[:100]}"
        adata.obs["predicted_doublet"] = False
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)

    subsets = []
    for sample in adata.obs["sample_id"].unique():
        sub = adata[adata.obs["sample_id"] == sample]
        q = get_qc_metrics(sub, nmads=NMADS)
        MITO_RULES.add(q.uns.get("mito_rule", "unknown"))
        subsets.append(q.obs.copy())
    obs = pd.concat(subsets)
    obs["masked"] = obs[FLAGS].any(axis=1)
    cells = obs[["sample_id", "cell_id"] + FLAGS + ["masked"]].copy()
    cells.insert(0, "study", study)
    cells.to_csv(OUT / f"{study}_cell_flags.tsv.gz", sep="\t", index=False)

    per_sample = cells.groupby(["study", "sample_id"]).agg(
        n_cells=("cell_id", "size"), **{f"n_{f}": (f, "sum") for f in FLAGS}, n_masked=("masked", "sum")
    ).reset_index()
    per_sample["doublet_status"] = doublet_status
    return per_sample, {"study": study, "doublet_status": doublet_status, "skipped_samples": skipped, "inputs_sha256": inputs}


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("studies", nargs="+")
    ap.add_argument("--gemma-dir", default=f"{paths.WORKSPACE}/get_gemma_data.nf/study_names_mouse.txt_author_true_process_samples_true")
    ap.add_argument("--outdir", default=str(Path(__file__).resolve().parent.parent / "results" / "mus_musculus" / "qc_counts"))
    a_ = ap.parse_args()
    MEX, OUT = Path(a_.gemma_dir) / "mex", Path(a_.outdir)
    OUT.mkdir(parents=True, exist_ok=True)
    gene_mapping = pd.read_csv(GENES, sep=None, engine="python", header=0).dropna(subset=["ENSEMBL_ID", "OFFICIAL_SYMBOL"])
    gene_mapping = gene_mapping.drop_duplicates(subset="ENSEMBL_ID").set_index("ENSEMBL_ID")
    for study in a_.studies:
        per_sample, man = run_study(study, gene_mapping)
        per_sample.to_csv(OUT / f"{study}_qc_counts_per_sample.tsv", sep="\t", index=False)
        man.update(generated_at_utc=datetime.now(timezone.utc).isoformat(), nmads=NMADS,
                   qc_utils_path=str(PIPE / "bin/qc_utils.py"), qc_utils_sha256=sha256(PIPE / "bin/qc_utils.py"),
                   mito_rule=MITO_RULES.pop() if len(MITO_RULES) == 1 else sorted(MITO_RULES),
                   gene_mapping_sha256=sha256(GENES),
                   script_sha256=sha256(Path(__file__)))
        (OUT / f"{study}_manifest.json").write_text(json.dumps(man, indent=2))
        tot = per_sample[[c for c in per_sample.columns if c.startswith("n_")]].sum()
        print(study, tot.to_dict(), man["doublet_status"], flush=True)
