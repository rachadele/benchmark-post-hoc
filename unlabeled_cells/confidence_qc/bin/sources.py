"""Inputs shared by the confidence_qc scripts: studies, classifier runs and query h5ads per organism.

Configuration (fixed): reference whole_cortex (aggregated), 500 reference cells per type, threshold 0, query subsample 100.
deployed: the benchmark runs behind the manuscript figures (human knn-and-ma-et-al three-classifier run, the run before the
2026-11-20 relabel rescore, which changed labels of three studies but not probabilities; mouse annotation-benchmark run
of 2026-10-28 scored under the split glutamatergic family). Author-labeled cells only.
unlabeled: the Supplementary Note 5 / Figure S4 runs, in which each sample's author-unlabeled cells were added back at their
native ratio (cutoff_eval/README.md). unlabeled_qc/ tables hold labeled and unlabeled cells with their top-class probability.
h5ad: raw counts per query sample. Studies with author-unlabeled cells use the native-ratio h5ads (every cell of the sample),
the rest the benchmark query h5ads (every cell has an author label).
"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2] / "lib"))
import paths  # noqa: E402  path roots: config/paths.env
import glob, os

R = paths.NF_RESULTS
GD = f"{paths.WORKSPACE}/get_gemma_data.nf"
UQ = f"{paths.NF_DATA}/unlabeled_queries"
REF = "whole_cortex"
METHODS = ["scvi_rf", "scvi_knn", "seurat"]
MITO_FILES = [f"{paths.SC_PIPELINE_DIR}/assets/mito_genes_{o}.tsv" for o in ("hs", "mm")]

ORG = {
    "homo_sapiens": {
        # Table S3 query studies
        "studies": ["CMC", "GSE211870", "GSE237718", "Ling-2024", "GSE157827", "GSE180928.1", "GSE144136", "GSE174332", "Mathys-2023"],
        # Figure S4 studies with author-unlabeled cells (Ling-2024 has none; GSE180670 is not a query study)
        "unlabeled_studies": ["GSE157827", "GSE211870", "GSE237718"],
        "deployed": f"{R}/knn-and-ma-et-al/2024-07-01/homo_sapiens/100/dataset_id/SCT/gap_false/ref_500/cutoff_0",
        "unlabeled": f"{R}/human_unlabeled_paper_studies/gap_false/ref_500/cutoff_0",
        "h5ad_native": f"{UQ}/human_ratio_native/h5ad",
        "h5ad_query": f"{GD}/all_homo_sapiens_samples/h5ad",
    },
    "mus_musculus": {
        "studies": ["GSE124952", "GSE181021.2", "GSE185454", "GSE199460.2", "GSE214244.1", "GSE247339.1", "GSE247339.2"],
        "unlabeled_studies": ["GSE124952", "GSE181021.2", "GSE185454", "GSE199460.2", "GSE214244.1", "GSE247339.1", "GSE247339.2"],
        "deployed": f"{R}/annotation-benchmark-mm-probs-2026-10-28/score_split_allcutoffs/ref_500/cutoff_0",
        "unlabeled": f"{R}/census-map-fixes_with_unlabeled_test_split/mus_musculus/ratio_native/ref_500/cutoff_0",
        "h5ad_native": f"{UQ}/mouse_ratio_native/h5ad",
        "h5ad_query": f"{GD}/study_names_mouse.txt_author_true_process_samples_true/h5ad",
    },
}


def pred_files(org, run, method, study):
    """Per-query tables: predicted_meta (deployed; labeled cells) or unlabeled_qc (unlabeled run; labeled + unlabeled)."""
    sub = "predicted_meta/*.predictions.0.0.tsv.gz" if run == "deployed" else "unlabeled_qc/*.unlabeled_cells.0.0.tsv.gz"
    return sorted(glob.glob(f"{ORG[org][run]}/{method}/{study}/{REF}/*/{sub}"))


def h5ad_dir(org, study):
    o = ORG[org]
    return f"{o['h5ad_native']}/{study}" if os.path.isdir(f"{o['h5ad_native']}/{study}") else f"{o['h5ad_query']}/{study}"
