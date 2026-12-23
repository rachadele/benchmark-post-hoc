#!/usr/bin/env nextflow
// Regenerates every table and figure in this repo, in dependency order.
// Usage: nextflow run main.nf [--organism mus_musculus|homo_sapiens] [-profile slurm]
// Study sets per organism are in bin/studies.py.
// Inputs (absolute paths inside bin/ scripts): get_gemma_data.nf mouse outdir (mex, author CTAs, sample
// metadata), sc-annotation-pipeline QC masks, qc_counts/ local QC flags, assets/paper_reported_counts.tsv.
// The one-off GSE199460.2 label fix lives in /space/grp/rschwartz/rschwartz/gemma-curation-agents/runs/GemmaCuration-651_GSE199460 and is NOT part of this workflow.
nextflow.enable.dsl = 2

// gemma dir and study set for the organism come from bin/studies.py
def org = ["${params.python}", "${projectDir}/bin/studies.py", params.organism].execute().text.readLines()
gemma_dir = org[0]
studies = org[1].tokenize(' ')

process QC_COUNTS {
    // the sc-annotation pipeline's QC (bin/qc_utils.py: per-sample MAD flags + scrublet) on one study's raw mex folders.
    // storeDir publishes and caches: a study is only recomputed if its outputs are missing from results/<organism>/qc_counts/
    tag "${study}"
    storeDir "${params.outdir}/results/${params.organism}/qc_counts"
    container params.scanpy_container
    input:
    val study
    output:
    path "${study}_cell_flags.tsv.gz", emit: flags
    path "${study}_qc_counts_per_sample.tsv"
    path "${study}_manifest.json"
    script:
    // numba (scanpy/scrublet) needs a writable cache dir inside the container
    """
    export NUMBA_CACHE_DIR=\$PWD/.numba_cache MPLCONFIGDIR=\$PWD/.mpl SC_PIPELINE_DIR=${params.pipeline_dir}
    python ${projectDir}/bin/qc_counts_local.py ${study} --gemma-dir ${gemma_dir} --outdir .
    """
}

process QC_LABELED_VS_UNLABELED {
    // QC metrics of labeled vs unlabeled cells and unlabeled:labeled ratios (reads raw mex; slowest step)
    publishDir "${params.outdir}/results/${params.organism}/qc_labeled_vs_unlabeled", mode: 'copy', pattern: '*.{tsv,json}'
    publishDir "${params.outdir}/results/${params.organism}/qc_labeled_vs_unlabeled/figures", mode: 'copy', pattern: '*.png'
    output:
    path 'qc_labeled_vs_unlabeled.tsv', emit: qc
    path '*'
    script:
    "SC_PIPELINE_DIR=${params.pipeline_dir} ${params.python} ${projectDir}/bin/qc_labeled_vs_unlabeled.py --outdir . --figdir . --organism ${params.organism}"
}

process SPLIT_COMPOSITION {
    // region, age and condition of each Gemma split's samples, with labeled counts
    publishDir "${params.outdir}/results/${params.organism}/paper_counts", mode: 'copy'
    input:
    path qc
    output:
    path 'split_sample_composition.tsv', emit: split
    path '*'
    script:
    "${params.python} ${projectDir}/bin/split_composition.py --outdir . --qc ${qc}"
}

process COMPARE_PAPER_COUNTS {
    // paper-reported final cell counts vs labeled cells on disk
    publishDir "${params.outdir}/results/${params.organism}/paper_counts", mode: 'copy'
    input:
    path qc
    path split
    path paper
    output:
    path '*'
    script:
    "${params.python} ${projectDir}/bin/compare_paper_counts.py --outdir . --qc ${qc} --split ${split} --paper ${paper}"
}

process UNANNOTATED_CELLS {
    // unannotated cells masked vs not, and masked cells' annotation status (masks from QC_COUNTS)
    publishDir "${params.outdir}/results/${params.organism}/unannotated", mode: 'copy', pattern: '*.{tsv,json}'
    publishDir "${params.outdir}/results/${params.organism}/unannotated/figures", mode: 'copy', pattern: '*.png'
    input:
    path flags  // <study>_cell_flags.tsv.gz from QC_COUNTS
    output:
    path '*'
    script:
    "${params.python} ${projectDir}/bin/unannotated_cells.py --outdir . --figdir . --organism ${params.organism} --qc-counts ${params.outdir}/results/${params.organism}/qc_counts"
}

process THRESHOLD_SWEEP {
    // question 5: nmads and fixed UMI/gene floors, unannotated caught vs annotated lost
    publishDir "${params.outdir}/results/${params.organism}/threshold_sweep", mode: 'copy', pattern: '*.{tsv,json}'
    publishDir "${params.outdir}/results/${params.organism}/threshold_sweep/figures", mode: 'copy', pattern: '*.png'
    output:
    path '*'
    script:
    "${params.python} ${projectDir}/bin/threshold_sweep.py --outdir . --figdir . --organism ${params.organism}"
}

process MAD_SWEEP {
    // does per-sample MAD QC (UMI, genes, % mito by Ensembl ID, combined) flag author-unlabeled cells? TPR/FPR by nmads, AUC
    publishDir "${params.outdir}/results/${params.organism}/mad_sweep", mode: 'copy'
    input:
    path flags  // <study>_cell_flags.tsv.gz from QC_COUNTS (full pipeline mask at defaults)
    output:
    path '*'
    script:
    "SC_PIPELINE_DIR=${params.pipeline_dir} ${params.python} ${projectDir}/bin/mad_sweep.py --outdir . --organism ${params.organism} --qc-counts ${params.outdir}/results/${params.organism}/qc_counts"
}

process LABEL_COVERAGE {
    // cheap screen: share of Gemma barcodes with an author label, every study in the organism's Gemma outdir
    publishDir "${params.outdir}/results/${params.organism}/label_coverage", mode: 'copy'
    output:
    path '*'
    script:
    "${params.python} ${projectDir}/bin/label_coverage.py --outdir . --organism ${params.organism}"
}

workflow {
    LABEL_COVERAGE()
    qc = QC_LABELED_VS_UNLABELED()
    if (params.organism == 'mus_musculus') {  // paper counts and split metadata are curated for mouse only
        split = SPLIT_COMPOSITION(qc.qc)
        COMPARE_PAPER_COUNTS(qc.qc, split.split, file(params.paper))
    }
    flags = QC_COUNTS(Channel.fromList(studies)).flags.collect()
    UNANNOTATED_CELLS(flags)
    MAD_SWEEP(flags)
    THRESHOLD_SWEEP()
}
