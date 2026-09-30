#!/usr/bin/env nextflow
// Regenerates every table and figure in this repo, in dependency order.
// Usage: nextflow run main.nf [-profile slurm] [--check_gse199460 true]
// Inputs (absolute paths inside bin/ scripts): get_gemma_data.nf mouse outdir (mex, author CTAs, sample
// metadata), sc-annotation-pipeline QC masks, qc_counts/ local QC flags, assets/paper_reported_counts.tsv.
// The one-time GSE199460.2 fix (scripts/gse199460_apply_fix.py) rewrites shared inputs and is NOT part of this.
nextflow.enable.dsl = 2

process QC_LABELED_VS_UNLABELED {
    // QC metrics of labeled vs unlabeled cells and unlabeled:labeled ratios (reads raw mex; slowest step)
    publishDir "${params.outdir}/results/qc_labeled_vs_unlabeled", mode: 'copy', pattern: '*.{tsv,json}'
    publishDir "${params.outdir}/figures", mode: 'copy', pattern: '*.png'
    output:
    path 'qc_labeled_vs_unlabeled.tsv', emit: qc
    path '*'
    script:
    "${params.python} ${projectDir}/bin/qc_labeled_vs_unlabeled.py --outdir . --figdir ."
}

process SPLIT_COMPOSITION {
    // region, age and condition of each Gemma split's samples, with labeled counts
    publishDir "${params.outdir}/results/paper_counts", mode: 'copy'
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
    publishDir "${params.outdir}/results/paper_counts", mode: 'copy'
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
    // questions 1-3: unannotated cells masked vs not, masked cells' annotation status, predicted cell types
    publishDir "${params.outdir}/results/unannotated", mode: 'copy', pattern: '*.{tsv,json}'
    publishDir "${params.outdir}/figures", mode: 'copy', pattern: '{*.png,unannotated_predicted}'
    input:
    path qc_counts
    output:
    path '*'
    script:
    "${params.python} ${projectDir}/bin/unannotated_cells.py --outdir . --figdir . --qc-counts ${qc_counts}"
}

process THRESHOLD_SWEEP {
    // question 5: nmads and fixed UMI/gene floors, unannotated caught vs annotated lost
    publishDir "${params.outdir}/results/threshold_sweep", mode: 'copy', pattern: '*.{tsv,json}'
    publishDir "${params.outdir}/figures", mode: 'copy', pattern: '*.png'
    output:
    path '*'
    script:
    "${params.python} ${projectDir}/bin/threshold_sweep.py --outdir . --figdir ."
}

process GSE199460_MATCH_LABELS {
    // match the GEO author labels to Gemma barcodes by barcode overlap
    publishDir "${params.outdir}/results/gse199460", mode: 'copy'
    input:
    path geo
    output:
    path '*'
    script:
    "${params.python} ${projectDir}/bin/gse199460_match_labels.py --outdir . --geo ${geo}"
}

process GSE199460_TEST_LABEL_MAPPING {
    // every GSE199460.2 label must map through the eval pipeline's relabel + census map at every level
    publishDir "${params.outdir}/results/gse199460", mode: 'copy'
    output:
    path '*'
    script:
    "${params.python} ${projectDir}/bin/gse199460_test_label_mapping.py --outdir ."
}

workflow {
    qc = QC_LABELED_VS_UNLABELED()
    split = SPLIT_COMPOSITION(qc.qc)
    COMPARE_PAPER_COUNTS(qc.qc, split.split, file(params.paper))
    UNANNOTATED_CELLS(file(params.qc_counts))
    THRESHOLD_SWEEP()
    if (params.check_gse199460) {
        GSE199460_MATCH_LABELS(file(params.geo_gse199460))
        GSE199460_TEST_LABEL_MAPPING()
    }
}
