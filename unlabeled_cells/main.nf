#!/usr/bin/env nextflow
// Evaluates the classifiers' probability cutoff as a way to flag author-unlabeled cells.
// Inputs: eval-pipeline runs (branch unlabeled-cells-cutoff) that include unlabeled cells at native ratios.
// Usage: nextflow run main.nf [-profile slurm]
nextflow.enable.dsl = 2

process CUTOFF_TRADEOFF {
    // macro F1 and unknown rates against the probability cutoff, rebuilt from the mouse cutoff 0 run
    publishDir "${params.outdir}/results/mus_musculus/cutoff_tradeoff", mode: 'copy', pattern: '*.{tsv,json}'
    publishDir "${params.outdir}/results/mus_musculus/cutoff_tradeoff/figures", mode: 'copy', pattern: '*.png'
    output:
    path '*'
    script:
    "${params.python} ${projectDir}/bin/cutoff_tradeoff.py --outdir . --figdir . --rebuilt ${params.rebuilt_cutoffs}"
}
process CUTOFF_TRADEOFF_BY_CELLTYPE {
    // the same trade-off per subclass
    publishDir "${params.outdir}/results/mus_musculus/cutoff_tradeoff_by_celltype", mode: 'copy', pattern: '*.{tsv,json}'
    publishDir "${params.outdir}/results/mus_musculus/cutoff_tradeoff_by_celltype/figures", mode: 'copy', pattern: '{*.png,per_subclass}'
    output:
    path '*'
    script:
    "${params.python} ${projectDir}/bin/cutoff_tradeoff_by_celltype.py --outdir . --figdir . --rebuilt ${params.rebuilt_cutoffs}"
}
process CONFIDENCE_DISTRIBUTION {
    // confidence of labeled vs author-unlabeled cells: can any cutoff separate them?
    publishDir "${params.outdir}/results/mus_musculus/confidence_distribution", mode: 'copy', pattern: '*.{tsv,json}'
    publishDir "${params.outdir}/results/mus_musculus/confidence_distribution/figures", mode: 'copy', pattern: '*.png'
    output:
    path 'confidence_distribution.tsv', emit: table
    path '*'
    script:
    "${params.python} ${projectDir}/bin/confidence_distribution.py --outdir . --figdir . --results ${params.per_cell_results}"
}
process AUC_VS_QC {
    // does the AUC per study follow the QC difference between unlabeled and labeled cells?
    publishDir "${params.outdir}/results/mus_musculus/auc_vs_qc", mode: 'copy', pattern: '*.{tsv,json}'
    publishDir "${params.outdir}/results/mus_musculus/auc_vs_qc/figures", mode: 'copy', pattern: '*.png'
    input:
    path table  // only the per-study AUC table, so the upstream manifest is not staged and overwritten
    output:
    path '*'
    script:
    "${params.python} ${projectDir}/bin/auc_vs_qc.py --outdir . --figdir . --table ${table} --qc ${params.qc_by_study}"
}
process CONFIDENCE_DISTRIBUTION_HUMAN {
    // the same comparison for the human studies with unlabeled cells, from stage 1 probabilities (no scoring needed)
    publishDir "${params.outdir}/results/homo_sapiens/confidence_distribution", mode: 'copy', pattern: '*.{tsv,json}'
    publishDir "${params.outdir}/results/homo_sapiens/confidence_distribution/figures", mode: 'copy', pattern: '*.png'
    output:
    path 'confidence_distribution.tsv', emit: table
    path '*'
    script:
    "${params.python} ${projectDir}/bin/confidence_distribution.py --outdir . --figdir . --stage1 ${params.human_stage1}"
}
process AUC_VS_QC_HUMAN {
    // the same AUC vs QC comparison for the human studies that have unlabeled cells
    publishDir "${params.outdir}/results/homo_sapiens/auc_vs_qc", mode: 'copy', pattern: '*.{tsv,json}'
    publishDir "${params.outdir}/results/homo_sapiens/auc_vs_qc/figures", mode: 'copy', pattern: '*.png'
    input:
    path table
    output:
    path '*'
    script:
    "${params.python} ${projectDir}/bin/auc_vs_qc.py --outdir . --figdir . --table ${table} --qc ${params.qc_by_study_human}"
}

process CUTOFF_TRADEOFF_HUMAN {
    // the same trade-off for the paper's human query studies, rebuilt from the human cutoff 0 run
    publishDir "${params.outdir}/results/homo_sapiens/cutoff_tradeoff", mode: 'copy', pattern: '*.{tsv,json}'
    publishDir "${params.outdir}/results/homo_sapiens/cutoff_tradeoff/figures", mode: 'copy', pattern: '*.png'
    output:
    path '*'
    script:
    "${params.python} ${projectDir}/bin/cutoff_tradeoff.py --outdir . --figdir . --rebuilt ${params.rebuilt_cutoffs_human}"
}
process UNLABELED_FRACTION_VS_F1 {
    // per-sample labeled-cell F1 at cutoff 0 against the fraction of the sample the authors left unlabeled
    publishDir "${params.outdir}/results/${organism}/unlabeled_fraction_vs_f1", mode: 'copy', pattern: '*.{tsv,json}'
    publishDir "${params.outdir}/results/${organism}/unlabeled_fraction_vs_f1/figures", mode: 'copy', pattern: '*.png'
    input:
    tuple val(organism), val(h5ad), val(rebuilt)
    output:
    path '*'
    script:
    "${params.python} ${projectDir}/bin/unlabeled_fraction_vs_f1.py --organism ${organism} --outdir . --figdir . --h5ad ${h5ad} --rebuilt ${rebuilt}"
}
process UNKNOWN_BY_QC_BIN {
    // unknown rate at threshold 0.5 of labeled vs unlabeled cells within study-wise UMI and % mito bins
    publishDir "${params.outdir}/results/${organism}/unknown_by_qc_bin", mode: 'copy', pattern: '*.{tsv,json}'
    input:
    tuple val(organism), val(results)
    output:
    path '*'
    script:
    "${params.python} ${projectDir}/bin/unknown_by_qc_bin.py --organism ${organism} --outdir . --results ${results}"
}

workflow {
    CUTOFF_TRADEOFF()
    CUTOFF_TRADEOFF_BY_CELLTYPE()
    CUTOFF_TRADEOFF_HUMAN()
    AUC_VS_QC(CONFIDENCE_DISTRIBUTION().table)
    AUC_VS_QC_HUMAN(CONFIDENCE_DISTRIBUTION_HUMAN().table)
    UNLABELED_FRACTION_VS_F1(Channel.of(
        ['mus_musculus', params.h5ad_mouse, params.rebuilt_cutoffs],
        ['homo_sapiens', params.h5ad_human, params.rebuilt_cutoffs_human]))
    UNKNOWN_BY_QC_BIN(Channel.of(['mus_musculus', params.per_cell_results], ['homo_sapiens', params.per_cell_results_human]))
}
