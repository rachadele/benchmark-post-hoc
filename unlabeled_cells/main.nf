#!/usr/bin/env nextflow
// Evaluates the classifiers' probability cutoff as a way to flag author-unlabeled cells.
// Inputs: eval-pipeline runs (branch unlabeled-cells-cutoff) that include unlabeled cells at native ratios.
// Usage: nextflow run main.nf [-profile slurm]
nextflow.enable.dsl = 2

process UNKNOWN_RATE {
    // eval-pipeline cutoff test: share of labeled vs author-unlabeled cells called "unknown", by method and study
    publishDir "${params.outdir}/results/unknown_rate", mode: 'copy', pattern: '*.{tsv,json}'
    publishDir "${params.outdir}/results/unknown_rate/figures", mode: 'copy', pattern: '*.png'
    output:
    path '*'
    script:
    "${params.python} ${projectDir}/bin/unknown_rate.py --outdir . --figdir . --results ${params.unknown_rate_results}"
}
process CUTOFF_TRADEOFF {
    // macro F1 and unknown rates against the probability cutoff, rebuilt from the mouse cutoff 0 run
    publishDir "${params.outdir}/results/cutoff_tradeoff", mode: 'copy', pattern: '*.{tsv,json}'
    publishDir "${params.outdir}/results/cutoff_tradeoff/figures", mode: 'copy', pattern: '*.png'
    output:
    path '*'
    script:
    "${params.python} ${projectDir}/bin/cutoff_tradeoff.py --outdir . --figdir . --rebuilt ${params.rebuilt_cutoffs}"
}
process CUTOFF_TRADEOFF_BY_CELLTYPE {
    // the same trade-off per subclass
    publishDir "${params.outdir}/results/cutoff_tradeoff_by_celltype", mode: 'copy', pattern: '*.{tsv,json}'
    publishDir "${params.outdir}/results/cutoff_tradeoff_by_celltype/figures", mode: 'copy', pattern: '{*.png,per_subclass}'
    output:
    path '*'
    script:
    "${params.python} ${projectDir}/bin/cutoff_tradeoff_by_celltype.py --outdir . --figdir . --rebuilt ${params.rebuilt_cutoffs}"
}
process CONFIDENCE_DISTRIBUTION {
    // confidence of labeled vs author-unlabeled cells: can any cutoff separate them?
    publishDir "${params.outdir}/results/confidence_distribution", mode: 'copy', pattern: '*.{tsv,json}'
    publishDir "${params.outdir}/results/confidence_distribution/figures", mode: 'copy', pattern: '*.png'
    output:
    path '*'
    script:
    "${params.python} ${projectDir}/bin/confidence_distribution.py --outdir . --figdir . --results ${params.unknown_rate_results}"
}

workflow {
    UNKNOWN_RATE()
    CUTOFF_TRADEOFF()
    CUTOFF_TRADEOFF_BY_CELLTYPE()
    CONFIDENCE_DISTRIBUTION()
}
