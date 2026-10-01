#!/usr/bin/env nextflow
// Regenerates every table and figure in this repo, in dependency order.
// Usage: nextflow run main.nf [-profile slurm]
// Inputs (absolute paths inside bin/ scripts): get_gemma_data.nf mouse outdir (mex, author CTAs, sample
// metadata), sc-annotation-pipeline QC masks, qc_counts/ local QC flags, assets/paper_reported_counts.tsv.
// The one-off GSE199460.2 label fix lives in /space/grp/rschwartz/rschwartz/gemma-curation-agents/runs/GemmaCuration-651_GSE199460 and is NOT part of this workflow.
nextflow.enable.dsl = 2

process QC_LABELED_VS_UNLABELED {
    // QC metrics of labeled vs unlabeled cells and unlabeled:labeled ratios (reads raw mex; slowest step)
    publishDir "${params.outdir}/results/gemma_qc/qc_labeled_vs_unlabeled", mode: 'copy', pattern: '*.{tsv,json}'
    publishDir "${params.outdir}/results/gemma_qc/qc_labeled_vs_unlabeled/figures", mode: 'copy', pattern: '*.png'
    output:
    path 'qc_labeled_vs_unlabeled.tsv', emit: qc
    path '*'
    script:
    "${params.python} ${projectDir}/bin/qc_labeled_vs_unlabeled.py --outdir . --figdir ."
}

process SPLIT_COMPOSITION {
    // region, age and condition of each Gemma split's samples, with labeled counts
    publishDir "${params.outdir}/results/gemma_qc/paper_counts", mode: 'copy'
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
    publishDir "${params.outdir}/results/gemma_qc/paper_counts", mode: 'copy'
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
    publishDir "${params.outdir}/results/gemma_qc/unannotated", mode: 'copy', pattern: '*.{tsv,json}'
    publishDir "${params.outdir}/results/gemma_qc/unannotated/figures", mode: 'copy', pattern: '{*.png,predicted}'
    input:
    path qc_counts
    output:
    path '*'
    script:
    "${params.python} ${projectDir}/bin/unannotated_cells.py --outdir . --figdir . --qc-counts ${qc_counts}"
}

process THRESHOLD_SWEEP {
    // question 5: nmads and fixed UMI/gene floors, unannotated caught vs annotated lost
    publishDir "${params.outdir}/results/gemma_qc/threshold_sweep", mode: 'copy', pattern: '*.{tsv,json}'
    publishDir "${params.outdir}/results/gemma_qc/threshold_sweep/figures", mode: 'copy', pattern: '*.png'
    output:
    path '*'
    script:
    "${params.python} ${projectDir}/bin/threshold_sweep.py --outdir . --figdir ."
}

process UNKNOWN_RATE {
    // eval-pipeline cutoff test: share of labeled vs author-unlabeled cells called "unknown", by method and study
    publishDir "${params.outdir}/results/eval_cutoff/unknown_rate", mode: 'copy', pattern: '*.{tsv,json}'
    publishDir "${params.outdir}/results/eval_cutoff/unknown_rate/figures", mode: 'copy', pattern: '*.png'
    output:
    path '*'
    script:
    "${params.python} ${projectDir}/bin/unknown_rate.py --outdir . --figdir . --results ${params.unknown_rate_results}"
}

process CUTOFF_TRADEOFF {
    // macro F1 and unknown rates against the probability cutoff, rebuilt from the mouse cutoff 0 run
    publishDir "${params.outdir}/results/eval_cutoff/cutoff_tradeoff", mode: 'copy', pattern: '*.{tsv,json}'
    publishDir "${params.outdir}/results/eval_cutoff/cutoff_tradeoff/figures", mode: 'copy', pattern: '*.png'
    output:
    path '*'
    script:
    "${params.python} ${projectDir}/bin/cutoff_tradeoff.py --outdir . --figdir . --rebuilt ${params.rebuilt_cutoffs}"
}

process CUTOFF_TRADEOFF_BY_CELLTYPE {
    // the same trade-off per subclass
    publishDir "${params.outdir}/results/eval_cutoff/cutoff_tradeoff_by_celltype", mode: 'copy', pattern: '*.{tsv,json}'
    publishDir "${params.outdir}/results/eval_cutoff/cutoff_tradeoff_by_celltype/figures", mode: 'copy', pattern: '{*.png,per_subclass}'
    output:
    path '*'
    script:
    "${params.python} ${projectDir}/bin/cutoff_tradeoff_by_celltype.py --outdir . --figdir . --rebuilt ${params.rebuilt_cutoffs}"
}

process CUTOFF_PARETO_BY_CELLTYPE {
    // best cutoff per subclass: where unlabeled cells caught minus labeled cells lost peaks
    publishDir "${params.outdir}/results/eval_cutoff/cutoff_pareto_by_celltype", mode: 'copy', pattern: '*.{tsv,json}'
    publishDir "${params.outdir}/results/eval_cutoff/cutoff_pareto_by_celltype/figures", mode: 'copy', pattern: '*.png'
    input:
    path done
    output:
    path '*'
    script:
    "${params.python} ${projectDir}/bin/cutoff_pareto_by_celltype.py --outdir . --figdir . --table ${params.outdir}/results/eval_cutoff/cutoff_tradeoff_by_celltype/cutoff_tradeoff_by_celltype.tsv"
}

workflow {
    qc = QC_LABELED_VS_UNLABELED()
    split = SPLIT_COMPOSITION(qc.qc)
    COMPARE_PAPER_COUNTS(qc.qc, split.split, file(params.paper))
    UNANNOTATED_CELLS(file(params.qc_counts))
    THRESHOLD_SWEEP()
    UNKNOWN_RATE()
    CUTOFF_TRADEOFF()
    CUTOFF_PARETO_BY_CELLTYPE(CUTOFF_TRADEOFF_BY_CELLTYPE().collect())
}
