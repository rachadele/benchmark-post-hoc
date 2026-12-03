#!/bin/bash
# Human Seurat aggregated (whole_cortex) 500-cell reference was stale (2026-11-06 audit): its .rds (2026-08-24) predates
# the h5ad (2026-09-15) and lacks T Cell, SMC, Macrophage, Erythroid, Myeloid, B Cell (Pericyte 32 vs 500).
# All other cached Seurat references matched their h5ad. Approved by Rachel 2026-11-06.
# Steps: move the stale .rds aside (sha256 kept), predict Seurat x whole_cortex only (annotation-benchmark worktree
# seurat-only-rerun: --skip_scvi --only_refs whole_cortex; references from the knn-and-ma-et-al cache), then score at
# the eight paper cutoffs with the census map the human summary used. Splicing into the old results tree is a separate step.
set -euo pipefail
CODE=/space/grp/rschwartz/rschwartz/annotation-benchmark-seurat-only
O=/cosmos/data/nextflow-eval-pipeline/results/annotation-benchmark-hs-seurat-ref500-2026-11-06
W=/cosmos/data/nextflow-eval-pipeline-work/annotation-benchmark-hs-seurat-ref500-2026-11-06
C=/cosmos/data/nextflow-eval-pipeline/results/cache/refs_seurat/knn-and-ma-et-al/homo_sapiens/2024-07-01/brain/dataset_id/sub_500/SCT/dims_50/feat_2000/batch_true
REFS=/cosmos/data/nextflow-eval-pipeline/results/cache/refs/knn-and-ma-et-al/homo_sapiens/2024-07-01/brain/dataset_id/sub_500/refs
MAP=/space/grp/rschwartz/rschwartz/evaluation_summary.nf/2024-07-01/homo_sapiens_three_classifier_cmc_only/census_map_human.HEAD_852f62e5.tsv
META=/space/grp/rschwartz/rschwartz/annotation-benchmark/meta
L=/space/grp/rschwartz/rschwartz/benchmark-post-hoc/hippocampal_leakage_probs/logs
B=$O/stale_backup
mkdir -p $W/predict $W/score $B
if [ -e "$C/whole_cortex.rds" ] && [ ! -e "$B/.rds_moved" ]; then
  sha256sum "$C/whole_cortex.rds" > "$B/whole_cortex.rds.sha256"; mv "$C/whole_cortex.rds" "$B/"; touch "$B/.rds_moved"
fi
echo "=== hs predict seurat whole_cortex ref_500 $(date -Is) code $(git -C $CODE rev-parse HEAD)"
(cd $W/predict && nextflow -log $L/hs_predict_ref_500.nextflow.log run $CODE/predict/main.nf -profile conda -resume \
   -process.executor slurm -params-file $O/params.predict.json --git_branch knn-and-ma-et-al \
   --skip_scvi true --only_refs whole_cortex --outdir $O/predict/ref_500 \
   --author_annotations_path "$META/author_cell_annotations/2024-07-01" \
   --original_celltype_columns "$META/author_cell_annotations/2024-07-01/original_celltype_columns.tsv") 2>&1 | tee $L/hs_predict_ref_500.log
grep -q "Success     : true" $L/hs_predict_ref_500.log
echo "=== hs score ref_500 $(date -Is)"
(cd $W/score && nextflow -log $L/hs_score_ref_500.nextflow.log run $CODE/score/main.nf -profile conda -resume \
   -process.executor slurm --cutoffs 0,0.05,0.1,0.15,0.2,0.25,0.5,0.75 --use_gap false \
   --predict_dir $O/predict/ref_500 --ref_dir $REFS --relabel_r $MAP --outdir $O/score/ref_500) 2>&1 | tee $L/hs_score_ref_500.log
grep -q "Scoring finished:" $L/hs_score_ref_500.log  # score/main.nf onComplete prints this, not "Success : true"
echo "HS_SEURAT500_DONE $(date -Is)"
