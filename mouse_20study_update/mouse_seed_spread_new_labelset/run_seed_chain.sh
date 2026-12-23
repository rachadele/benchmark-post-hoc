#!/bin/bash
# Seed spread of the NEW label-set mouse reference (WITH L4 RSP-ACA; meta_e18b729, census map sha256 cf9d7ebf...). Copied from
# mouse_seed_spread_20261218T1056/scripts/run_seed_chain.sh; only WF, META, run tags and date changed. Real pipeline: annotation-benchmark worktree, branch
# mouse-extra-studies (4918778, per-type seeded reference subsampling). Per seed k:
#   1. ref build: predict/main.nf --seed k with an empty query glob, so only PREPARE_REFERENCES runs and fills a NEW
#      storeDir cache keyed on --git_branch mouse_refs_new_labelset_seed<k>_2026-12-19;
#   2. predict:   predict/main.nf --seed 42 (as in the old run's params.yaml) on the 7 old studies; the storeDir refs
#      are reused, so only the reference draw differs among seeds (query cells and scVI query seed stay at 42);
#   3. score:     score/main.nf, cutoff 0, use_gap false.
# Seurat predictions are limited to whole_cortex (--only_refs); scVI runs on all four references.
# Resumable: rerun this script. Never overwrites: each seed has its own results, cache and work dirs.
set -euo pipefail
WF=/space/grp/rschwartz/rschwartz/benchmark-tracking/unattended/runs/mouse_seed_spread_new_labelset_20261219T1426
WS=/space/grp/rschwartz/rschwartz
AB=$WS/annotation-benchmark-mouse-extra-studies
META=/space/grp/rschwartz/rschwartz/benchmark-tracking/unattended/runs/mouse_rebuild_refs_and_rerun_20261217T1947/meta_e18b729/meta
MAP=$META/census_map_mouse_author.tsv
Q=$WS/get_gemma_data.nf/study_names_mouse.txt_author_true_process_samples_true/h5ad
L=$WF/logs; mkdir -p $L
[ "$(git -C $AB rev-parse --short HEAD)" = 4918778 ] || { echo "worktree not at 4918778"; exit 1; }
[ -z "$(git -C $AB status --porcelain)" ] || { echo "worktree dirty"; exit 1; }
t() { echo -e "$1\t$2\t$(date -Is)\t$(date +%s)" >> $L/steps.tsv; }

nf_predict() {  # $1 log tag, $2 seed, $3 outdir, $4 query glob, $5 work dir, $6 branch
  (cd $WORK/launch_$1 && nextflow -log $L/$1.nextflow.log run $AB/predict/main.nf \
    -params-file $AB/predict/params.mm.json -profile conda -resume -process.executor slurm -ansi-log false -qs 30 \
    -w $5 --outdir $3 --seed $2 --subsample_ref 500 --subsample_query 100 \
    --ref_split dataset_id --normalization_method SCT --subset_type sample --batch_correct true \
    --git_branch $6 --only_refs whole_cortex --queries_adata "$4" \
    --relabel_q "$META/relabel_mus_musculus/*_relabel.tsv" --relabel_r $MAP \
    --author_annotations_path $WS/annotation-benchmark/meta/author_cell_annotations/2024-07-01 \
    --original_celltype_columns $WS/annotation-benchmark/meta/author_cell_annotations/2024-07-01/original_celltype_columns.tsv) \
    > $L/$1.log 2>&1 || true
  grep -q "Success     : true" $L/$1.log
}

lane() {
  K=$1
  TAG=mus_musculus_new_labelset_seed${K}_ref500_2026-12-19
  NEW=/cosmos/data/nextflow-eval-pipeline/results/$TAG
  WORK=/cosmos/data/nextflow-eval-pipeline-work/$TAG
  BR=mouse_refs_new_labelset_seed${K}_2026-12-19
  CACHE=/cosmos/data/nextflow-eval-pipeline/results/cache/refs/$BR/mus_musculus/2024-07-01/brain/dataset_id
  mkdir -p $NEW $WORK/launch_refbuild_seed$K $WORK/launch_predict_seed$K $WORK/launch_score_seed$K
  if ! grep -q "Success     : true" $L/refbuild_seed$K.log 2>/dev/null; then
    t refbuild_$K start
    nf_predict refbuild_seed$K $K $NEW/ref_build/ref_500 "$WF/no_queries/**h5ad" $WORK/work_refbuild $BR || { echo "REFBUILD_FAILED seed $K"; return 1; }
    t refbuild_$K end
  fi
  [ -e $CACHE/sub_500/refs/whole_cortex.h5ad ] || { echo "no whole_cortex.h5ad in $CACHE/sub_500/refs"; return 1; }
  if ! grep -q "Success     : true" $L/predict_seed$K.log 2>/dev/null; then
    t predict_$K start
    nf_predict predict_seed$K 42 $NEW/predict/ref_500 "$Q/**h5ad" $WORK/work_predict $BR || { echo "PREDICT_FAILED seed $K"; return 1; }
    t predict_$K end
  fi
  if ! grep -q "Scoring finished" $L/score_seed$K.log 2>/dev/null; then
    t score_$K start
    (cd $WORK/launch_score_seed$K && nextflow -log $L/score_seed$K.nextflow.log run $AB/score/main.nf \
      -profile conda -resume -process.executor slurm -ansi-log false -qs 30 -w $WORK/work_score \
      --cutoffs 0 --use_gap false --predict_dir $NEW/predict/ref_500 --ref_dir $CACHE/sub_500/refs \
      --relabel_r $MAP --outdir $NEW/score/ref_500) > $L/score_seed$K.log 2>&1 || true
    grep -q "Scoring finished" $L/score_seed$K.log || { echo "SCORE_FAILED seed $K"; return 1; }
    t score_$K end
  fi
  echo "LANE_OK seed $K $(date -Is)"
}

pids=(); i=0
for K in 1 2 3 4 5; do
  (grep -q "Success     : true" $L/refbuild_seed$K.log 2>/dev/null || sleep $((i*300)); lane $K) > $L/lane_seed$K.log 2>&1 & pids+=($!); i=$((i+1))
done
fail=0; for p in "${pids[@]}"; do wait $p || fail=1; done
[ $fail = 0 ] || { echo "CHAIN_FAILED; see $L/lane_seed*.log"; exit 1; }
echo CHAIN_DONE $(date -Is)
