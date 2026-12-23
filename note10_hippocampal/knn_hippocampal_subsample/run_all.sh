#!/usr/bin/env bash
# Four released-v2.1.2 runs (knn/rf x subsample_ref 100/500) plus a knn n=100 run with pre-2211947 per-census-cell_type subsampling.
# Local mex input (no Gemma), use_gemma/upload_gemma false, fresh launch/work/outdir per run. Run in tmux session knn_hippo_quick.
source "$(dirname "${BASH_SOURCE[0]}")/../../config/load_paths.sh"  # WORKSPACE, NF_RESULTS, ... (config/paths.env)
set -uo pipefail
O=${REPO_ROOT}/note10_hippocampal/knn_hippocampal_subsample
W=${WORKSPACE}/sc-annotation-pipeline-v212
run() { # name pipeline_dir classifier n
  local name=$1 P=$2 clf=$3 n=$4 D=$O/runs/$1
  mkdir -p $D && cd $D
  nextflow -log $D/nextflow.log -c $O/local.config run $P/main.nf -profile test_mouse,singularity \
    --input $O/samplesheet.csv --classifier $clf --subsample_ref $n \
    --use_gemma false --upload_gemma false \
    --author_annotations_path $O/author_cell_annotations \
    --outdir $D/results -work-dir $D/work -with-trace $D/trace.txt > $D/stdout.txt 2>&1
  echo "$name exit $?" >> $O/run_status.txt
}
run knn_n100 $W knn 100 &
run knn_n500 $W knn 500 &
run rf_n100  $W rf 100 &
run rf_n500  $W rf 500 &
run knn_n100_celltype $O/pipeline_celltype_subsample knn 100 &
wait
cd $O && xargs sha256sum < input_files.txt > input_hashes_after.txt
cmp input_hashes_before.txt input_hashes_after.txt && echo "inputs unchanged" >> run_status.txt || echo "INPUTS CHANGED" >> run_status.txt
echo finished > $O/all_done
