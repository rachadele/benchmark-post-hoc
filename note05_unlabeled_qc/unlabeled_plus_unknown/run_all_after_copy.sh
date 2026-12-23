#!/bin/bash
# Starts predict and score for each species once its reference copy is complete. Usage: run_all_after_copy.sh mm|hs
set -euo pipefail
O=/space/grp/rschwartz/rschwartz/benchmark-post-hoc/note05_unlabeled_qc/unlabeled_plus_unknown; C=$O/nf/refroot/results/cache
one() { export UPU_CPUS=$3 UPU_MEM="$4"; $O/run_3_predict.sh $1 $2 "$O/nf/queries/$1/h5ad/**h5ad" && $O/run_4_score.sh $1 $2; echo "$1 CHAIN_OK $(date -Is)"; }
alive() { tmux has-session -t upu_copy 2>/dev/null || grep -q COPY_DONE $O/logs/copy_refs.log || { echo "ERROR: copy session died"; exit 1; }; }
if [ "$1" = mm ]; then
  # the copy script creates the human folder only after every mouse file is in place
  until [ -d $C/refs/knn-and-ma-et-al ]; do alive; sleep 20; done
  B=$O/nf/queries/GSE247339.2_baseline/h5ad; mkdir -p $B
  rsync -a /cosmos/data/nextflow-eval-pipeline/unlabeled_queries/mouse_ratio_native/h5ad/GSE247339.2 $B/
  one GSE247339.2 mm 10 "100 GB" & a=$!; one GSE247339.2_baseline mm 10 "100 GB" & b=$!
else
  until grep -q COPY_DONE $O/logs/copy_refs.log; do alive; sleep 20; done
  one GSE144136 hs 22 "200 GB" & a=$!; one GSE180928.1 hs 10 "100 GB" & b=$!
fi
r=0; wait $a || r=1; wait $b || r=1; echo "DRIVER_EXIT $1 $r"; exit $r
