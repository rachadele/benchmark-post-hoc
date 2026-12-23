#!/bin/bash
# Stage 1 (annotation-benchmark/predict, main, unedited) for one query set. Usage: run_3_predict.sh NAME ORGANISM QUERY_GLOB
# Same settings as the runs behind Figure S4 (ref 500, query 100, dataset_id, SCT); reference caches are read, not written.
set -euo pipefail
O=/space/grp/rschwartz/rschwartz/benchmark-post-hoc/note05_unlabeled_qc/unlabeled_plus_unknown; AB=/space/grp/rschwartz/rschwartz/annotation-benchmark
name=$1; org=$2; q=$3
case $org in hs) br=knn-and-ma-et-al;; mm) br=census-map-fixes;; *) echo "ERROR: organism $org"; exit 1;; esac
L=$O/nf/launch/predict_$name; mkdir -p $L; cd $L
: "${UPU_CPUS:?set UPU_CPUS}" "${UPU_MEM:?set UPU_MEM}"
set +e
NXF_ANSI_LOG=false nice -n 10 taskset -c 0-51 nextflow run $AB/predict/main.nf -params-file $AB/predict/params.$org.json --queries_adata "$q" -c $O/local.config \
  --outdir $O/nf/predictions/$name/ref_500 --subsample_ref 500 --subsample_query 100 --ref_split dataset_id \
  --normalization_method SCT --subset_type sample --batch_correct true --git_branch $br --nf_root $O/nf/refroot \
  -work-dir $O/nf/work/predict -profile conda -resume > $O/logs/predict_$name.log 2>&1
e=$?; echo "$name EXIT $e" >> $O/logs/predict.status; exit $e
