#!/bin/bash
# Stage 2 (annotation-benchmark/score, unedited) at cutoffs 0 and 0.25, then the every-cutoff rebuild with validation at 0.25.
# Usage: run_4_score.sh NAME hs|mm
set -uo pipefail
: "${UPU_CPUS:?set UPU_CPUS}" "${UPU_MEM:?set UPU_MEM}"
O=/space/grp/rschwartz/rschwartz/benchmark-post-hoc/note05_unlabeled_qc/unlabeled_plus_unknown; WS=/space/grp/rschwartz/rschwartz; AB=$WS/annotation-benchmark
C=$O/nf/refroot/results/cache/refs; name=$1
case $2 in
 hs) org=homo_sapiens; ref=$C/knn-and-ma-et-al/$org/2024-07-01/brain/dataset_id/sub_500/refs; map=$AB/meta/census_map_human.tsv;;
 mm) org=mus_musculus; ref=$C/census-map-fixes/$org/2024-07-01/brain/dataset_id/sub_500/refs; map=$AB/meta/census_map_mouse_author.tsv;;
 *) echo "ERROR: organism $2"; exit 1;; esac
L=$O/nf/launch/score_$name; mkdir -p $L; cd $L
NXF_ANSI_LOG=false nice -n 10 taskset -c 0-51 nextflow run $AB/score/main.nf --predict_dir $O/nf/predictions/$name/ref_500 --ref_dir $ref --relabel_r $map --organism $org -c $O/local.config \
  --cutoffs 0,0.25 --outdir $O/nf/results/$name/gap_false/ref_500 -work-dir $O/nf/work/score -profile conda -resume > $O/logs/score_$name.log 2>&1
e=$?; echo "$name SCORE_EXIT $e" >> $O/logs/score.status; [ $e = 0 ] || exit $e
R=$O/nf/results/$name/gap_false/ref_500
PYTHONNOUSERSITE=1 /home/rschwartz/anaconda3/envs/scanpyenv/bin/python $WS/nextflow_eval_pipeline/scripts/rebuild_cutoff_metrics.py --run0 $R/cutoff_0 --refs $ref \
  --mapping $map --validate $R/cutoff_0.25 --workers 12 > $O/logs/rebuild_$name.log 2>&1
echo "$name REBUILD_EXIT $?" >> $O/logs/score.status
