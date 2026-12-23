#!/bin/bash
# Score-stage test of region-matched scoring. Builds a small stage 1 dir from the completed 2026-12-17 run
# (ref_50, scvi_rf, GSE267545.1 and GSE199460.2; symlinks, read only). The region references reuse the whole cortex
# probabilities under the region names (the test checks which pairs get scored, not F1). Ref counts and ref_region.yaml
# come from regression/refs_sub50. Expected: whole_cortex for all 9 samples; region_cortex for 1699015/1699017;
# region_hippocampus for 1699016/1699018; no region reference for the five GSE199460.2 samples. tmux: region_matched_score_test.
set -euo pipefail
R=/space/grp/rschwartz/rschwartz/benchmark-post-hoc/mouse_20study_update/region_matched_pipeline
AB=/space/grp/rschwartz/rschwartz/annotation-benchmark-region-matched-references
O=/cosmos/data/nextflow-eval-pipeline/results/mus_musculus_l4rspaca_refs_20studies_cap100_2026-12-17/predict/ref_50
T=$R/regression/score_test; P=$T/predictions/ref_50; REFD=$R/regression/refs_sub50/refs
mkdir -p $P $T/launch
for st in GSE267545.1 GSE199460.2; do
  for q in $(ls $O/predictions/scvi_rf/$st/whole_cortex); do
    for ref in whole_cortex whole_cortex_region_cortex whole_cortex_region_hippocampus; do
      d=$P/predictions/scvi_rf/$st/$ref/$q; mkdir -p $d
      ln -sfn $O/predictions/scvi_rf/$st/whole_cortex/$q/$q.obs.relabel.tsv $d/$q.obs.relabel.tsv
      ln -sfn $O/predictions/scvi_rf/$st/whole_cortex/$q/probs.tsv.gz $d/probs.tsv.gz
    done
  done
done
ln -sfn $O/params.yaml $P/params.yaml
G=/space/grp/rschwartz/rschwartz/get_gemma_data.nf
cd $T/launch
nextflow run $AB/score/main.nf -profile conda -resume -ansi-log false -process.executor local -w $T/work \
  --predict_dir $P --ref_dir $REFD --cutoffs 0 --use_gap false --outdir $T/results/ref_50 \
  --relabel_r $R/regression/inputs/census_map_mouse_author_4918778.tsv \
  --sample_meta_dirs $G/study_names_mouse.txt_author_true_process_samples_true/metadata_standardized,$G/mouse_extra_studies_2026-12-17_author_true_process_samples_true/metadata_standardized
echo SCORE_TEST_DONE
