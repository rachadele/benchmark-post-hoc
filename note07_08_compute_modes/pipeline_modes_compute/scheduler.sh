#!/usr/bin/env bash
# Runs the reference-size jobs with at most MAXH nextflow heads at once (counting the
# GSE214244.1 ref_100 reruns still alive in tmux pmc_GSE214244_1_*). Run in tmux pmc_scheduler.
# Jobs: per-sample ref_100 (uncapped rerun) for 21 study x classifier, then ref 50 and 500 for
# all 7 studies x 3 classifiers x 2 modes. run_one.sh skips any run already launched, so this is rerunnable.
# Launches are staggered by STAGGER s to spread the CELLxGENE Census downloads.
# When an old GSE214244.1 run finishes, its files are moved into ref_100 (study) or ref_100_capped (sample).
source "$(dirname "${BASH_SOURCE[0]}")/../../config/load_paths.sh"  # WORKSPACE, NF_RESULTS, ... (config/paths.env)
set -u
P=${REPO_ROOT}/note07_08_compute_modes/pipeline_modes_compute
MAXH=12; STAGGER=60
declare -A ORG=([GSE124952]=mus_musculus [GSE185454]=mus_musculus [GSE247339.1]=mus_musculus [GSE214244.1]=mus_musculus
                [GSE211870]=homo_sapiens [GSE144136]=homo_sapiens [PTSDBrainomics]=homo_sapiens)
STUDIES="GSE124952 GSE185454 GSE247339.1 GSE211870 GSE144136 PTSDBrainomics GSE214244.1"
JOBS=()
for st in $STUDIES; do for c in rf knn seurat; do JOBS+=("$st $c sample 100"); done; done
for n in 50 500; do for st in $STUDIES; do for c in rf knn seurat; do for m in study sample; do JOBS+=("$st $c $m $n"); done; done; done; done
echo "$(date -Is) ${#JOBS[@]} jobs queued, max $MAXH heads"

finalize_old() {  # move finished GSE214244.1 ref_100 runs into their ref dirs
  for c in rf knn seurat; do for m in study sample; do
    d=$P/runs/GSE214244.1/$c/$m
    [ -f $d/all_done ] || continue
    tmux has-session -t pmc_GSE214244_1_${c}_${m} 2>/dev/null && continue
    [ $m = study ] && dest=ref_100 || dest=ref_100_capped
    mkdir -p $d/$dest
    find $d -mindepth 1 -maxdepth 1 ! -name 'ref_*' -exec mv -t $d/$dest {} +
    echo "$(date -Is) moved GSE214244.1/$c/$m into $dest: $(cat $d/$dest/all_done)"
  done; done
}
active() { echo $(( $(jobs -rp | wc -l) + $(tmux ls 2>/dev/null | grep -c '^pmc_GSE214244_1_') )); }

for j in "${JOBS[@]}"; do
  set -- $j
  while [ $(active) -ge $MAXH ]; do finalize_old; sleep 60; done
  if [ -d $P/runs/$1/$2/$3/ref_$4/.launched ]; then echo "skip $j (launched)"; continue; fi
  echo "$(date -Is) launch $j"
  $P/run_one.sh ${ORG[$1]} $1 $2 $3 $4 &
  sleep $STAGGER
done
while [ $(jobs -rp | wc -l) -gt 0 ] || tmux ls 2>/dev/null | grep -q '^pmc_GSE214244_1_'; do finalize_old; sleep 120; done
finalize_old
echo "$(date -Is) all done"
for f in $P/runs/*/*/*/ref_*/all_done; do echo "$f: $(cat $f)"; done | grep -v ': exit 0' || echo "all exit 0"
