#!/usr/bin/env bash
# Regenerates benchmark-post-hoc outputs; one line per producer.
set -euo pipefail
BPH=$(cd "$(dirname "$0")" && pwd)
PY=/home/rschwartz/anaconda3/envs/scanpyenv/bin/python

# Candidate Figure S5C (best reference per classifier over 2,000 study resamples) and combined S5 A-C
(cd "$BPH/bootstrap_rank_summaries" && PYTHONNOUSERSITE=1 "$PY" fig_bootstrap_best_reference.py)
