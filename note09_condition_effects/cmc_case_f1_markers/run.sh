#!/usr/bin/env bash
# Regenerate markers, scores, tables, figure and manifest (about ten minutes).
set -euo pipefail
cd "$(dirname "$0")"
PY="/home/rschwartz/anaconda3/envs/scanpyenv/bin/python -I"
{ $PY score.py markers; $PY score.py scores; $PY analyze.py; $PY fig.py; $PY manifest.py; } > run.log 2>&1
