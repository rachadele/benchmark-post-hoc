#!/usr/bin/env bash
# Regenerate every table, the figure and the manifest (about one minute).
set -euo pipefail
cd "$(dirname "$0")"
PY="/home/rschwartz/anaconda3/envs/scanpyenv/bin/python -I"
{ $PY extract.py cells & a=$!; $PY extract.py sample & b=$!; wait $a; wait $b; $PY analyze.py; $PY fig.py; } > run.log 2>&1
