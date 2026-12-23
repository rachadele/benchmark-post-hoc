#!/usr/bin/env bash
# Regenerate every table, the figure and the manifest (under a minute).
set -euo pipefail
cd "$(dirname "$0")"
/home/rschwartz/anaconda3/envs/scanpyenv/bin/python -I units.py > run.log 2>&1
/home/rschwartz/anaconda3/envs/scanpyenv/bin/python -I analyze.py >> run.log 2>&1
if [ -f fig.py ]; then /home/rschwartz/anaconda3/envs/scanpyenv/bin/python -I fig.py >> run.log 2>&1; fi
/home/rschwartz/anaconda3/envs/scanpyenv/bin/python -I manifest.py >> run.log 2>&1
