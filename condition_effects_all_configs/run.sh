#!/usr/bin/env bash
# Regenerate every table and the manifest. Argument: folder for the parquet cache of the inputs.
set -euo pipefail
cd "$(dirname "$0")"
/home/rschwartz/anaconda3/envs/scanpyenv/bin/python -I condition_effects_all_configs.py "$1" > run.log 2>&1
/home/rschwartz/anaconda3/envs/scanpyenv/bin/python -I config_mean_tables.py "$1" >> run.log 2>&1
/home/rschwartz/anaconda3/envs/scanpyenv/bin/python -I fig_condition_effects_all_configs.py >> run.log 2>&1
