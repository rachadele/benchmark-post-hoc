#!/usr/bin/env python3
"""Mouse split-taxonomy rerun of reference_coverage.py (mus_musculus_split_taxonomy summary).
Run: python run_cov_split.py --out_dir mouse_split_taxonomy   (writes ranking.tsv, coverage.tsv,
pairwise_vs_whole_cortex.tsv, the figure and manifest.json there; the manifest's data_version string
is the module default and names census_map_fixes, but the inputs it lists are the split-taxonomy files)."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import reference_coverage as rc
rc.ORGS = {"mus_musculus": rc.SUMMARY / "mus_musculus_split_taxonomy/100/dataset_id/SCT/gap_false"}
rc.main()
