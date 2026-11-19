#!/usr/bin/env python3
"""Mouse split-taxonomy rerun of absent_type_assignments.py (predictions of
annotation-benchmark-mm-probs-2026-10-28/score_split_allcutoffs, ref_<--ref_size, default 100>, cutoff 0).
Run after run_cov_split.py: python run_absent_split.py --out_dir mouse_split_taxonomy --threads 8"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import absent_type_assignments as a
a.PRED = "/cosmos/data/nextflow-eval-pipeline/results/annotation-benchmark-mm-probs-2026-10-28/score_split_allcutoffs/ref_{ref}/cutoff_0"
a.ORGS = {"mus_musculus": ("mus_musculus_split_taxonomy", "annotation-benchmark-mm-probs-2026-10-28/score_split_allcutoffs",
                           ["SRFACHR1", "SRFACHRSV", "AITAEAOMPMCCT"])}
a.main()
