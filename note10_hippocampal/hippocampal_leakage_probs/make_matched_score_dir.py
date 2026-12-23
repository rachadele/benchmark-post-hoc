#!/usr/bin/env python3
"""Mirror score_split_allcutoffs without the queries the old mouse summary lacked.

The 2026-10-28 predict rerun has three GSE199460.2 samples (1161378 EAE1, 1161380 EAE2, 1161382 CTL1; endothelial
cells only, macro F1 near 1) that the old census-map-fixes run (mus_musculus_census_map_fixes_treatment_fix) did not
have. They raise the mouse study random-effect SD from 0.556 to 1.28, which would be confounded with the split.
This builds score_split_allcutoffs_matched/: real directories down to each query's label_transfer_metrics/ (ADD_PARAMS
walks with os.walk, which does not follow directory links), symlinked files, params.yaml copied. Nothing is rescored.
"""
import sys as _sys, pathlib as _pl; _sys.path.insert(0, str(_pl.Path(__file__).resolve().parents[2] / "lib"))
from bph_paths import NF_RESULTS  # noqa: E402  (config/paths.env)
import os
import shutil

R = f"{NF_RESULTS}/annotation-benchmark-mm-probs-2026-10-28"
SRC, DST = f"{R}/score_split_allcutoffs", f"{R}/score_split_allcutoffs_matched"
DROP = {"GSE199460.2_1161378_EAE1_CD31", "GSE199460.2_1161380_EAE2_CD31", "GSE199460.2_1161382_CTL1_CD31"}
assert not os.path.exists(DST), f"{DST} exists; not overwriting"
n_q = n_drop = 0
for root, dirs, files in os.walk(SRC):
    rel = os.path.relpath(root, SRC)
    parts = rel.split(os.sep)
    if len(parts) >= 6 and parts[5] in DROP:      # ref_N/cutoff/method/study/ref/query
        dirs[:] = []
        n_drop += len(parts) == 6
        continue
    n_q += len(parts) == 6
    os.makedirs(os.path.join(DST, rel), exist_ok=True)
    for f in files:
        s, d = os.path.join(root, f), os.path.join(DST, rel, f)
        if f == "params.yaml":
            shutil.copy2(s, d)
        else:
            os.symlink(s, d)
print(f"queries kept {n_q}, dropped {n_drop}")
