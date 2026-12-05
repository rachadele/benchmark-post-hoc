#!/usr/bin/env python3
"""Check that score_split_allcutoffs reproduces score_split at cutoffs 0 and 0.5.

score_split (branch split-glutamatergic-family 2d3ce91) and score_split_allcutoffs (main c7422c6, PR #2 merged)
score the same predict_split dirs with the same census map (sha256 a40d84a7...). Every summary.scores table at
cutoffs 0 and 0.5 should match after sorting rows (floats within 1e-9). Writes check_split_rescore.tsv (one row per size x cutoff).
"""
import sys as _sys, pathlib as _pl; _sys.path.insert(0, str(_pl.Path(__file__).resolve().parents[1] / "lib"))
from bph_paths import NF_RESULTS  # noqa: E402  (config/paths.env)
import glob
import os

import pandas as pd

R = f"{NF_RESULTS}/annotation-benchmark-mm-probs-2026-10-28"
OUT = os.path.dirname(os.path.abspath(__file__))
rows = []
for n in (50, 100, 500):
    for c in ("0", "0.5"):
        pat = f"cutoff_{c}/*/*/*/*/label_transfer_metrics/*summary.scores.tsv.gz"
        a = sorted(glob.glob(f"{R}/score_split/ref_{n}/{pat}"))
        b = sorted(glob.glob(f"{R}/score_split_allcutoffs/ref_{n}/{pat}"))
        rel = lambda fs, d: {os.path.relpath(f, d): f for f in fs}
        ra, rb = rel(a, f"{R}/score_split/ref_{n}"), rel(b, f"{R}/score_split_allcutoffs/ref_{n}")
        diff, maxd = 0, 0.0
        for k in set(ra) & set(rb):
            # row order is not fixed by the scorer, so sort on key and label first
            x, y = (pd.read_csv(f, sep="\t").sort_values(["key", "label"]).reset_index(drop=True)
                    for f in (ra[k], rb[k]))
            if x.shape != y.shape or not x.columns.equals(y.columns):
                diff += 1; maxd = float("inf"); continue
            num = x.select_dtypes("number").columns
            oth = [c for c in x.columns if c not in num]
            d = (x[num] - y[num]).abs().max().max()
            if d > 1e-9 or not x[oth].fillna("").equals(y[oth].fillna("")):
                diff += 1
            maxd = max(maxd, d)
        rows.append(dict(subsample_ref=n, cutoff=c, files_old=len(ra), files_new=len(rb),
                         only_old=len(set(ra) - set(rb)), only_new=len(set(rb) - set(ra)),
                         files_differing=diff, max_abs_diff=maxd))
t = pd.DataFrame(rows)
t.to_csv(f"{OUT}/check_split_rescore.tsv", sep="\t", index=False)
print(t.to_string(index=False))
