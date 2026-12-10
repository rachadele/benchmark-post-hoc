"""Recompute d_combined in an existing cell_qc.tsv.gz without rereading the h5ads.

Run: PYTHONNOUSERSITE=1 /home/rschwartz/anaconda3/envs/scanpyenv/bin/python bin/recombine_d.py --organism <org>
2026-12-09 (Rachel): d_combined = cutoff-normalized max over the available MAD distances,
max(d_umi / 5, d_genes / 5, d_mito / 20, d_resid / 5); d_mito is NaN (skipped) where the sample has no chrM genes.
d_combined > 1 is the pipeline's MAD mask at defaults. Same rule as bin/cell_qc.py and qc_mask_overlap/bin/mad_sweep.py.
Earlier versions of this script set the raw max (revert of 2026-12-09, before the normalized-max decision).
"""
import argparse, hashlib, json, datetime, os
import numpy as np, pandas as pd
CUT = {"d_umi": 5, "d_genes": 5, "d_mito": 20, "d_resid": 5}
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ap = argparse.ArgumentParser(); ap.add_argument("--organism", required=True); a = ap.parse_args()
D = f"{ROOT}/results/{a.organism}/cell_qc"
f = f"{D}/cell_qc.tsv.gz"
assert not os.path.islink(D), f"{D} is a symlink; replace it with a real copy before writing"
c = pd.read_csv(f, sep="\t", dtype={"sample_id": str, "cell_id": str})
sha_in = hashlib.sha256(open(f, "rb").read()).hexdigest()
was_raw = bool(np.allclose(c[list(CUT)].max(axis=1), c.d_combined, rtol=1e-5, equal_nan=True))
before = int(c.d_combined.isna().sum())
c["d_combined"] = pd.concat([c[k] / v for k, v in CUT.items()], axis=1).max(axis=1)
print(f"{a.organism}: input d_combined was raw max: {was_raw}; NA before {before}, after {int(c.d_combined.isna().sum())}; "
      f"flagged (d_combined > 1): {int((c.d_combined > 1).sum())} of {len(c)}")
c.to_csv(f, sep="\t", index=False, float_format="%.6g", compression="gzip")
m = json.load(open(f"{D}/manifest.json"))
m["output_sha256"]["cell_qc.tsv.gz"] = hashlib.sha256(open(f, "rb").read()).hexdigest()
m["d_combined_normmax"] = {"timestamp": datetime.datetime.now().isoformat(timespec="seconds"), "cutoffs": CUT,
                           "rule": "max over available distances of d / cutoff (Rachel 2026-12-09)", "script": __file__,
                           "input_sha256": sha_in, "input_was_raw_max": was_raw}
json.dump(m, open(f"{D}/manifest.json", "w"), indent=1)
