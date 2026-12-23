#!/usr/bin/env python3
"""Check evaluation_summary.nf aggregate_results.apply_deployed_reference on the score test output, plus synthetic rows:
a region reference scored for the other region (must be dropped) and MOp rows (deployed for cortex only).
Usage: check_deployed_rule.py <evaluation_summary.nf worktree bin> <score test ref_50 dir>"""
import glob, sys
import pandas as pd
sys.path.insert(0, sys.argv[1]); import aggregate_results as A
d = sys.argv[2]
A.REGION_ASSIGNMENT = A.load_region_assignment([f"{d}/sample_region_assignment.tsv"])
df = pd.concat([pd.read_csv(f, sep="\t", dtype=str) for f in glob.glob(f"{d}/cutoff_0/*/*/*/*/label_transfer_metrics/*summary.scores.tsv.gz")])
s = df.drop_duplicates(["query", "reference"])[["query", "study", "reference"]]
bad = s[s.reference == "whole_cortex_region_cortex"].head(1).assign(query=lambda x: x["query"].str.replace("1699015_cortex_HET_mouse5", "1699016_hippocampus_HET_mouse2"))
bad = bad.assign(query=s[s["query"].str.contains("1699016")]["query"].iloc[0])
mop = s[s.reference == "whole_cortex"].assign(reference="An_integrated_transcriptomic_and_epigenomic_atlas_of_mouse_primary_motor_cortex_cell_types")
t = pd.concat([s, bad, mop], ignore_index=True)
out = A.apply_deployed_reference(t)
print(len(t), "rows in,", len(out), "rows out (expect one synthetic mismatched row dropped)")
print(out.assign(reference=out.reference.str[:40], deployed_reference=out.deployed_reference.str[:40])
      .sort_values(["query", "reference"]).to_string(index=False))
assert len(out) == len(t) - 1
assert not ((out["query"].str.contains("1699016")) & (out.reference == "whole_cortex_region_cortex")).any()
assert set(out[out.reference_role == "deployed"].reference.str.contains("MOp|motor") & (out[out.reference_role == "deployed"].sample_region != "cortex")) <= {False}
print("PASS")
