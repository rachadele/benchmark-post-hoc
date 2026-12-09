"""Revert (2026-12-09, Rachel): d_combined = max of available MAD distances (mito only where chrM genes exist).
Recomputes the column in the existing cell_qc.tsv.gz instead of rereading every h5ad."""
import hashlib, json, datetime, pandas as pd
D = "/space/grp/rschwartz/rschwartz/benchmark-post-hoc/unlabeled_cells/rerun_ling_na_2026-12-07/confidence_qc/results/homo_sapiens/cell_qc"
f = f"{D}/cell_qc.tsv.gz"
c = pd.read_csv(f, sep="\t", dtype={"sample_id": str, "cell_id": str})
before = int(c.d_combined.isna().sum())
c["d_combined"] = c[["d_umi", "d_genes", "d_mito", "d_resid"]].max(axis=1)
print(f"d_combined NA before {before}, after {int(c.d_combined.isna().sum())}")
c.to_csv(f, sep="\t", index=False, float_format="%.6g", compression="gzip")
m = json.load(open(f"{D}/manifest.json"))
m["output_sha256"]["cell_qc.tsv.gz"] = hashlib.sha256(open(f, "rb").read()).hexdigest()
m["d_combined_revert"] = {"timestamp": datetime.datetime.now().isoformat(timespec="seconds"),
                          "rule": "max of available distances; NA rule of 2026-12-08 removed", "script": __file__}
json.dump(m, open(f"{D}/manifest.json", "w"), indent=1)
