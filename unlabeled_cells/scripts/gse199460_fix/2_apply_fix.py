#!/usr/bin/env python
"""Apply the barcode-matched GEO author labels to the local GSE199460.2 benchmark inputs and rebuild its h5ads.

Run: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python scripts/gse199460_fix/2_apply_fix.py
Local fix only (Gemma itself: PavlidisLab/GemmaCuration#651). Steps, in the get_gemma_data.nf outdir:
  1. back up cell_type_assignments/GSE199460.2.celltypes.tsv, metadata_standardized/GSE199460.2/ and
     h5ad/GSE199460.2/ to get_gemma_data.nf/GSE199460.2_pre_geo_fix_backup_<date>/ (refuses if it exists)
  2. write the CTA from results/gse199460/GSE199460.2.celltypes.from_geo.tsv (scripts/gse199460_fix/1_match_labels.py)
  3. swap disease/BioSource for 1161378 and 1161382, whose control/EAE condition is swapped in Gemma
     (author CTL1 = 1161378 "EAE1_CD31", author EAE1 = 1161382 "CTL1_CD31"). Sample names are left as in Gemma.
  4. remove the old h5ads and rebuild with get_gemma_data.nf/bin/regenerate_h5ads_from_local_cta.sh
  5. check each rebuilt h5ad's cell count equals the CTA's count for that sample
Writes results/gse199460/apply_fix_manifest.json.
"""
import os, glob, json, shutil, hashlib, datetime, subprocess
import pandas as pd
import anndata as ad

GD = "/space/grp/rschwartz/rschwartz/get_gemma_data.nf"
OUTDIR = f"{GD}/study_names_mouse.txt_author_true_process_samples_true"
STUDY = "GSE199460.2"
SWAP = ("1161378", "1161382")  # condition swapped in Gemma
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
NEW_CTA = f"{ROOT}/results/gse199460/{STUDY}.celltypes.from_geo.tsv"
BACKUP = f"{GD}/{STUDY}_pre_geo_fix_backup_{datetime.date.today():%Y%m%d}"

def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()

cta_p = f"{OUTDIR}/cell_type_assignments/{STUDY}.celltypes.tsv"
meta_d = f"{OUTDIR}/metadata_standardized/{STUDY}"
meta_p = f"{meta_d}/{STUDY}_sample_meta_std.tsv"
h5_d = f"{OUTDIR}/h5ad/{STUDY}"

# 1. backup
if os.path.exists(BACKUP):
    raise SystemExit(f"backup dir already exists, not overwriting: {BACKUP}")
os.makedirs(f"{BACKUP}/cell_type_assignments")
shutil.copy2(cta_p, f"{BACKUP}/cell_type_assignments/")
shutil.copytree(meta_d, f"{BACKUP}/metadata_standardized/{STUDY}")
shutil.copytree(h5_d, f"{BACKUP}/h5ad/{STUDY}")
manifest = {"timestamp": datetime.datetime.now().isoformat(timespec="seconds"), "backup": BACKUP,
            "old": {cta_p: sha(cta_p), meta_p: sha(meta_p)}, "new_cta_source": {NEW_CTA: sha(NEW_CTA)}}

# 2. CTA in the existing column layout
new = pd.read_csv(NEW_CTA, sep="\t", dtype=str)
new["cell_type_uri"] = ""
new[["sample_id", "cell_id", "cell_type", "cell_type_uri"]].to_csv(cta_p, sep="\t", index=False)

# 3. swap condition fields between the two swapped samples
meta = pd.read_csv(meta_p, sep="\t", dtype=str)
a, b = (meta["sample_id"] == SWAP[0]), (meta["sample_id"] == SWAP[1])
for col in ["disease", "BioSource"]:
    va, vb = meta.loc[a, col].iloc[0], meta.loc[b, col].iloc[0]
    meta.loc[a, col], meta.loc[b, col] = vb, va
meta.to_csv(meta_p, sep="\t", index=False)

# 4. rebuild
shutil.rmtree(h5_d)
r = subprocess.run(["bash", f"{GD}/bin/regenerate_h5ads_from_local_cta.sh", OUTDIR, STUDY], capture_output=True, text=True)
manifest["regenerate_returncode"] = r.returncode

# 5. verify
expected = new.groupby("sample_id").size()
got = {}
for f in glob.glob(f"{h5_d}/**/*.h5ad", recursive=True):
    x = ad.read_h5ad(f, backed="r")
    sid = str(x.obs["sample_id"].iloc[0])
    got[sid] = {"file": f, "n_obs": int(x.n_obs), "expected": int(expected.get(sid, 0)), "sha256": sha(f),
                "disease": str(x.obs["disease"].iloc[0]) if "disease" in x.obs else None}
manifest["h5ads"] = got
manifest["all_counts_match"] = all(v["n_obs"] == v["expected"] for v in got.values()) and len(got) == len(expected)
manifest["new"] = {cta_p: sha(cta_p), meta_p: sha(meta_p)}
git = lambda *a: subprocess.run(["git", "-C", ROOT, *a], capture_output=True, text=True).stdout.strip()
manifest["git_commit"] = git("rev-parse", "HEAD")
manifest["script_uncommitted_changes"] = bool(git("status", "--porcelain", "--", os.path.abspath(__file__)))
json.dump(manifest, open(f"{ROOT}/results/gse199460/apply_fix_manifest.json", "w"), indent=1)
print(json.dumps({k: (v["n_obs"], v["expected"], v["disease"]) for k, v in got.items()}, indent=1))
print("all_counts_match:", manifest["all_counts_match"], "regenerate rc:", r.returncode)
