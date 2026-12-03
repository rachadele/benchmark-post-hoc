#!/usr/bin/env python3
"""Relabel copy of the unknown_fraction_counts.tsv.gz file list used by extract_unknown.py.

Rows of the three relabelled human studies point at the relabel rescore prediction files
(same sample x reference x size x classifier, cutoff 0); every other row is unchanged.
sha256 is recomputed for swapped rows. Also lists relabel files with no row in the old list.
"""
import sys as _sys, pathlib as _pl; _sys.path.insert(0, str(_pl.Path(__file__).resolve().parents[1] / "lib"))
from bph_paths import NF_RESULTS, WORKSPACE  # noqa: E402  (config/paths.env)
import concurrent.futures as cf, glob, hashlib, os, sys
import pandas as pd
OLD_SRC = (f"{WORKSPACE}/evaluation_summary.nf/combined_orgs/split_taxonomy/"
           "unknown_fraction/unknown_fraction_counts.tsv.gz")
OLD = f"{NF_RESULTS}/knn-and-ma-et-al/2024-07-01/homo_sapiens/100/dataset_id/SCT/gap_false/"
NEW = f"{NF_RESULTS}/relabel-author-markers-2026-11-20/gap_false/"
AFF = {"GSE144136", "GSE174332", "GSE180928.1"}
HERE = os.path.dirname(os.path.abspath(__file__))
def sha(p):
    h = hashlib.sha256(); h.update(open(p, "rb").read()); return h.hexdigest()
d = pd.read_csv(OLD_SRC, sep="\t")
m = (d.organism == "Human") & d.study.str.split().str[0].isin(AFF)
assert d.loc[m, "path"].str.startswith(OLD).all()
d.loc[m, "path"] = d.loc[m, "path"].str.replace(OLD, NEW, regex=False)
miss = [p for p in d.loc[m, "path"] if not os.path.exists(p)]
if miss:
    sys.exit(f"{len(miss)} relabel prediction files missing, e.g. {miss[:3]}")
with cf.ThreadPoolExecutor(16) as ex:
    d.loc[m, "sha256"] = list(ex.map(sha, d.loc[m, "path"]))
# relabel files at cutoff 0 not in the list (would be samples the old list left out)
have = set(d.loc[m, "path"])
extra = [p for s in AFF for p in glob.glob(f"{NEW}ref_*/cutoff_0/*/{s}/*/*/predicted_meta/*.predictions.0.0.tsv.gz") if p not in have]
d.to_csv(f"{HERE}/unknown_fraction_counts_relabel.tsv.gz", sep="\t", index=False)
print("rows", len(d), "swapped", int(m.sum()), "relabel files not in list", len(extra))
for p in extra[:10]: print("  extra", p)
