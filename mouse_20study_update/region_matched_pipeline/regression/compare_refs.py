#!/usr/bin/env python3
"""Compare rebuilt size-50 references with the validated cache: sha256 of each <ref>.obs.tsv and the cell id
(soma_joinid) sets. Usage: compare_refs.py <new refs dir> <validated refs dir> <out tsv>"""
import glob, hashlib, os, sys
import pandas as pd
new, old, out = sys.argv[1:4]
sha = lambda f: hashlib.sha256(open(f, "rb").read()).hexdigest()
rows = []
names = sorted({os.path.basename(f)[:-8] for d in (new, old) for f in glob.glob(f"{d}/*.obs.tsv")})
for r in names:
    a, b = f"{new}/{r}.obs.tsv", f"{old}/{r}.obs.tsv"
    row = dict(reference=r, in_new=os.path.exists(a), in_validated=os.path.exists(b))
    if row["in_new"] and row["in_validated"]:
        x, y = (set(pd.read_csv(f, sep="\t", usecols=["soma_joinid"]).soma_joinid) for f in (a, b))
        row.update(sha256_new=sha(a), sha256_validated=sha(b), obs_sha_identical=sha(a) == sha(b),
                   n_new=len(x), n_validated=len(y), cells_identical=x == y,
                   ref_counts_identical=sha(a.replace(".obs.tsv", ".ref_counts.tsv")) == sha(b.replace(".obs.tsv", ".ref_counts.tsv")))
    rows.append(row)
d = pd.DataFrame(rows); d.to_csv(out, sep="\t", index=False)
print(d.drop(columns=[c for c in d if c.startswith("sha256")]).to_string(index=False))
print("ref_region.yaml identical:", sha(f"{new}/ref_region.yaml") == sha(f"{old}/ref_region.yaml"))
