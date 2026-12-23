#!/usr/bin/env python3
"""Reference checks for the region-split run, from the cached <ref>.obs.tsv files (no h5ad read).
Writes per size: label source per reference, subclass counts per reference (old whole cortex beside new),
cell overlap with the previous cache per subclass, and author labels of the source datasets missing from the map.
Usage: validate_refs.py <new cache dataset_id dir> <old cache dataset_id dir> <census map> <author annotation dir> <out_dir>"""
import glob, os, sys
import pandas as pd

new, old, mapf, authdir, out = sys.argv[1:6]
cmap = pd.read_csv(mapf, sep="\t")
src, counts, over = [], [], []
for N in (50, 100, 500):
    for f in sorted(glob.glob(f"{new}/sub_{N}/refs/*.obs.tsv")):
        ref = os.path.basename(f)[:-8]
        d = pd.read_csv(f, sep="\t", low_memory=False)
        src.append(dict(size=N, reference=ref, n_cells=len(d), n_with_author_cell_type=int(d.author_cell_type.notna().sum()),
                        n_without_author_cell_type=int(d.author_cell_type.isna().sum()),
                        n_author_label_not_in_map=int((~d.author_cell_type.isin(cmap.author_cell_type)).sum()),
                        n_subclass_missing=int(d.subclass.isna().sum()),
                        n_subclass_differs_from_map=int((d.author_cell_type.map(cmap.drop_duplicates("author_cell_type").set_index("author_cell_type").subclass) != d.subclass).sum()),
                        n_cellxgene_cell_type_equals_author=int((d.cell_type.astype(str) == d.author_cell_type.astype(str)).sum()),
                        n_subclass=d.subclass.nunique(), tissues=";".join(sorted(d.tissue.unique()))))
        for k, v in d.subclass.value_counts().items():
            counts.append(dict(size=N, reference=ref, subclass=k, n=v))
        fo = f"{old}/sub_{N}/refs/{ref}.obs.tsv"
        if os.path.exists(fo):
            o = pd.read_csv(fo, sep="\t", low_memory=False)
            for k in sorted(set(d.subclass) | set(o.subclass)):
                a, b = set(d.soma_joinid[d.subclass == k]), set(o.soma_joinid[o.subclass == k])
                over.append(dict(size=N, reference=ref, subclass=k, n_new=len(a), n_old=len(b), n_shared=len(a & b),
                                 identical=a == b, capped=len(a) >= N))
            for k, v in o.subclass.value_counts().items():
                counts.append(dict(size=N, reference=ref + " (previous run)", subclass=k, n=v))
pd.DataFrame(src).to_csv(f"{out}/reference_label_source.tsv", sep="\t", index=False)
c = pd.DataFrame(counts)
w = c.pivot_table(index=["size", "subclass"], columns="reference", values="n", fill_value=0).astype(int).reset_index()
w.to_csv(f"{out}/reference_subclass_counts.tsv", sep="\t", index=False)
# types present in whole cortex but absent or small (<10, or below half the cap) in a region reference
fl = []
for N in (50, 100, 500):
    s = w[w["size"] == N]
    if "whole_cortex" not in s: continue
    for r in [x for x in s.columns if "_region_" in x]:
        base = r.split("_region_")[0]
        for _, row in s.iterrows():
            if row[base] > 0 and row[r] < min(10, row[base]):
                fl.append(dict(size=N, reference=r, subclass=row["subclass"], n_region=row[r], n_unsplit=row[base],
                               issue="absent" if row[r] == 0 else "fewer than 10 cells"))
pd.DataFrame(fl).to_csv(f"{out}/reference_absent_or_tiny_types.tsv", sep="\t", index=False)
ov = pd.DataFrame(over); ov.to_csv(f"{out}/reference_draw_overlap_vs_previous.tsv", sep="\t", index=False)
# author labels of the source datasets that the map does not cover (their cells are dropped before subsampling)
cols = pd.read_csv(f"{authdir}/original_celltype_columns.tsv", sep="\t").drop_duplicates("dataset_title").set_index("dataset_title").author_cell_type
used = {os.path.basename(f)[:-8].split("_region_")[0] for f in glob.glob(f"{new}/sub_100/refs/*.obs.tsv")} - {"whole_cortex"}
um = []
for t in sorted(used):
    a = pd.read_csv(f"{authdir}/{t}.obs.tsv", sep="\t", low_memory=False, usecols=[cols[t]])[cols[t]]
    vc = a.value_counts(dropna=False)
    for k, v in vc.items():
        if k not in set(cmap.author_cell_type):
            um.append(dict(dataset=t, author_column=cols[t], author_label=k, n_cells_in_author_file=v))
    print(t, "author column", cols[t], "labels", a.nunique(), "cells", len(a), "missing label", int(a.isna().sum()))
pd.DataFrame(um, columns=["dataset", "author_column", "author_label", "n_cells_in_author_file"]).to_csv(f"{out}/reference_unmapped_author_labels.tsv", sep="\t", index=False)
print(pd.DataFrame(src).drop(columns="tissues").to_string())
print("flags:\n", pd.DataFrame(fl).to_string())
print("unmapped:\n", pd.DataFrame(um).to_string())
if len(ov): print(ov.groupby(["size", "reference", "capped"]).agg(types=("subclass", "size"), identical=("identical", "sum"), shared=("n_shared", "sum"), new=("n_new", "sum")).to_string())
