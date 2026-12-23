#!/usr/bin/env python
"""Count cells whose author label maps to "unknown", per study and sample, from the author CTA files (read only).
Every benchmark query study is scanned. in_mex = the cell's barcode is in the sample's Gemma matrix; in_h5ad_sample = the
sample has a benchmark query h5ad. NA/empty labels are listed apart (already author-unlabeled in the current analysis)."""
import gzip, sys
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from common import *

rows = []
for org, sts in STUDIES.items():
    src = ORG[org]["src"]
    for s in sts:
        a = read_cta(org, s); a["lab"] = a.cell_type.str.strip()
        unk = unknown_labels(org, s); na = a.lab.isin(["", "NA"]); a["unk"] = a.lab.isin(unk) & ~na; a["na"] = na
        n_all = a.groupby("sample_id").size()
        for sid, g in a[a.unk | a.na].groupby("sample_id"):
            d = sorted((src / "mex" / s).glob(f"{sid}_*")) + sorted(p for p in (src / "mex" / s).glob(sid) if p.is_dir())
            if len(d) != 1: sys.exit(f"ERROR: {s} {sid}: {len(d)} mex folders")
            bc = {l.strip() for l in gzip.open(d[0] / "barcodes.tsv.gz", "rt")}
            h = (src / "h5ad" / s / f"{s}_{d[0].name}.h5ad").exists()
            for (lab, isna), t in g.groupby(["lab", "na"]):
                rows.append(dict(organism=org, study=s, sample_id=sid, author_label=lab or "(empty)",
                                 group="NA_or_empty_already_unlabeled" if isna else "unknown_mapped", n_cells=len(t),
                                 n_in_mex=int(t.cell_id.isin(bc).sum()), n_cta_rows_in_sample=int(n_all[sid]),
                                 n_barcodes_in_sample=len(bc), benchmark_query_h5ad=h))
        print(org, s, len(a), "rows; unknown-mapped labels:", sorted(unk), int(a.unk.sum()), "NA/empty:", int(na.sum()), flush=True)
P = pd.DataFrame(rows); P.to_csv(OUT / "results/counts_per_sample_label.tsv", sep="\t", index=False)
t = P.groupby(["organism", "study", "group"])
S = t.agg(n_cells=("n_cells", "sum"), n_in_mex=("n_in_mex", "sum"), n_samples_with=("sample_id", "nunique"),
          labels=("author_label", lambda x: ",".join(sorted(set(x))))).reset_index()
sm = P.groupby(["organism", "study", "group", "sample_id"]).agg(n=("n_cells", "sum"), tot=("n_cta_rows_in_sample", "first"),
                                                               h=("benchmark_query_h5ad", "first")).reset_index()
sm["frac"] = sm.n / sm.tot
S = S.merge(sm.groupby(["organism", "study", "group"]).agg(median_frac_of_cta_rows=("frac", "median"), max_frac=("frac", "max"),
            n_in_benchmark_samples=("n", lambda x: int(x[sm.loc[x.index, "h"]].sum()))).reset_index())
S.to_csv(OUT / "results/counts.tsv", sep="\t", index=False, float_format="%.4g")
print(S.to_string())
