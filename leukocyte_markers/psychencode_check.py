"""Check the chosen leukocyte markers on one PsychENCODE cohort with PIPELINE labels (leukocyte-merge,
psychENCODE-reanalysis/results_subclassvascleuk_2026-12-13/gemma_keyed/<cohort>), as the MultiQC heatmap sees them.

Per sample, per pipeline label with >= MIN_N nuclei:
  detection = fraction of nuclei with >0 counts
  lognorm   = mean of log1p(counts / total * 1e4) (normalize_total 1e4 + log1p, as qc_utils.py)
Then mean over samples. Also the heatmap's own value: lognorm mean over all cells of a label (pooled,
marker_utils.make_celltype_matrices), reported for reference only.
Pass: the gene is higher in leukocyte than in microglial cell and in every other label (sample means).
Usage: psychencode_check.py [COHORT]   (default MultiomeBrain)
"""
import os, sys
import numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp

COH = sys.argv[1] if len(sys.argv) > 1 else "MultiomeBrain"
OUT = os.path.dirname(os.path.abspath(__file__))
PR = "/space/grp/rschwartz/rschwartz/psychENCODE-reanalysis"
paths = pd.read_csv(f"{PR}/results_subclassvascleuk_limma_10cohort_2026-12-13/de_10cohort/cohort_paths.tsv",
                    sep="\t", header=None, index_col=0)
H5 = paths.loc[COH, 1]
LAB = f"{PR}/results_subclassvascleuk_2026-12-13/gemma_keyed/{COH}/{COH}_subclassvascleuk_cell_type.tsv"
GENES = ["SKAP1", "ITK", "CD163", "MRC1"]
MIN_N = 10

a = ad.read_h5ad(H5)
lab = pd.read_csv(LAB, sep="\t")
key = lambda s, c: s.astype(str) + "|" + c.astype(str)
ct = pd.Series(lab.cell_type.values, index=key(lab.sample_id, lab.cell_id))
obs_key = key(a.obs.sample_id, a.obs.cell_id)
assert not ct.index.duplicated().any() and not obs_key.duplicated().any()
lbl = ct.reindex(obs_key.values).values
print(COH, a.n_obs, "cells;", pd.isna(lbl).sum(), "without a pipeline label (dropped)")
X = sp.csr_matrix(a.X)
tot = np.asarray(X.sum(1)).ravel()
sym = a.var.feature_name.astype(str).values
cols = [np.where(sym == g)[0] for g in GENES]
assert all(len(c) == 1 for c in cols), "gene missing or duplicated"
G = X[:, [c[0] for c in cols]].toarray()
df = pd.DataFrame(G > 0, columns=[f"det_{g}" for g in GENES])
df[[f"ln_{g}" for g in GENES]] = np.log1p(G / tot[:, None] * 1e4)
df["sample"] = a.obs.sample_id.astype(str).values
df["label"] = lbl
df = df.dropna(subset=["label"])

ps = df.groupby(["sample", "label"]).mean()
ps["n"] = df.groupby(["sample", "label"]).size()
ps = ps[ps.n >= MIN_N].reset_index()
ps.round(4).to_csv(f"{OUT}/{COH}_per_sample.tsv", sep="\t", index=False)
lm = ps.groupby("label").agg(**{c: (c, "mean") for c in ps.columns if c[:3] in ("det", "ln_")},
                             n_samples=("sample", "nunique"))
pooled = df.groupby("label")[[f"ln_{g}" for g in GENES]].mean().add_prefix("heatmap_pooled_")
lm = lm.join(pooled)
lm.round(4).to_csv(f"{OUT}/{COH}_by_label.tsv", sep="\t")

rows = []
for g in GENES:
    for m in ("det", "ln"):
        c = f"{m}_{g}"
        oth = lm.drop(index=["leukocyte", "microglial cell"])[c]
        rows.append(dict(gene=g, metric={"det": "detection", "ln": "lognorm_mean"}[m],
                         leukocyte=lm.loc["leukocyte", c], microglia=lm.loc["microglial cell", c],
                         max_other=oth.max(), max_other_label=oth.idxmax(),
                         passes=lm.loc["leukocyte", c] > max(lm.loc["microglial cell", c], oth.max())))
res = pd.DataFrame(rows)
res.round(4).to_csv(f"{OUT}/{COH}_summary.tsv", sep="\t", index=False)
pd.set_option("display.width", 200)
print(lm[["n_samples"]].T.to_string())
print(res.round(3).to_string(index=False))
