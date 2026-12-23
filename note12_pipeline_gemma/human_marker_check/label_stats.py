"""Per-label detection and mean log-normalised expression of every gene in one PsychENCODE cohort,
with the pipeline's leukocyte-merge labels (psychENCODE-reanalysis/results_subclassvascleuk_2026-12-13).

Per sample and label with >= MIN_N nuclei: detection = fraction of nuclei with >0 counts; lognorm = mean
of log1p(counts / total * 1e4) (normalize_total 1e4 + log1p, as the pipeline). Then mean over samples.
Writes <cohort>_detection.tsv.gz and <cohort>_lognorm.tsv.gz (labels x genes) and <cohort>_n.tsv.
Usage: label_stats.py COHORT
"""
import os, sys
import numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp

COH = sys.argv[1]
OUT = os.path.dirname(os.path.abspath(__file__))
PR = "/space/grp/rschwartz/rschwartz/psychENCODE-reanalysis"
paths = pd.read_csv(f"{PR}/results_subclassvascleuk_limma_10cohort_2026-12-13/de_10cohort/cohort_paths.tsv",
                    sep="\t", header=None, index_col=0)
LAB = f"{PR}/results_subclassvascleuk_2026-12-13/gemma_keyed/{COH}/{COH}_subclassvascleuk_cell_type.tsv"
MIN_N = 10

a = ad.read_h5ad(paths.loc[COH, 1])
lab = pd.read_csv(LAB, sep="\t")
key = lambda s, c: s.astype(str) + "|" + c.astype(str)
ct = pd.Series(lab.cell_type.values, index=key(lab.sample_id, lab.cell_id))
okey = key(a.obs.sample_id, a.obs.cell_id)
assert not ct.index.duplicated().any() and not okey.duplicated().any()
lbl = ct.reindex(okey.values).values
print(COH, a.n_obs, "cells;", pd.isna(lbl).sum(), "without a pipeline label (dropped)", flush=True)
sym = a.var.feature_name.astype(str).values
X = sp.csr_matrix(a.X, dtype=np.float32)
tot = np.asarray(X.sum(1)).ravel()
L = X.multiply(1e4 / np.maximum(tot, 1)[:, None]).tocsr(); L.data = np.log1p(L.data)
B = X.copy(); B.data = (B.data > 0).astype(np.float32)
samp = a.obs.sample_id.astype(str).values

det, ln, ns = [], [], []
for s in np.unique(samp):
    m = (samp == s) & pd.notna(lbl)
    cats = pd.Categorical(lbl[m])
    G = sp.csr_matrix((np.ones(m.sum(), np.float32), (cats.codes, np.arange(m.sum()))),
                      shape=(len(cats.categories), m.sum()))
    n = np.asarray(G.sum(1)).ravel()
    keep = n >= MIN_N
    idx = np.where(m)[0]
    d = (G @ B[idx]).toarray()[keep] / n[keep, None]
    l = (G @ L[idx]).toarray()[keep] / n[keep, None]
    labs = cats.categories[keep]
    det.append(pd.DataFrame(d, index=labs, columns=sym)); ln.append(pd.DataFrame(l, index=labs, columns=sym))
    ns.append(pd.Series(n[keep], index=labs, name=s))
D = pd.concat(det).groupby(level=0).mean()
Lm = pd.concat(ln).groupby(level=0).mean()
D = D.T.groupby(level=0).max().T; Lm = Lm.T.groupby(level=0).max().T  # duplicate symbols: keep max
N = pd.concat(ns, axis=1)
D.round(4).to_csv(f"{OUT}/{COH}_detection.tsv.gz", sep="\t", compression="gzip")
Lm.round(4).to_csv(f"{OUT}/{COH}_lognorm.tsv.gz", sep="\t", compression="gzip")
pd.DataFrame({"n_samples": N.notna().sum(1), "n_nuclei": N.sum(1)}).to_csv(f"{OUT}/{COH}_n.tsv", sep="\t")
print(D.shape, flush=True)
