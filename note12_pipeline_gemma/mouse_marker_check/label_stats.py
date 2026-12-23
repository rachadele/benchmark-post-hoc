"""Per-label detection and mean log-normalised expression for every gene, in the mouse reference the
pipeline builds and in one mouse query with pipeline predictions (test_mouse_local profile, GSE214244.1).

Reference: whole_cortex.h5ad from GET_CENSUS_ADATA (census 2024-07-01, the two params.mm.json
collections, 500 cells per subclass, seed 42). It carries subclass labels only; class and family come
from the pipeline rename table (subclass -> class/family). Cells are pooled per label (no sample step:
the 500-cell subsample leaves few cells per donor).
Query: GSE214244.1_raw.h5ad (raw counts, Ensembl ids mapped to symbols with assets/gemma_genes.tsv as
the pipeline's read_query does) and the CLASSIFY_SCVI prediction tables. Stats are computed per sample
(labels with >= 10 cells in that sample), then averaged over samples. All cells are used, as in the
pipeline heatmap (no QC filter).
detection = fraction of cells with count > 0; lognorm = mean of log1p(counts / total * 1e4).
Writes {ref,query}_{level}_{detection,lognorm}.tsv.gz and {ref,query}_{level}_n.tsv.
"""
import io, os, subprocess
import numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp

OUT = os.path.dirname(os.path.abspath(__file__))
PIPE = "/space/grp/rschwartz/rschwartz/sc-annotation-pipeline-rachel-dev"
BR = "origin/subclassmerged-default"
W = f"{PIPE}/work/npc_rename_test"
REF = f"{W}/76/ad01b8bfb197976511079a3873776a/refs/whole_cortex.h5ad"
QRY = f"{W}/8f/02ab809d58e12f1c8208382d6a3e57/GSE214244.1_raw.h5ad"
PRED = f"{W}/dc/96fcf7c234b1aef1118cb253b65a17/GSE214244.1_{{}}_cell_type.tsv"
LEVELS = ["subclass", "class", "family"]
MIN_CELLS = 10


def show(path):
    return subprocess.run(["git", "-C", PIPE, "show", f"{BR}:{path}"], capture_output=True, text=True, check=True).stdout


def stats(X, genes, labels, groups=None):
    """X csr counts. Returns detection, lognorm (label x gene) and n per label; per group then mean."""
    tot = np.asarray(X.sum(1)).ravel(); tot[tot == 0] = 1
    L = sp.csr_matrix(X.multiply(1e4 / tot[:, None])); L.data = np.log1p(L.data)
    B = sp.csr_matrix(X > 0).astype(np.float32)
    groups = np.zeros(len(labels), int) if groups is None else np.asarray(groups)
    det, ln, ns = [], [], []
    for g in np.unique(groups):
        for lab in pd.unique(labels[(groups == g) & pd.notna(labels)]):
            m = np.where((groups == g) & (labels == lab))[0]
            if len(m) < MIN_CELLS:
                continue
            det.append(pd.Series(np.asarray(B[m].mean(0)).ravel(), index=genes, name=(g, lab)))
            ln.append(pd.Series(np.asarray(L[m].mean(0)).ravel(), index=genes, name=(g, lab)))
            ns.append(dict(group=g, label=lab, n=len(m)))
    D = pd.DataFrame(det); Lm = pd.DataFrame(ln)
    lab_idx = [k[1] for k in D.index]
    D = D.groupby(lab_idx).mean(); Lm = Lm.groupby(lab_idx).mean()
    n = pd.DataFrame(ns).groupby("label").agg(n_cells=("n", "sum"), n_samples=("group", "size"))
    return D, Lm, n


def save(tag, D, Lm, n):
    D.T.groupby(level=0).max().T.round(4).to_csv(f"{OUT}/{tag}_detection.tsv.gz", sep="\t")
    Lm.T.groupby(level=0).max().T.round(4).to_csv(f"{OUT}/{tag}_lognorm.tsv.gz", sep="\t")
    n.to_csv(f"{OUT}/{tag}_n.tsv", sep="\t")
    print(tag, D.shape, "\n", n.to_string())


ren = pd.read_csv(io.StringIO(show("assets/rename_cells_mus_musculus.tsv")), sep="\t")
sub = ren.dropna(subset=["subclass_cell_type"]).drop_duplicates("subclass_cell_type")
up = {l: pd.Series(sub[f"{l}_cell_type"].values, index=sub.subclass_cell_type.values) for l in LEVELS}

# reference
r = ad.read_h5ad(REF)
X = sp.csr_matrix(r.X)
print("ref max count", X.max(), "integer:", np.allclose(X.data, np.round(X.data)))
rg = r.var.feature_name.astype(str).values
for l in LEVELS:
    labs = r.obs.subclass_cell_type.map(up[l]).astype(object).values
    save(f"ref_{l}", *stats(X, rg, labs))
del r, X

# query
q = ad.read_h5ad(QRY)
gm = pd.read_csv(f"{PIPE}/assets/gemma_genes.tsv", sep="\t").dropna(subset=["ENSEMBL_ID", "OFFICIAL_SYMBOL"])
gm = gm.drop_duplicates("ENSEMBL_ID").set_index("ENSEMBL_ID").OFFICIAL_SYMBOL
sym = gm.reindex(q.var_names).values
keep = pd.notna(sym)
X = sp.csr_matrix(q.X)[:, keep]; qg = sym[keep].astype(str)
print("query max count", X.max(), "genes with symbol", keep.sum(), "of", len(keep))
key = q.obs.sample_id.astype(str) + "|" + q.obs.cell_id.astype(str)
for l in LEVELS:
    p = pd.read_csv(PRED.format(l), sep="\t")
    ct = pd.Series(p.cell_type.values, index=p.sample_id.astype(str) + "|" + p.cell_id.astype(str))
    labs = ct.reindex(key.values).values
    print(l, "query cells without prediction:", pd.isna(labs).sum())
    save(f"query_{l}", *stats(X, qg, labs, q.obs.sample_id.astype(str).values))
