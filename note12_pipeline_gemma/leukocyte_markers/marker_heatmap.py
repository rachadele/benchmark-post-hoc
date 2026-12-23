"""Marker heatmap for one PsychENCODE cohort at the leukocyte-merge level, as the pipeline's MultiQC
heatmap computes it (sc-annotation-pipeline-rachel-dev bin/marker_utils.make_celltype_matrices):
normalize_total 1e4 + log1p, mean per label over all its cells (the pipeline pools cells; no per-sample
step), then z-score of each gene across labels. Rows and genes: the subclassmerged human rows of
MARKERS_TSV (pipeline marker-table format). Each label's own genes are outlined.
Writes OUT_PNG and OUT_PNG with .tsv (z-scores).
Usage: marker_heatmap.py COHORT MARKERS_TSV OUT_PNG [TITLE]
"""
import os, sys
import numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt

COH = sys.argv[1]
MK = sys.argv[2]
PNG = sys.argv[3]
TITLE = sys.argv[4] if len(sys.argv) > 4 else "markers"
OUT = os.path.dirname(os.path.abspath(__file__))
PR = "/space/grp/rschwartz/rschwartz/psychENCODE-reanalysis"
paths = pd.read_csv(f"{PR}/results_subclassvascleuk_limma_10cohort_2026-12-13/de_10cohort/cohort_paths.tsv",
                    sep="\t", header=None, index_col=0)
LAB = f"{PR}/results_subclassvascleuk_2026-12-13/gemma_keyed/{COH}/{COH}_subclassvascleuk_cell_type.tsv"

mk = pd.read_csv(MK, sep="\t").query("organism == 'homo_sapiens' and level == 'subclassmerged'")
rows = mk.set_index("cell_type")[["markers", "shortname", "family"]]

a = ad.read_h5ad(paths.loc[COH, 1])
lab = pd.read_csv(LAB, sep="\t")
key = lambda s, c: s.astype(str) + "|" + c.astype(str)
ct = pd.Series(lab.cell_type.values, index=key(lab.sample_id, lab.cell_id))
lbl = ct.reindex(key(a.obs.sample_id, a.obs.cell_id).values).values
labels = [l for l in rows.index if l in set(lbl)]
order = ["Glutamatergic", "GABAergic", "Non-neuron", "Immune"]
labels = sorted(labels, key=lambda l: (order.index(rows.family[l]), rows.shortname[l]))
genes = list(dict.fromkeys(g.strip() for l in labels for g in rows.markers[l].split(",")))
sym = a.var.feature_name.astype(str).values
genes = [g for g in genes if (sym == g).sum() == 1]

X = sp.csr_matrix(a.X)
tot = np.asarray(X.sum(1)).ravel()
idx = [int(np.where(sym == g)[0][0]) for g in genes]
E = np.log1p(X[:, idx].toarray() / tot[:, None] * 1e4)
avg = pd.DataFrame(E, columns=genes).groupby(lbl).mean().loc[labels]
z = ((avg - avg.mean()) / avg.std()).fillna(0)
z.index = [rows.shortname[l] for l in labels]
z.round(4).to_csv(PNG.replace(".png", ".tsv"), sep="\t")

plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "DejaVu Sans"], "font.size": 13})
fig, ax = plt.subplots(figsize=(12, 7.2), dpi=100)
lim = np.ceil(np.abs(z.values).max())
im = ax.imshow(z.values, cmap="RdBu_r", vmin=-lim, vmax=lim, aspect="auto")
ax.set_xticks(range(len(genes)), genes, rotation=90, fontsize=12)
ax.set_yticks(range(len(z)), z.index, fontsize=13)
# outline each label's own marker genes
for r, l in enumerate(labels):
    for g in rows.markers[l].split(","):
        if g.strip() in genes:
            ax.add_patch(plt.Rectangle((genes.index(g.strip()) - 0.5, r - 0.5), 1, 1, fill=False, lw=1.5, ec="black"))
ax.set_xlabel("Marker gene", fontsize=14)
ax.set_ylabel("Pipeline label", fontsize=14)
ax.set_title(f"{COH}: {TITLE}", fontsize=14)
cb = fig.colorbar(im, ax=ax, fraction=0.03, pad=0.02)
cb.set_label("z-score across labels", fontsize=13); cb.ax.tick_params(labelsize=12)
fig.tight_layout()
fig.savefig(PNG, dpi=100)
print(z.round(2).to_string())
