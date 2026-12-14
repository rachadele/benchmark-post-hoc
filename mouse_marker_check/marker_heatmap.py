"""Pipeline-style marker heatmap for the mouse query GSE214244.1 at the subclass level.

Computes what sc-annotation-pipeline bin/marker_utils.make_celltype_matrices writes for MultiQC:
mean RAW count per predicted label over all cells (process_QC passes query.raw, a copy of the
unnormalised, unfiltered query), z-scored per gene across labels; columns are every gene of every
mouse subclass row of MARKERS_TSV (mouse symbols as Xxxx), rows are the labels that have a marker row,
sorted by shortname. Genes are sliced before densifying (same numbers, less memory). Each label's own
genes are outlined; a * marks genes whose only rows match no pipeline label.
Writes OUT_PNG and OUT_PNG with .tsv (z-scores).
Usage: marker_heatmap.py MARKERS_TSV OUT_PNG TITLE
"""
import sys
import numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt

MK, PNG, TITLE = sys.argv[1:4]
PIPE = "/space/grp/rschwartz/rschwartz/sc-annotation-pipeline-rachel-dev"
W = f"{PIPE}/work/npc_rename_test"
QRY = f"{W}/8f/02ab809d58e12f1c8208382d6a3e57/GSE214244.1_raw.h5ad"
PRED = f"{W}/dc/96fcf7c234b1aef1118cb253b65a17/GSE214244.1_subclass_cell_type.tsv"

mk = pd.read_csv(MK, sep="\t").query("organism == 'mus_musculus' and level == 'subclass'").dropna(subset=["markers"])
g2ct = {}
for r in mk.itertuples():
    for g in r.markers.split(","):
        g2ct.setdefault(g.strip().lower().capitalize(), []).append(r.shortname)

q = ad.read_h5ad(QRY)
gm = pd.read_csv(f"{PIPE}/assets/gemma_genes.tsv", sep="\t").dropna(subset=["ENSEMBL_ID", "OFFICIAL_SYMBOL"])
sym = gm.drop_duplicates("ENSEMBL_ID").set_index("ENSEMBL_ID").OFFICIAL_SYMBOL.reindex(q.var_names).astype(object).values
p = pd.read_csv(PRED, sep="\t")
ct = pd.Series(p.cell_type.values, index=p.sample_id.astype(str) + "|" + p.cell_id.astype(str))
lbl = ct.reindex((q.obs.sample_id.astype(str) + "|" + q.obs.cell_id.astype(str)).values).values

genes = [g for g in g2ct if (sym == g).any()]
missing = [g for g in g2ct if g not in genes]
X = sp.csr_matrix(q.X)
cols, names = [], []
for g in genes:  # duplicated symbols stay as separate columns, as in the pipeline
    for i in np.where(sym == g)[0]:
        cols.append(i); names.append(g)
E = pd.DataFrame(X[:, cols].toarray(), columns=names)
avg = E.groupby(lbl).mean()
z = ((avg - avg.mean()) / avg.std()).fillna(0)
lab = {f"{'_'.join(set(v))}: {g}": g for g, v in g2ct.items()}
z.columns = [next(k for k, v in lab.items() if v == g) for g in z.columns]
z = z[sorted(z.columns, key=lambda x: x.split(":")[0])]
sn = mk.drop_duplicates("cell_type").set_index("cell_type").shortname
rows = sorted(set(sn.index) & set(z.index), key=lambda x: sn[x])
z = z.loc[rows]
z.round(4).to_csv(PNG.replace(".png", ".tsv"), sep="\t")
print("genes absent from query:", missing)

own = {sn[r]: set() for r in rows}
labset = set(sn[r] for r in rows)
gcols = [c.split(": ")[1] for c in z.columns]
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "DejaVu Sans"], "font.size": 13})
fig, ax = plt.subplots(figsize=(12, 9.5), dpi=100)
lim = max(2.0, np.ceil(np.abs(z.values).max()))
im = ax.imshow(z.values, cmap="RdBu_r", vmin=-lim, vmax=lim, aspect="auto")
xt = [g + ("*" if not (set(g2ct[g]) & labset) else "") for g in gcols]
ax.set_xticks(range(len(gcols)), xt, rotation=90, fontsize=12)
ax.set_yticks(range(len(rows)), [sn[r] for r in rows], fontsize=12)
for i, r in enumerate(rows):
    for j, g in enumerate(gcols):
        if sn[r] in g2ct[g]:
            ax.add_patch(plt.Rectangle((j - 0.5, i - 0.5), 1, 1, fill=False, lw=1.8, ec="black"))
ax.set_xlabel("Marker gene (outlined: the row label's own marker; *: target label is never a pipeline label)", fontsize=13)
ax.set_ylabel("Predicted subclass label", fontsize=14)
ax.set_title(f"GSE214244.1, subclass: {TITLE}", fontsize=14)
cb = fig.colorbar(im, ax=ax, fraction=0.03, pad=0.02)
cb.set_label("Mean raw count, z-scored across labels", fontsize=13); cb.ax.tick_params(labelsize=12)
fig.tight_layout()
fig.savefig(PNG, dpi=100)
print(z.round(2).to_string())
