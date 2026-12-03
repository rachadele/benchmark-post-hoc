"""Layer and projection-class marker expression in human references and GSE144136 Ex clusters.

For each marker: fraction of cells with >0 counts and mean of log1p(counts / cell total * 1e4).
Cell totals are over all genes in each file.

(a) References
  - Census 2024-07-01 benchmark references (500 cells per benchmark subclass; eval-references ref_500):
    SEA-AD DLPFC, SEA-AD MTG, whole cortex. Census has no IT layer split, so IT is "L2/3-6 IT". Pooled cells.
  - SEA-AD MTG author release (SEAAD_MTG_RNAseq_final-nuclei.2026-06-22.h5ad, UMIs layer), author
    Subclass column, 500 nuclei sampled per excitatory subclass (seed 42), donors with Cognitive Status "No dementia".
    Pooled cells.
(b) GSE144136 Ex_* author clusters in the Gemma h5ads: per sample (cluster-sample pairs with >= 3 cells),
    then the mean over samples.
"""
import sys as _sys, pathlib as _pl; _sys.path.insert(0, str(_pl.Path(__file__).resolve().parents[1] / "lib"))
from bph_paths import SEAAD_H5AD, WORKSPACE  # noqa: E402  (config/paths.env)
import glob, os, json, hashlib, datetime
import numpy as np, pandas as pd, h5py, anndata as ad, scipy.sparse as sp

OUT = os.path.dirname(os.path.abspath(__file__))
REFDIR = (f"{WORKSPACE}/eval-references/2024-07-01/homo_sapiens/dataset_id/SCT/gap_false/"
          "ref_500/refs/scvi_integrated")
CENSUS_REFS = {
    "SEA-AD DLPFC (Census, ref_500)": "Whole_Taxonomy_-_DLPFC:_Seattle_Alzheimer_s_Disease_Atlas_SEA-AD.h5ad",
    "SEA-AD MTG (Census, ref_500)": "Whole_Taxonomy_-_MTG:_Seattle_Alzheimer_s_Disease_Atlas_SEA-AD.h5ad",
    "whole cortex (Census, ref_500)": "whole_cortex.h5ad",
}
SEAAD = SEAAD_H5AD
Q_DIR = f"{WORKSPACE}/get_gemma_data.nf/all_homo_sapiens_samples/h5ad/GSE144136"

MARKERS = ["TLE4", "TOX", "PCP4", "HTR2C", "RORB", "CUX2", "RASGRF2",  # Nagy layer markers
           "FEZF2", "POU3F1", "LRATD2", "SYT6", "FOXP2",  # non-IT
           "THEMIS"]  # IT (with CUX2, RORB)
ALIAS = {"LRATD2": ["FAM84B"]}
EX_SUB = ["L2/3 IT", "L4 IT", "L5 IT", "L6 IT", "L6 IT Car3", "L5 ET", "L6 CT", "L5/6 NP", "L6b"]
SEED = 42
MIN_CELLS = 3


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def resolve(names):
    """marker -> column position, matching feature names (with aliases)."""
    names = pd.Index([str(x) for x in names])
    pos = {}
    for m in MARKERS:
        for n in [m] + ALIAS.get(m, []):
            hit = np.where(names == n)[0]
            if len(hit):
                pos[m] = int(hit[0]); break
    return pos


def stats(counts, totals, pos):
    """counts: cells x genes (dense, marker columns in `pos` order); returns frac>0 and mean lognorm."""
    ln = np.log1p(counts / totals[:, None] * 1e4)
    return (counts > 0).mean(0), ln.mean(0)


rows = []
# (a1) Census benchmark references
for name, fn in CENSUS_REFS.items():
    a = ad.read_h5ad(os.path.join(REFDIR, fn))
    a = a[a.obs.family == "Glutamatergic"]
    X = a.X.tocsr() if sp.issparse(a.X) else sp.csr_matrix(a.X)
    tot = np.asarray(X.sum(1)).ravel()
    pos = resolve(a.var.feature_name)
    cols = [pos[m] for m in MARKERS if m in pos]
    C = X[:, cols].toarray()
    for sc in sorted(a.obs.subclass.unique()):
        idx = np.where(a.obs.subclass.values == sc)[0]
        fr, mu = stats(C[idx], tot[idx], pos)
        for m, f, u in zip([m for m in MARKERS if m in pos], fr, mu):
            rows.append(dict(reference=name, subclass=sc, n_cells=len(idx), marker=m, frac_gt0=f, mean_lognorm=u))

# (a2) SEA-AD MTG author release
f = h5py.File(SEAAD, "r")
cats = [c.decode() if isinstance(c, bytes) else c for c in f["obs/Subclass/categories"][:]]
codes = f["obs/Subclass/codes"][:]
# "Neurotypical reference" is False for every nucleus in this file, so keep donors with no dementia
cog = [c.decode() for c in f["obs/Cognitive Status/categories"][:]]
neuro = f["obs/Cognitive Status/codes"][:] == cog.index("No dementia")
var_names = [v.decode() for v in f["var/index"][:]]
pos = resolve(var_names)
indptr = f["layers/UMIs/indptr"][:]
rng = np.random.default_rng(SEED)
for sc in EX_SUB:
    cand = np.where((codes == cats.index(sc)) & neuro)[0]
    idx = np.sort(rng.choice(cand, size=min(500, len(cand)), replace=False))
    C = np.zeros((len(idx), len(pos))); tot = np.zeros(len(idx))
    gcols = np.array([pos[m] for m in MARKERS if m in pos])
    for i, r in enumerate(idx):
        s, e = indptr[r], indptr[r + 1]
        d = f["layers/UMIs/data"][s:e]; j = f["layers/UMIs/indices"][s:e]
        tot[i] = d.sum()
        lut = dict(zip(j, d))
        C[i] = [lut.get(g, 0) for g in gcols]
    fr, mu = stats(C, tot, pos)
    for m, fq, u in zip([m for m in MARKERS if m in pos], fr, mu):
        rows.append(dict(reference="SEA-AD MTG (author release, no dementia)", subclass=sc, n_cells=len(idx),
                         marker=m, frac_gt0=fq, mean_lognorm=u))
f.close()
ref = pd.DataFrame(rows)
ref.to_csv(os.path.join(OUT, "markers_reference.tsv"), sep="\t", index=False, float_format="%.4f")

# (b) GSE144136 Ex clusters, per sample then mean
qrows = []
h5s = sorted(glob.glob(os.path.join(Q_DIR, "*.h5ad")))
for p in h5s:
    a = ad.read_h5ad(p)
    X = a.X.tocsr() if sp.issparse(a.X) else sp.csr_matrix(a.X)
    tot = np.asarray(X.sum(1)).ravel()
    pos = resolve(a.var.feature_name)
    ms = [m for m in MARKERS if m in pos]
    C = X[:, [pos[m] for m in ms]].toarray()
    ct = a.obs.cell_type.astype(str).values
    for cl in sorted(set(c for c in ct if c.startswith("Ex_"))):
        idx = np.where(ct == cl)[0]
        if len(idx) < MIN_CELLS:
            continue
        fr, mu = stats(C[idx], tot[idx], pos)
        for m, fq, u in zip(ms, fr, mu):
            qrows.append(dict(sample_id=str(a.obs.sample_id.iloc[0]), cluster=cl, n_cells=len(idx), marker=m,
                              frac_gt0=fq, mean_lognorm=u))
q = pd.DataFrame(qrows)
q.to_csv(os.path.join(OUT, "markers_gse144136_per_sample.tsv"), sep="\t", index=False, float_format="%.4f")
qm = (q.groupby(["cluster", "marker"])
      .agg(n_samples=("sample_id", "nunique"), n_cells=("n_cells", "sum"),
           frac_gt0=("frac_gt0", "mean"), mean_lognorm=("mean_lognorm", "mean")).reset_index())
qm.to_csv(os.path.join(OUT, "markers_gse144136_mean_over_samples.tsv"), sep="\t", index=False, float_format="%.4f")

missing = {"query": [m for m in MARKERS if m not in resolve(ad.read_h5ad(h5s[0], backed="r").var.feature_name)]}
print("missing markers:", missing)
for col in ["frac_gt0", "mean_lognorm"]:
    print(ref.pivot_table(index=["reference", "subclass"], columns="marker", values=col)[MARKERS].round(2).to_string())
    print(qm.pivot_table(index="cluster", columns="marker", values=col)[MARKERS].round(2).to_string())

inputs = [os.path.join(REFDIR, fn) for fn in CENSUS_REFS.values()] + h5s
outs = ["markers_reference.tsv", "markers_gse144136_per_sample.tsv", "markers_gse144136_mean_over_samples.tsv"]
json.dump({
    "script": os.path.abspath(__file__), "script_sha256": sha(os.path.abspath(__file__)),
    "data_version": "census 2024-07-01 (eval-references ref_500 scvi_integrated); SEA-AD MTG final-nuclei release "
                    "2026-06-22; Gemma h5ads all_homo_sapiens_samples",
    "timestamp": datetime.datetime.now().astimezone().isoformat(timespec="seconds"),
    "seed": SEED, "min_cells_per_sample_cluster": MIN_CELLS, "markers": MARKERS, "missing": missing,
    "input_mtimes": {p: datetime.datetime.fromtimestamp(os.path.getmtime(p)).astimezone().isoformat(timespec="seconds")
                     for p in inputs + [SEAAD]},
    "inputs_sha256": {p: sha(p) for p in inputs},
    "inputs_not_hashed": {SEAAD: "33 GB; size %d bytes, identified by release date in file name" % os.path.getsize(SEAAD)},
    "outputs_sha256": {os.path.join(OUT, o): sha(os.path.join(OUT, o)) for o in outs},
}, open(os.path.join(OUT, "manifest_markers.json"), "w"), indent=1)
