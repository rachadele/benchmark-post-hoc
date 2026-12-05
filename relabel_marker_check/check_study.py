"""Author cluster -> benchmark subclass mapping check for one human query study, with marker detection.

Usage: python check_study.py <STUDY>   (e.g. GSE174332, GSE180928.1)

Per author cluster: relabel file:line, mapped subclass, n cells deposited (all Gemma h5ad cells) and in the
benchmark subsample, top two scvi_rf predictions (whole cortex reference, ref_500, cutoff 0; share per sample,
then the mean over samples), mean per-sample F1 of the mapped subclass (label_results.tsv.gz), and for each
marker the detection fraction (>0 counts) and mean log1p(counts per 1e4), per sample (cluster-sample pairs
with >= 3 cells) then the mean over samples. Outputs go to <this dir>/<STUDY>/.
"""
import sys as _sys, pathlib as _pl; _sys.path.insert(0, str(_pl.Path(__file__).resolve().parents[1] / "lib"))
from bph_paths import NF_RESULTS, WORKSPACE  # noqa: E402  (config/paths.env)
import sys, glob, os, json, hashlib, datetime
import numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp

STUDY = sys.argv[1]
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, STUDY)
os.makedirs(OUT, exist_ok=True)
RELABEL = f"{WORKSPACE}/annotation-benchmark/meta/relabel_homo_sapiens/{STUDY}_relabel.tsv"
PRED_DIR = (f"{NF_RESULTS}/knn-and-ma-et-al/2024-07-01/homo_sapiens/100/"
            f"dataset_id/SCT/gap_false/ref_500/cutoff_0/scvi_rf/{STUDY}/whole_cortex")
LABELS = (f"{WORKSPACE}/evaluation_summary.nf/2024-07-01/homo_sapiens_three_classifier_cmc_only/"
          "100/dataset_id/SCT/gap_false/aggregated_results/files/label_results.tsv.gz")
H5AD_DIR = f"{WORKSPACE}/get_gemma_data.nf/all_homo_sapiens_samples/h5ad/{STUDY}"
MARKERS = ["TLE4", "TOX", "PCP4", "HTR2C", "RORB", "CUX2", "RASGRF2", "FEZF2", "POU3F1", "LRATD2", "SYT6",
           "FOXP2", "THEMIS"]
ALIAS = {"LRATD2": ["FAM84B"]}
MIN_CELLS = 3


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def resolve(names):
    names = pd.Index([str(x) for x in names])
    pos = {}
    for m in MARKERS:
        for n in [m] + ALIAS.get(m, []):
            hit = np.where(names == n)[0]
            if len(hit):
                pos[m] = int(hit[0]); break
    return pos


rel = pd.read_csv(RELABEL, sep="\t")
rel["relabel_line"] = rel.index + 2

# deposited cells and markers, per sample
h5s = sorted(glob.glob(os.path.join(H5AD_DIR, "*.h5ad")))
dep, qrows, missing = [], [], set()
for p in h5s:
    a = ad.read_h5ad(p)
    sid = str(a.obs.sample_id.iloc[0])
    ct = a.obs.cell_type.astype(str).values
    dep.append(pd.DataFrame({"sample_id": sid, "cell_type": ct}))
    X = a.X.tocsr() if sp.issparse(a.X) else sp.csr_matrix(a.X)
    tot = np.asarray(X.sum(1)).ravel()
    pos = resolve(a.var.feature_name)
    missing |= set(MARKERS) - set(pos)
    ms = [m for m in MARKERS if m in pos]
    C = X[:, [pos[m] for m in ms]].toarray()
    for cl in np.unique(ct):
        idx = np.where(ct == cl)[0]
        if len(idx) < MIN_CELLS:
            continue
        c, t = C[idx], tot[idx]
        fr = (c > 0).mean(0)
        mu = np.log1p(c / np.where(t > 0, t, 1)[:, None] * 1e4).mean(0)
        for m, fq, u in zip(ms, fr, mu):
            qrows.append(dict(sample_id=sid, cluster=cl, n_cells=len(idx), marker=m, frac_gt0=fq, mean_lognorm=u))
    del a, X
dep = pd.concat(dep)
q = pd.DataFrame(qrows)
q.to_csv(os.path.join(OUT, "markers_per_sample.tsv"), sep="\t", index=False, float_format="%.4f")
qm = (q.groupby(["cluster", "marker"]).agg(n_samples=("sample_id", "nunique"), frac_gt0=("frac_gt0", "mean"),
                                            mean_lognorm=("mean_lognorm", "mean")).reset_index())
qm.to_csv(os.path.join(OUT, "markers_mean_over_samples.tsv"), sep="\t", index=False, float_format="%.4f")

# predictions
pf = sorted(glob.glob(os.path.join(PRED_DIR, "*", "predicted_meta", "*.predictions.0.0.tsv.gz")))
pred = pd.concat([pd.read_csv(p, sep="\t", usecols=["sample_id", "cell_type", "predicted_subclass"], dtype=str)
                  for p in pf])
ps = (pred.groupby(["cell_type", "sample_id"]).predicted_subclass.value_counts(normalize=True)
      .rename("share").reset_index())
wide = ps.pivot_table(index=["cell_type", "sample_id"], columns="predicted_subclass", values="share", fill_value=0)
mean_share = wide.groupby("cell_type").mean()
pooled = pred.groupby("cell_type").predicted_subclass.value_counts(normalize=True).unstack(fill_value=0)
(mean_share.stack().rename("mean_share_per_sample").to_frame().join(pooled.stack().rename("pooled_share"))
 .reset_index().query("mean_share_per_sample > 0 or pooled_share > 0")
 .to_csv(os.path.join(OUT, "prediction_shares_long.tsv"), sep="\t", index=False, float_format="%.4f"))

# F1
lr = pd.read_csv(LABELS, sep="\t", low_memory=False,
                 usecols=["query", "study", "reference", "label", "f1_score", "support", "method", "cutoff", "key",
                          "subsample_ref"])
lr = lr[(lr.study == STUDY) & (lr.method == "scvi_rf") & (lr.cutoff == 0) & (lr.key == "subclass")
        & (lr.subsample_ref == 500) & (lr.reference == "whole cortex")]
lr = lr.drop_duplicates(["query", "label", "f1_score", "support"])
assert not lr.duplicated(["query", "label"]).any(), "conflicting duplicate F1 rows"
f1 = lr.groupby("label").agg(f1_mean_per_sample=("f1_score", "mean"), f1_n_samples=("f1_score", "size"))
f1.to_csv(os.path.join(OUT, "f1_whole_cortex_scvi_rf.tsv"), sep="\t", float_format="%.3f")

det = qm.pivot_table(index="cluster", columns="marker", values="frac_gt0")
rows = []
for _, r in rel.iterrows():
    ct = r.cell_type
    if ct in mean_share.index:
        s = mean_share.loc[ct].sort_values(ascending=False)
        t = [s.index[0], s.iloc[0], s.index[1] if s.iloc[1] > 0 else "", s.iloc[1]]
    else:
        t = ["", np.nan, "", np.nan]
    row = dict(author_label=ct, mapped_subclass=r.subclass, relabel_ref=f"{STUDY}_relabel.tsv:{r.relabel_line}",
               n_cells_deposited=int((dep.cell_type == ct).sum()),
               n_samples_deposited=dep[dep.cell_type == ct].sample_id.nunique(),
               n_cells_benchmark=int((pred.cell_type == ct).sum()),
               n_samples_benchmark=int(wide.loc[ct].shape[0]) if ct in mean_share.index else 0,
               top1=t[0], top1_share=t[1], top2=t[2], top2_share=t[3],
               share_to_mapped=mean_share.loc[ct].get(r.subclass, 0.0) if ct in mean_share.index else np.nan,
               f1_mapped_mean_per_sample=f1.f1_mean_per_sample.get(r.subclass, np.nan))
    for m in MARKERS:
        row[f"det_{m}"] = det.loc[ct, m] if ct in det.index and m in det.columns else np.nan
    rows.append(row)
tab = pd.DataFrame(rows)
tab.to_csv(os.path.join(OUT, "mapping_table.tsv"), sep="\t", index=False, float_format="%.3f")
pd.set_option("display.width", 250)
print(tab.drop(columns=[c for c in tab if c.startswith("det_")]).to_string())
print(tab[["author_label"] + [c for c in tab if c.startswith("det_")]].round(2).to_string())
print("missing markers:", sorted(missing))

outs = ["mapping_table.tsv", "prediction_shares_long.tsv", "f1_whole_cortex_scvi_rf.tsv", "markers_per_sample.tsv",
        "markers_mean_over_samples.tsv"]
inputs = [RELABEL, LABELS] + pf + h5s
json.dump({
    "study": STUDY, "script": os.path.abspath(__file__), "script_sha256": sha(os.path.abspath(__file__)),
    "data_version": "census 2024-07-01; predictions knn-and-ma-et-al scvi_rf ref_500 cutoff_0 whole_cortex; "
                    "evaluation_summary homo_sapiens_three_classifier_cmc_only; Gemma h5ads all_homo_sapiens_samples",
    "timestamp": datetime.datetime.now().astimezone().isoformat(timespec="seconds"),
    "min_cells_per_sample_cluster": MIN_CELLS, "missing_markers": sorted(missing),
    "input_mtimes": {p: datetime.datetime.fromtimestamp(os.path.getmtime(p)).astimezone().isoformat(timespec="seconds")
                     for p in [RELABEL, LABELS]},
    "inputs_sha256": {p: sha(p) for p in inputs},
    "outputs_sha256": {os.path.join(OUT, o): sha(os.path.join(OUT, o)) for o in outs},
}, open(os.path.join(OUT, "manifest.json"), "w"), indent=1)
