"""GSE144136 (Nagy et al. 2020) author cluster -> benchmark subclass mapping,
with scvi_rf predictions (whole cortex reference, ref_500, cutoff 0).

Per-sample share of each predicted subclass within each author cluster, then the
mean over samples that contain the cluster. Pooled shares are written alongside
and labelled as pooled. Outputs go next to this script.
"""
import sys as _sys, pathlib as _pl; _sys.path.insert(0, str(_pl.Path(__file__).resolve().parents[1] / "lib"))
from bph_paths import NF_RESULTS, WORKSPACE  # noqa: E402  (config/paths.env)
import glob, os, json, hashlib, datetime
import pandas as pd
import anndata as ad

OUT = os.path.dirname(os.path.abspath(__file__))
RELABEL = f"{WORKSPACE}/annotation-benchmark/meta/relabel_homo_sapiens/GSE144136_relabel.tsv"
PRED_DIR = (f"{NF_RESULTS}/knn-and-ma-et-al/2024-07-01/homo_sapiens/100/"
            "dataset_id/SCT/gap_false/ref_500/cutoff_0/scvi_rf/GSE144136/whole_cortex")
LABELS = (f"{WORKSPACE}/evaluation_summary.nf/2024-07-01/homo_sapiens_three_classifier_cmc_only/"
          "100/dataset_id/SCT/gap_false/aggregated_results/files/label_results.tsv.gz")
H5AD_DIR = f"{WORKSPACE}/get_gemma_data.nf/all_homo_sapiens_samples/h5ad/GSE144136"


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


# relabel with file line numbers (header is line 1)
rel = pd.read_csv(RELABEL, sep="\t")
rel["relabel_line"] = rel.index + 2

# deposited counts (all cells in the Gemma h5ads)
h5s = sorted(glob.glob(os.path.join(H5AD_DIR, "*.h5ad")))
dep = []
for p in h5s:
    a = ad.read_h5ad(p, backed="r")
    dep.append(a.obs[["sample_id", "cell_type"]].astype(str))
    a.file.close()
dep = pd.concat(dep)
n_dep = dep.groupby("cell_type").size().rename("n_cells_deposited")
s_dep = dep.groupby("cell_type").sample_id.nunique().rename("n_samples_deposited")

# predictions (benchmark query subsample, 100 cells per sample cap)
pf = sorted(glob.glob(os.path.join(PRED_DIR, "*", "predicted_meta", "*.predictions.0.0.tsv.gz")))
pred = pd.concat([pd.read_csv(p, sep="\t", usecols=["sample_id", "cell_type", "subclass", "predicted_subclass"],
                              dtype=str) for p in pf])
n_bench = pred.groupby("cell_type").size().rename("n_cells_benchmark")

ps = (pred.groupby(["cell_type", "sample_id"]).predicted_subclass.value_counts(normalize=True)
      .rename("share").reset_index())
# fill zeros so the mean over samples counts samples where a class got 0 cells
wide = ps.pivot_table(index=["cell_type", "sample_id"], columns="predicted_subclass", values="share", fill_value=0)
mean_share = wide.groupby("cell_type").mean()
n_samp = wide.groupby("cell_type").size().rename("n_samples_benchmark")
pooled = pred.groupby("cell_type").predicted_subclass.value_counts(normalize=True).unstack(fill_value=0)
long = (mean_share.stack().rename("mean_share_per_sample").to_frame()
        .join(pooled.stack().rename("pooled_share")).reset_index())
long.to_csv(os.path.join(OUT, "prediction_shares_long.tsv"), sep="\t", index=False, float_format="%.4f")

# F1 for this study, whole cortex, scvi_rf, ref 500, cutoff 0, subclass key; mean over samples
lr = pd.read_csv(LABELS, sep="\t", low_memory=False,
                 usecols=["query", "study", "reference", "label", "f1_score", "support", "method", "cutoff",
                          "key", "subsample_ref"])
lr = lr[(lr.study == "GSE144136") & (lr.method == "scvi_rf") & (lr.cutoff == 0) & (lr.key == "subclass")
        & (lr.subsample_ref == 500) & (lr.reference == "whole cortex")]
ndup = len(lr)
lr = lr.drop_duplicates(["query", "label", "f1_score", "support"])
assert not lr.duplicated(["query", "label"]).any(), "conflicting duplicate F1 rows"
f1 = lr.groupby("label").agg(f1_mean_per_sample=("f1_score", "mean"), f1_n_samples=("f1_score", "size"))
f1.to_csv(os.path.join(OUT, "f1_whole_cortex_scvi_rf.tsv"), sep="\t", float_format="%.3f")


def top2(ct, tab):
    if ct not in tab.index:
        return ["", float("nan"), "", float("nan")]
    r = tab.loc[ct].sort_values(ascending=False)
    return [r.index[0], r.iloc[0], r.index[1] if len(r) > 1 else "", r.iloc[1] if len(r) > 1 else float("nan")]


rows = []
for _, r in rel.iterrows():
    ct = r.cell_type
    t = top2(ct, mean_share)
    tp = top2(ct, pooled)
    ms = mean_share.loc[ct, r.subclass] if ct in mean_share.index and r.subclass in mean_share.columns else 0.0
    rows.append(dict(author_label=ct, mapped_subclass=r.subclass,
                     relabel_ref=f"GSE144136_relabel.tsv:{r.relabel_line}",
                     n_cells_deposited=n_dep.get(ct, 0), n_samples_deposited=s_dep.get(ct, 0),
                     n_cells_benchmark=n_bench.get(ct, 0), n_samples_benchmark=n_samp.get(ct, 0),
                     top1=t[0], top1_share=t[1], top2=t[2], top2_share=t[3],
                     share_to_mapped=ms,
                     pooled_top1=tp[0], pooled_top1_share=tp[1], pooled_top2=tp[2], pooled_top2_share=tp[3],
                     f1_mapped_mean_per_sample=f1.f1_mean_per_sample.get(r.subclass, float("nan"))))
tab = pd.DataFrame(rows)
tab.to_csv(os.path.join(OUT, "mapping_table.tsv"), sep="\t", index=False, float_format="%.3f")
print(tab.to_string())
print("label_results rows before/after dedup:", ndup, len(lr))

man_path = os.path.join(OUT, "manifest_mapping.json")
inputs = [RELABEL, LABELS] + pf + h5s
outs = ["mapping_table.tsv", "prediction_shares_long.tsv", "f1_whole_cortex_scvi_rf.tsv"]
json.dump({
    "script": os.path.abspath(__file__), "script_sha256": sha(os.path.abspath(__file__)),
    "data_version": "census 2024-07-01; predictions knn-and-ma-et-al scvi_rf ref_500 cutoff_0 whole_cortex; "
                    "evaluation_summary homo_sapiens_three_classifier_cmc_only; Gemma h5ads all_homo_sapiens_samples",
    "timestamp": datetime.datetime.now().astimezone().isoformat(timespec="seconds"),
    "input_mtimes": {p: datetime.datetime.fromtimestamp(os.path.getmtime(p)).astimezone().isoformat(timespec="seconds")
                     for p in [RELABEL, LABELS]},
    "inputs_sha256": {p: sha(p) for p in inputs},
    "outputs_sha256": {os.path.join(OUT, o): sha(os.path.join(OUT, o)) for o in outs},
}, open(man_path, "w"), indent=1)
