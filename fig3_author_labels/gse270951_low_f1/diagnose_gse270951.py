"""Diagnose low macro F1 for GSE270951.1 and GSE270951.3 (read-only).

Reads scored predictions (cutoff 0, ref_500) from the 20-study mouse run, the
deployed relabel tables and the Gemma h5ad files. Computes everything per
sample, then averages per study. Writes TSVs and manifest.json next to itself.
"""
import os, glob, gzip, json, hashlib, datetime
import numpy as np, pandas as pd, anndata as ad
from sklearn.metrics import f1_score

OUT = os.path.dirname(os.path.abspath(__file__))
RUN = "/cosmos/data/nextflow-eval-pipeline/results/mus_musculus_l4rspaca_refs_20studies_cap100_2026-12-17"
NOTES = "/space/grp/rschwartz/rschwartz/benchmark-tracking/unattended/runs/mouse_rebuild_refs_and_rerun_20261217T1947"
META = f"{NOTES}/meta_e18b729/meta"
H5AD = "/space/grp/rschwartz/rschwartz/get_gemma_data.nf/mouse_extra_studies_2026-12-17_author_true_process_samples_true/h5ad"
STUDIES = ["GSE270951.1", "GSE270951.3"]
METHODS = ["scvi_knn", "scvi_rf", "seurat"]
KEYS = ["subclass", "class", "family", "global"]
SCORE = f"{RUN}/score_split_allcutoffs/ref_500/cutoff_0"
inputs = []

def rd(p, **kw):
    inputs.append(p); return pd.read_csv(p, sep="\t", low_memory=False, **kw)

def pred_files(study=None, method="*", ref="*"):
    s = study or "*"
    return sorted(glob.glob(f"{SCORE}/{method}/{s}/{ref}/*/predicted_meta/*.predictions.0.0.tsv.gz"))

# (1) truth labels: author label -> subclass/class per sample, unmapped rows
census = rd(f"{META}/census_map_mouse_author.tsv")
rows, unm = [], []
for st in STUDIES:
    rel = rd(f"{META}/relabel_mus_musculus/{st}_relabel.tsv")
    for f in sorted(glob.glob(f"{H5AD}/{st}/*.h5ad")):
        inputs.append(f)
        a = ad.read_h5ad(f, backed="r"); obs = a.obs.copy(); a.file.close()
        sample = str(obs["sample_id"].iloc[0]) if "sample_id" in obs else os.path.basename(f)
        m = obs[["cell_type"]].astype(str).merge(rel, on="cell_type", how="left")
        m = m.merge(census[["subclass", "class", "family"]].drop_duplicates("subclass"), on="subclass", how="left")
        unm.append(dict(study=st, sample=sample, n_cells=len(m),
                        n_author_types=m.cell_type.nunique(),
                        n_unmapped_subclass=int(m.subclass.isna().sum()),
                        n_no_class=int(m["class"].isna().sum())))
        for (ct, sc, cl), n in m.fillna("NA").groupby(["cell_type", "subclass", "class"]).size().items():
            rows.append(dict(study=st, sample=sample, author_cell_type=ct, subclass=sc, cls=cl, n_cells=n))
pd.DataFrame(rows).to_csv(f"{OUT}/t1_author_to_relabel_counts_per_sample_full.tsv", sep="\t", index=False)
pd.DataFrame(unm).to_csv(f"{OUT}/t1_relabel_coverage_per_sample_full.tsv", sep="\t", index=False)

# (2) query compatibility: raw counts? gene ids? (full Gemma h5ad, per sample)
g162 = set(ad.read_h5ad(sorted(glob.glob(f"{H5AD}/GSE162079/*.h5ad"))[0], backed="r").var_names)
comp = []
for st in STUDIES + ["GSE162079"]:  # GSE162079 scored well; used as a comparator
    for f in sorted(glob.glob(f"{H5AD}/{st}/*.h5ad")):
        a = ad.read_h5ad(f)
        X = a.X[:2000]
        X = X.toarray() if hasattr(X, "toarray") else np.asarray(X)
        comp.append(dict(study=st, file=os.path.basename(f), n_cells=a.n_obs, n_genes=a.n_vars,
                         var_example=",".join(map(str, a.var_names[:3])),
                         frac_var_ensembl=float(np.mean(a.var_names.str.startswith("ENSMUSG"))),
                         x_max=float(X.max()), x_all_integer=bool(np.allclose(X, np.round(X))),
                         median_counts=float(np.median(X.sum(1))),
                         has_Snap25=bool("Snap25" in a.var_names), has_Fezf2=bool("Fezf2" in a.var_names),
                         frac_genes_in_GSE162079=float(np.mean(a.var_names.isin(list(g162))))))
comp = pd.DataFrame(comp)
comp.to_csv(f"{OUT}/t2_query_compatibility.tsv", sep="\t", index=False)

# (3) per-sample confusion and macro F1 at cutoff 0, ref_500, all methods and references
conf, f1rows = [], []
for f in pred_files():
    inputs.append(f)
    parts = f[len(SCORE) + 1:].split("/")
    method, study, ref, query = parts[0], parts[1], parts[2], parts[3]
    d = pd.read_csv(f, sep="\t", low_memory=False)
    for k in KEYS:
        t, p = d[k].astype(str), d[f"predicted_{k}"].astype(str)
        labels_union = sorted(set(t) | set(p))
        f1rows.append(dict(method=method, study=study, reference=ref, query=query, key=k, n_cells=len(d),
                           n_true_types=t.nunique(), n_pred_types=p.nunique(),
                           accuracy=float((t == p).mean()),
                           macro_f1_union=f1_score(t, p, labels=labels_union, average="macro", zero_division=0),
                           macro_f1_true_labels_only=f1_score(t, p, labels=sorted(set(t)), average="macro", zero_division=0)))
        if study in STUDIES:
            for (tt, pp), n in pd.crosstab(t, p).stack().items():
                if n: conf.append(dict(method=method, study=study, reference=ref, query=query, key=k, true=tt, predicted=pp, n=n))
f1 = pd.DataFrame(f1rows)
f1.to_csv(f"{OUT}/t3_per_sample_f1_all_studies.tsv", sep="\t", index=False)
conf = pd.DataFrame(conf)
conf.to_csv(f"{OUT}/t3_confusion_per_sample.tsv", sep="\t", index=False)

# per study (mean of samples) for the deployed reference
dep = f1[f1.reference == "whole_cortex"]
st_mean = (dep.groupby(["key", "method", "study"])[["accuracy", "macro_f1_union", "macro_f1_true_labels_only", "n_true_types", "n_pred_types"]]
           .mean().reset_index())
st_mean.to_csv(f"{OUT}/t3_per_study_mean_whole_cortex.tsv", sep="\t", index=False)

# confusion: per sample fraction, then mean over samples within study (whole_cortex)
c = conf[conf.reference == "whole_cortex"].copy()
c["frac_of_true"] = c.n / c.groupby(["method", "query", "key", "true"]).n.transform("sum")
cs = (c.groupby(["key", "method", "study", "true", "predicted"]).frac_of_true.agg(["mean", "size"]).reset_index()
      .rename(columns={"mean": "mean_frac_over_samples", "size": "n_samples_with_pair"}))
cs.sort_values(["key", "method", "study", "true", "mean_frac_over_samples"], ascending=[1, 1, 1, 1, 0]) \
  .to_csv(f"{OUT}/t3_confusion_study_mean_whole_cortex.tsv", sep="\t", index=False)

# comparator: true L5 ET cells called SUB-ProS, per sample then per study, every study
le = []
for f in pred_files():
    parts = f[len(SCORE) + 1:].split("/")
    if parts[2] != "whole_cortex": continue
    d = pd.read_csv(f, sep="\t", usecols=["subclass", "predicted_subclass"])
    d = d[d.subclass == "L5 ET"]
    if len(d):
        le.append(dict(method=parts[0], study=parts[1], query=parts[3], n_true_l5et=len(d),
                       frac_l5et_correct=float((d.predicted_subclass == "L5 ET").mean()),
                       frac_called_sub_pros=float((d.predicted_subclass == "SUB-ProS").mean())))
le = pd.DataFrame(le)
(le.groupby(["method", "study"])[["n_true_l5et", "frac_l5et_correct", "frac_called_sub_pros"]].mean()
   .reset_index().to_csv(f"{OUT}/t3_l5et_to_subpros_per_study.tsv", sep="\t", index=False))

# (4) reference composition (ref_500): L5 ET and SUB-ProS source labels
refc = []
for f in sorted(glob.glob(f"{RUN}/refs_split/sub_500/*.ref_counts.tsv")):
    r = rd(f); r.insert(0, "reference", os.path.basename(f).replace(".ref_counts.tsv", "")); refc.append(r)
pd.concat(refc).to_csv(f"{OUT}/t4_ref500_counts.tsv", sep="\t", index=False)

sha = lambda p: hashlib.sha256(open(p, "rb").read()).hexdigest()
outs = sorted(glob.glob(f"{OUT}/*.tsv")) + [os.path.abspath(__file__)]
json.dump({"created": datetime.datetime.now().isoformat(timespec="seconds"),
           "data_version": "mus_musculus_l4rspaca_refs_20studies_cap100_2026-12-17; census map e18b729; cutoff 0; ref_500",
           "outputs_sha256": {p: sha(p) for p in outs},
           "inputs_sha256": {p: sha(p) for p in sorted(set(inputs)) if p.endswith((".tsv", ".yaml")) or "/h5ad/" in p},
           "n_prediction_files": len(pred_files())},
          open(f"{OUT}/manifest.json", "w"), indent=1)
print("done")
