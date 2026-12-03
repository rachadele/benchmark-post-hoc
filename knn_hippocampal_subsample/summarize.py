#!/usr/bin/env python
"""Summarize the knn/rf x subsample_ref runs on GSE124952.
Run: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python summarize.py
Writes summary.tsv (overall), per_sample.tsv, ref_counts.tsv, manifest.json in this folder."""
import sys as _sys, pathlib as _pl; _sys.path.insert(0, str(_pl.Path(__file__).resolve().parents[1] / "lib"))
from bph_paths import WORKSPACE  # noqa: E402  (config/paths.env)
import glob, os, json, hashlib, datetime
import pandas as pd, anndata as ad
from sklearn.metrics import f1_score

O = os.path.dirname(os.path.abspath(__file__))
B = f"{WORKSPACE}/get_gemma_data.nf/study_names_mouse.txt_author_true_process_samples_true"
AUTHOR = f"{B}/cell_type_assignments/GSE124952.celltypes.tsv"
# author label -> pipeline family vocabulary (relabel table annotation-benchmark/meta/relabel_mus_musculus/GSE124952_relabel.tsv,
# then the family column of assets/rename_cells_mus_musculus.tsv)
FAM = {"Excitatory": "glutamatergic neuron", "Inhibitory": "GABAergic interneuron", "Endo": "brain vascular cell",
       "Oligo": "oligodendrocyte", "NF Oligo": "oligodendrocyte", "Astro": "astrocyte",
       "Microglia": "central nervous system macrophage", "OPC": "oligodendrocyte precursor cell"}
HIPPO_CLASS = "hippocampal neuron"
RUNS = {"knn_n100": ("knn", 100, "subclass"), "knn_n500": ("knn", 500, "subclass"),
        "rf_n100": ("rf", 100, "subclass"), "rf_n500": ("rf", 500, "subclass"),
        "knn_n100_celltype": ("knn", 100, "census cell_type")}


def sha(p):
    h = hashlib.sha256(); h.update(open(p, "rb").read()); return h.hexdigest()


author = pd.read_csv(AUTHOR, sep="\t", dtype=str)
author["author_family"] = author.cell_type.map(FAM)
assert author.author_family.notna().all()
fam_labels = sorted(set(FAM.values()))

rows, per_sample, refc, srcs = [], [], [], {AUTHOR: sha(AUTHOR)}
for run, (clf, n, grp) in RUNS.items():
    R = f"{O}/runs/{run}/results"
    lv = {}
    for level in ["subclass", "class", "family"]:
        f = glob.glob(f"{R}/**/GSE124952_{level}_cell_type.tsv", recursive=True)
        assert len(f) == 1, (run, level, f)
        srcs[f[0]] = sha(f[0])
        lv[level] = pd.read_csv(f[0], sep="\t", dtype=str)[["sample_id", "cell_id", "cell_type"]].rename(columns={"cell_type": level})
    d = lv["family"].merge(lv["class"], on=["sample_id", "cell_id"]).merge(lv["subclass"], on=["sample_id", "cell_id"])
    d = d.merge(author, on=["sample_id", "cell_id"], how="inner")
    d["hippo"] = d["class"] == HIPPO_CLASS
    exc = d[d["cell_type"].eq("Excitatory")]
    f1 = f1_score(d.author_family, d.family, labels=fam_labels, average="macro", zero_division=0)
    rows.append(dict(run=run, classifier=clf, subsample_ref=n, subsample_group=grp, n_cells_scored=len(d),
                     n_author_excitatory=len(exc), n_exc_hippocampal=int(exc.hippo.sum()),
                     frac_exc_hippocampal=round(exc.hippo.mean(), 4),
                     frac_exc_pred_glutamatergic=round((exc.family == "glutamatergic neuron").mean(), 4),
                     family_macro_f1=round(f1, 4)))
    g = exc.groupby("sample_id").hippo.agg(["size", "sum", "mean"]).reset_index()
    g.columns = ["sample_id", "n_author_excitatory", "n_hippocampal", "frac_hippocampal"]
    g.insert(0, "run", run); per_sample.append(g)
    rf = glob.glob(f"{R}/**/refs/*.h5ad", recursive=True)
    for f in rf:
        obs = ad.read_h5ad(f, backed="r").obs
        vc = obs["subclass_cell_type"].astype(str).value_counts()
        for k, v in vc.items():
            refc.append(dict(run=run, ref=os.path.basename(f), subclass_cell_type=k, n_cells=int(v),
                             hippocampal=k.endswith("hippocampal neuron") or k == "dentate gyrus neuron"))

rc = pd.DataFrame(refc)
S = pd.DataFrame(rows)
S["ref_hippocampal_cells"] = S.run.map(rc[rc.hippocampal].groupby("run").n_cells.sum())
S["ref_IT_cells"] = S.run.map(rc[rc.subclass_cell_type.str.contains("intratelencephalic")].groupby("run").n_cells.sum())
S["ref_total_cells"] = S.run.map(rc.groupby("run").n_cells.sum())
S.to_csv(f"{O}/summary.tsv", sep="\t", index=False)
pd.concat(per_sample).round(4).to_csv(f"{O}/per_sample.tsv", sep="\t", index=False)
pd.DataFrame(refc).to_csv(f"{O}/ref_counts.tsv", sep="\t", index=False)
json.dump({"generated": datetime.datetime.now().isoformat(timespec="seconds"),
           "data_version": "GSE124952 mex from get_gemma_data.nf (Gemma staging export); census 2024-07-01; pipeline v2.1.2",
           "pipeline_head": open(f"{O}/worktree_head.txt").read().strip(),
           "sources_sha256": srcs}, open(f"{O}/manifest.json", "w"), indent=1)
print(pd.DataFrame(rows).to_string())
