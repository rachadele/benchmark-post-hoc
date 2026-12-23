#!/usr/bin/env python3
"""Cortical excitatory cells called hippocampal (and the reverse), previous run vs region-split run.
Same definition as the manuscript Supplementary Methods: among author-labeled cortical excitatory cells
(truth family Cortical glutamatergic) the fraction with predicted family Hippocampal glutamatergic, and among
author-labeled hippocampal excitatory cells the fraction predicted Cortical glutamatergic. Counted per sample
from score predicted_meta, then averaged per study and over studies. Cortex direction uses samples assigned to
cortex, the reverse uses samples assigned to hippocampus (validation/sample_region_assignment.tsv).
Also writes truth by predicted subclass counts per study.
Usage: hippocampal_confusion.py <old score dir> <new score dir> <census map> <out_dir>"""
import os, sys
import pandas as pd

old, new, mapf, out = sys.argv[1:5]
CTX, HIP = "Cortical glutamatergic", "Hippocampal glutamatergic"
A = pd.read_csv(f"{out}/validation/sample_region_assignment.tsv", sep="\t", dtype=str)
A = A[A.query_region.isin(["cortex", "hippocampus"])]
# authors who labeled coarsely carry a class, family or global name in the subclass column, so all four map levels are valid
subs = set(pd.read_csv(mapf, sep="\t")[["subclass", "class", "family", "global"]].values.ravel())
rows, conf, missing, bad = [], [], [], set()
for N in (100, 500):
    for cut, tag in ((0, "0.0"), (0.5, "0.5")):
        for m in ("scvi_rf", "scvi_knn", "seurat"):
            for _, s in A.iterrows():
                q = s["query"]
                for branch, root, ref in (("old_unsplit", old, "whole_cortex"), ("new_unsplit", new, "whole_cortex"),
                                       ("new_region_matched", new, f"whole_cortex_region_{s.query_region}")):
                    f = f"{root}/ref_{N}/cutoff_{cut}/{m}/{s.study}/{ref}/{q}/predicted_meta/{q}_{ref}.predictions.{tag}.tsv.gz"
                    if not os.path.exists(f):
                        missing.append(f); continue
                    d = pd.read_csv(f, sep="\t", usecols=["subclass", "family", "predicted_subclass", "predicted_family"], dtype=str)
                    bad |= set(d.subclass.dropna()) - subs | (set(d.predicted_subclass.dropna()) - subs - {"unknown"})
                    for truth, other, direction in ((CTX, HIP, "cortical called hippocampal"), (HIP, CTX, "hippocampal called cortical")):
                        if (direction.startswith("cortical")) != (s.query_region == "cortex"):
                            continue
                        e = d[d.family == truth]
                        if len(e):
                            rows.append(dict(size=N, cutoff=cut, method=m, branch=branch, direction=direction, study=s.study, query=q,
                                             reference=ref, n_cells=len(e), n_called_other=int((e.predicted_family == other).sum()),
                                             frac=(e.predicted_family == other).mean()))
                    if N == 500 and cut == 0:
                        c = d.groupby(["subclass", "predicted_subclass"]).size().rename("n_cells").reset_index()
                        c.insert(0, "study", s.study); c.insert(0, "branch", branch); c.insert(0, "method", m); c.insert(0, "query", q)
                        conf.append(c)
R = pd.DataFrame(rows); R.to_csv(f"{out}/hippocampal_confusion_per_sample.tsv.gz", sep="\t", index=False)
K = ["size", "cutoff", "method", "direction", "branch"]
St = R.groupby(K + ["study"]).agg(frac=("frac", "mean"), n_samples=("query", "nunique"), n_cells=("n_cells", "sum"),
                                  n_called_other=("n_called_other", "sum")).reset_index()
St.to_csv(f"{out}/hippocampal_confusion_per_study.tsv", sep="\t", index=False)
Su = St.groupby(K).agg(mean_frac=("frac", "mean"), n_studies=("study", "nunique"), n_samples=("n_samples", "sum"),
                       n_cells=("n_cells", "sum")).reset_index()
Su = Su.pivot_table(index=K[:-1], columns="branch", values=["mean_frac", "n_studies", "n_samples", "n_cells"]).reset_index()
Su.columns = ["_".join(x for x in c if x) for c in Su.columns]
Su.to_csv(f"{out}/hippocampal_confusion_summary.tsv", sep="\t", index=False)
Cf = pd.concat(conf)
Cs = Cf.groupby(["method", "branch", "study", "subclass", "predicted_subclass"]).agg(n_cells=("n_cells", "sum")).reset_index()
tot = Cf.groupby(["method", "branch", "query", "study", "subclass"]).n_cells.transform("sum")
Cf["frac"] = Cf.n_cells / tot
nq = Cf.groupby(["method", "branch", "study", "subclass"])["query"].nunique().rename("n_samples_with_type").reset_index()
Fm = Cf.groupby(["method", "branch", "study", "subclass", "predicted_subclass"]).frac.sum().rename("sum_frac").reset_index().merge(nq)
Fm["mean_frac_over_samples"] = Fm.sum_frac / Fm.n_samples_with_type
Cs.merge(Fm.drop(columns="sum_frac")).to_csv(f"{out}/subclass_confusion_per_study_size500_cutoff0.tsv.gz", sep="\t", index=False)
pd.Series(missing, name="missing_file").to_csv(f"{out}/hippocampal_confusion_missing_files.tsv", sep="\t", index=False)
pd.set_option("display.width", 250)
print(Su.round(3).to_string(index=False)); pd.Series(sorted(bad), name="label_not_in_census_map").to_csv(f"{out}/validation/confusion_labels_not_in_census_map.tsv", sep="	", index=False)
print("missing files:", len(missing), "| labels outside the census map:", sorted(bad))
