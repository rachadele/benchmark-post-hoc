#!/usr/bin/env python
"""Figure S4E numbers (Spearman rho of confidence with MAD distance) with the variant unlabeled group.
Rule of confidence_qc.py --combined unscaled, scope "all": whole_cortex reference, rho per sample (>= 20 cells), median over
samples within study, median over studies. Old per-study values: benchmark-post-hoc HEAD, results_unscaled_2026-12-17.
New: the old studies plus GSE144136 and GSE180928.1 (human); GSE247339.2 replaced (mouse), from nf/predictions."""
import io, json, datetime, subprocess, sys
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from common import *
import numpy as np
from scipy.stats import spearmanr
P = "unlabeled_cells/rerun_ling_na_2026-12-07/confidence_qc/results_unscaled_2026-12-17"; REPO = WS / "benchmark-post-hoc"; inputs = {}
def git(*a):
    r = subprocess.run(["git", "-C", str(REPO), *a], capture_output=True, text=True)
    if r.returncode: sys.exit(f"ERROR: git {a}: {r.stderr}")
    return r.stdout
head = git("rev-parse", "HEAD").strip()
O = pd.concat([pd.read_csv(io.StringIO(git("show", f"HEAD:{P}/{o}/confidence_qc/rho_by_study.tsv")), sep="\t") for o in ORG])
O = O[O.scope == "all"]; M = ["d_umi", "d_genes", "d_mito", "d_resid", "d_combined"]
O = O[O.metric.isin(M) & O.variant.isin(["labeled_unlabeled_run", "with_unlabeled"])]
DF = {"homo_sapiens": WS / "sc-manuscript/documents/qc_audit/data_driven_thresholds/all_human/mad_sweep_full/cell_distances.tsv.gz",
      "mus_musculus": WS / "benchmark-post-hoc/note05_unlabeled_qc/unlabeled_cells/rerun_ling_na_2026-12-07/qc_mask_overlap/results/mus_musculus/mad_sweep_full/cell_distances.tsv.gz"}
def rho(x, y):
    k = np.isfinite(x) & np.isfinite(y)
    return np.nan if k.sum() < 3 or np.ptp(x[k]) == 0 or np.ptp(y[k]) == 0 else spearmanr(x[k], y[k]).statistic
rows = []
for name, s, org in (("GSE144136", "GSE144136", "homo_sapiens"), ("GSE180928.1", "GSE180928.1", "homo_sapiens"),
                     ("GSE247339.2", "GSE247339.2", "mus_musculus"), ("GSE247339.2_baseline", "GSE247339.2", "mus_musculus")):
    q = pd.read_csv(need(DF[org]), sep="\t", dtype={"sample_id": str, "cell_id": str}, usecols=["study", "sample_id", "cell_id", "d_umi", "d_genes", "d_mito", "d_resid"])
    inputs[str(DF[org])] = sha(DF[org]); q = q[q.study == s].drop(columns="study"); q["d_combined"] = np.fmax.reduce([q[k].to_numpy(float) for k in M[:4]])
    for m in ("scvi_rf", "scvi_knn", "seurat"):
        fs = sorted((OUT / f"nf/predictions/{name}/ref_500/predictions/{m}/{s}/whole_cortex").glob("*/probs.tsv.gz"))
        if not fs: sys.exit(f"ERROR: no whole_cortex predictions for {name} {m}")
        for f in fs:
            ob = pd.read_csv(need(f.parent / f"{f.parent.name}.obs.relabel.tsv"), sep="\t", usecols=["author_unlabeled", "sample_id", "cell_id"], dtype=str)
            inputs[str(f)] = sha(f); ob["conf"] = pd.read_csv(f, sep="\t").max(axis=1).values; n = len(ob); ob = ob.merge(q, on=["sample_id", "cell_id"])
            if len(ob) != n: print("WARN", f.parent.name, n - len(ob), "cells without distances (zero counts)")
            un = ob.author_unlabeled.str.lower() == "true"
            for v, d in (("labeled_unlabeled_run", ob[~un]), ("with_unlabeled", ob)):
                for k in M: rows.append(dict(run=name, organism=org, method=m, variant=v, study=s, metric=k, sample=f.parent.name, rho=rho(d.conf.values, d[k].values.astype(float)) if len(d) >= 20 else np.nan))
R = pd.DataFrame(rows); K = ["organism", "method", "variant", "metric", "study"]
B = R.groupby(["run"] + K).rho.median().rename("median_rho").reset_index()
new = pd.concat([O[O.study != "GSE247339.2"][K + ["median_rho"]], B[B.run != "GSE247339.2_baseline"][K + ["median_rho"]]])
o = O.groupby(K[:4]).median_rho.median().rename("old"); n = new.groupby(K[:4]).median_rho.agg(new="median", n_studies="count")
S = pd.concat([o, n], axis=1).reset_index(); S.to_csv(OUT / "results/rho_old_vs_new.tsv", sep="\t", index=False, float_format="%.4g")
B.to_csv(OUT / "results/rho_rerun_studies.tsv", sep="\t", index=False, float_format="%.4g")
c = B[B.run == "GSE247339.2_baseline"].merge(O[O.study == "GSE247339.2"], on=K, suffixes=("", "_stored"))
json.dump({"timestamp": datetime.datetime.now().astimezone().isoformat(timespec="seconds"), "script_sha256": sha(__file__), "data_version": f"benchmark-post-hoc {head} {P}",
           "mouse_control_max_absdiff_rho": float((c.median_rho - c.median_rho_stored).abs().max()), "inputs": inputs}, open(OUT / "results/rho_manifest.json", "w"), indent=1)
print(S.round(3).to_string()); print("mouse control max |diff|", (c.median_rho - c.median_rho_stored).abs().groupby(c.method).max().to_dict())
print(S[S.metric != "d_combined"].groupby(["organism"])[["old", "new"]].agg(["min", "max"]).round(3).to_string()); print(B[B.organism == "homo_sapiens"].pivot_table(index=["study", "method", "variant"], columns="metric", values="median_rho").round(2).to_string())
