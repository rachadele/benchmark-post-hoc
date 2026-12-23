#!/usr/bin/env python
"""Labeled-cell subclass macro F1 at threshold 0 and at each study's optimal threshold (Figure S4C), old vs. new.
Rule of cutoff_eval/bin/optimal_threshold.py: mean over queries and references, interpolated between the 0.05-step cutoffs.
Old: stored optimal_threshold.tsv. New: the stored rows plus the variant runs (rebuilt_metrics.tsv). Control: baseline rerun."""
import sys, json, datetime
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from common import *
import numpy as np
S = pd.read_csv(need(WS / "benchmark-post-hoc/note05_unlabeled_qc/unlabeled_cells/rerun_ling_na_2026-12-07/cutoff_eval/results/manuscript_figure/optimal_threshold.tsv"), sep="\t")
T = pd.read_csv(need(OUT / "results/confidence_per_study.tsv"), sep="\t"); inputs = {}
def f1(name, label, study):
    c = sorted((OUT / f"nf/results/{name}/gap_false/ref_500").rglob("rebuilt_metrics.tsv"))
    if len(c) != 1: sys.exit(f"ERROR: expected one rebuilt_metrics.tsv for {name}, found {c}")
    inputs[str(c[0])] = sha(c[0]); m = pd.read_csv(c[0], sep="\t"); m = m[(m.key == "subclass") & (m.study == study)].groupby(["method", "cutoff"]).macro_f1.mean()
    r = []
    for x in T[(T.grouping == label) & (T.study == study)].itertuples():
        g = m.loc[x.method]; r.append(dict(organism=x.organism, method=x.method, study=study, optimal_threshold=x.optimal_threshold, macro_f1_t0=g.loc[0.0], macro_f1_at_optimum=np.interp(x.optimal_threshold, g.index.values, g.values)))
    return pd.DataFrame(r)
k = ["organism", "method", "study", "optimal_threshold", "macro_f1_t0", "macro_f1_at_optimum"]
new = pd.concat([S.loc[S.study != "GSE247339.2", k], f1("GSE144136", "new", "GSE144136"), f1("GSE180928.1", "new", "GSE180928.1"), f1("GSE247339.2", "new", "GSE247339.2")])
D = pd.concat([S[k].assign(grouping="old"), new.assign(grouping="new"), f1("GSE247339.2_baseline", "control_rerun_current_grouping", "GSE247339.2").assign(grouping="control_rerun_current_grouping")])
D["delta"] = D.macro_f1_at_optimum - D.macro_f1_t0
D.to_csv(OUT / "results/f1_at_optimum.tsv", sep="\t", index=False, float_format="%.6g")
json.dump({"timestamp": datetime.datetime.now().astimezone().isoformat(timespec="seconds"), "script_sha256": sha(__file__), "inputs": inputs}, open(OUT / "results/f1_manifest.json", "w"), indent=1)
print(D.groupby(["grouping", "organism"])[["macro_f1_t0", "macro_f1_at_optimum", "delta"]].median().round(3).to_string()); print("max delta", D.groupby("grouping").delta.max().to_dict())
print(D[D.study.isin(["GSE144136", "GSE180928.1", "GSE247339.2"])].round(3).to_string())
