#!/usr/bin/env python3
"""Completeness and identity checks of the region-split run against the previous 20-study run.
Tests expected paths (from sample_region_assignment.tsv and the cached reference names) instead of walking the trees.
Usage: validate_run.py <new results dir> <baseline results dir> <new ref cache dataset_id dir> <validation dir> [--score]"""
import os, sys
import pandas as pd

new, base, cache, out = sys.argv[1:5]
do_score = "--score" in sys.argv
layout_only = "--layout-only" in sys.argv   # predict tables are kept; only the layout diff is rewritten
S = pd.read_csv(f"{out}/sample_region_assignment.tsv", sep="\t", dtype=str)
METHODS = ["scvi_rf", "scvi_knn", "seurat"]
CUTS = ["0", "0.05", "0.1", "0.15", "0.2", "0.25", "0.5", "0.75"]
pres, miss, cells, lay = [], [], [], []
for N in (50, 100, 500):
    refs = sorted(f[:-8] for f in os.listdir(f"{cache}/sub_{N}/refs") if f.endswith(".obs.tsv"))
    oldrefs = [r for r in refs if "_region_" not in r]
    for m in ([] if layout_only else METHODS):
        for r in refs:
            n_ok = 0
            for _, s in S.iterrows():
                d = f"{new}/predict/ref_{N}/predictions/{m}/{s.study}/{r}/{s['query']}"
                ok = os.path.exists(f"{d}/{s['query']}.obs.relabel.tsv") and os.path.exists(f"{d}/probs.tsv.gz")
                n_ok += ok
                if not ok: miss.append(dict(stage="predict", size=N, method=m, reference=r, cutoff="", study=s.study, query=s["query"]))
            row = dict(stage="predict", size=N, method=m, reference=r, cutoff="", n_expected=len(S), n_present=n_ok)
            pres.append(row)
            if do_score:
                for c in CUTS:
                    n_ok = 0
                    for _, s in S.iterrows():
                        f = f"{new}/score_allcutoffs/ref_{N}/cutoff_{c}/{m}/{s.study}/{r}/{s['query']}/label_transfer_metrics/{s['query']}_{r}.summary.scores.tsv.gz"
                        ok = os.path.exists(f); n_ok += ok
                        if not ok: miss.append(dict(stage="score", size=N, method=m, reference=r, cutoff=c, study=s.study, query=s["query"]))
                    pres.append(dict(stage="score", size=N, method=m, reference=r, cutoff=c, n_expected=len(S), n_present=n_ok))
    # query cells and truth labels against the previous run (whole cortex, each method)
    for m in ([] if layout_only else METHODS):
        for _, s in S.iterrows():
            a = f"{new}/predict/ref_{N}/predictions/{m}/{s.study}/whole_cortex/{s['query']}/{s['query']}.obs.relabel.tsv"
            b = a.replace(new, base)
            if not (os.path.exists(a) and os.path.exists(b)):
                cells.append(dict(size=N, method=m, study=s.study, query=s["query"], status="missing")); continue
            x, y = (pd.read_csv(p, sep="\t", dtype=str, usecols=["cell_id", "cell_type", "subclass", "class", "family", "global"]) for p in (a, b))
            same_cells = list(x.cell_id) == list(y.cell_id)
            cells.append(dict(size=N, method=m, study=s.study, query=s["query"], n_new=len(x), n_old=len(y),
                              same_cells=same_cells, same_truth=same_cells and x.equals(y),
                              status="ok" if same_cells and x.equals(y) else "differs"))
    # layout: entries of one prediction and one score leaf, new vs baseline
    s = S.iloc[0]
    for stage, pn, pb in \
            [("predict", f"{new}/predict/ref_{N}/predictions/scvi_rf/{s.study}/whole_cortex/{s['query']}", f"{base}/predict/ref_{N}/predictions/scvi_rf/{s.study}/whole_cortex/{s['query']}"),
             ("predict_top", f"{new}/predict/ref_{N}", f"{base}/predict/ref_{N}"),
             ("score_top", f"{new}/score_allcutoffs/ref_{N}", f"{base}/score_split_allcutoffs/ref_{N}"),
             ("score_cutoff", f"{new}/score_allcutoffs/ref_{N}/cutoff_0", f"{base}/score_split_allcutoffs/ref_{N}/cutoff_0"),
             ("score_refs", f"{new}/score_allcutoffs/ref_{N}/cutoff_0/scvi_rf/{s.study}", f"{base}/score_split_allcutoffs/ref_{N}/cutoff_0/scvi_rf/{s.study}"),
             ("score_leaf", f"{new}/score_allcutoffs/ref_{N}/cutoff_0/scvi_rf/{s.study}/whole_cortex/{s['query']}", f"{base}/score_split_allcutoffs/ref_{N}/cutoff_0/scvi_rf/{s.study}/whole_cortex/{s['query']}")] + \
            [(f"score_leaf/{k}", f"{new}/score_allcutoffs/ref_{N}/cutoff_0/scvi_rf/{s.study}/whole_cortex/{s['query']}/{k}", f"{base}/score_split_allcutoffs/ref_{N}/cutoff_0/scvi_rf/{s.study}/whole_cortex/{s['query']}/{k}") for k in ("confusion", "label_transfer_metrics", "predicted_meta")]:
        a = set(os.listdir(pn)) if os.path.isdir(pn) else None
        b = set(os.listdir(pb)) if os.path.isdir(pb) else None
        lay.append(dict(size=N, level=stage, new_dir=pn, baseline_dir=pb,
                        only_new=";".join(sorted(a - b)) if a is not None and b is not None else "",
                        only_baseline=";".join(sorted(b - a)) if a is not None and b is not None else "",
                        status="dir missing" if a is None or b is None else "same" if a == b else "differs"))
if not layout_only:
    P = pd.DataFrame(pres); P.to_csv(f"{out}/presence_predict_score.tsv", sep="\t", index=False)
    pd.DataFrame(miss, columns=["stage", "size", "method", "reference", "cutoff", "study", "query"]).to_csv(f"{out}/missing_outputs.tsv", sep="\t", index=False)
    C = pd.DataFrame(cells); C.to_csv(f"{out}/query_cells_vs_previous.tsv", sep="\t", index=False)
L = pd.DataFrame(lay); L.to_csv(f"{out}/layout_diff_vs_baseline.tsv", sep="\t", index=False)
if not layout_only: print(P.groupby(["stage", "size"]).agg(expected=("n_expected", "sum"), present=("n_present", "sum")).to_string())
if not layout_only: print(C.groupby(["size", "method", "status"]).size().unstack(fill_value=0).to_string())
print(L[["size", "level", "status", "only_new", "only_baseline"]].to_string())
