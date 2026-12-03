#!/usr/bin/env python3
"""Old vs new (split taxonomy) values of every mouse number in the sc-manuscript Results (lines ~50 to 74).

old  evaluation_summary.nf 2024-07-01/mus_musculus_census_map_fixes_treatment_fix (current manuscript)
new  evaluation_summary.nf 2024-07-01/mus_musculus_split_taxonomy (annotation-benchmark-mm-probs-2026-10-28
     score_split_allcutoffs: the 2026-10-28 predict rerun, which reproduced the old macro F1 within 0.002
     without the split (compare_f1_summary.tsv), scored with the split Glutamatergic family)
Both summaries were run with --subsample_ref_emmeans 100 --emmeans_cutoff 0.

Numbers and recipes (each row names its source file relative to the run's gap_false dir):
  classifier EMMs by level      aggregated_models/*/files/method_emmeans_summary.tsv
  Seurat vs RF p (subclass)     method_emmeans_estimates.tsv
  cutoff 0 -> 0.75 F1 drop      method_cutoff_effects.tsv (fit at 0 minus fit at 0.75)
  reference x classifier EMMs   reference_method_emmeans_summary.tsv
  study random-effect SD        model_coefs.tsv (ran_pars sd__(Intercept))
  reference size EMMs           subsample_ref_emmeans_summary.tsv
  treatment EMMs                treatment_emmeans_summary.tsv
  cell-type precision/recall    aggregated_results/files/label_results.tsv.gz: subclass, cutoff 0, mean and SD
                                over every sample x reference x reference size row (this recipe reproduces the
                                manuscript's OPC 0.42 +/- 0.36 etc. from the old run)
  F1 vs support Spearman        Figure 3 outputs f1_vs_support_spearman.tsv (mouse kNN, 100 cells, whole cortex)

Also: top classifier per level and its margin (abstract: 'kNN performed best in mouse (0.88)').
A third column set (matched) drops the three extra GSE199460.2 samples. Writes split_switch_numbers.tsv and manifest_split_switch_numbers.json next to this script.
"""
import sys as _sys, pathlib as _pl; _sys.path.insert(0, str(_pl.Path(__file__).resolve().parents[1] / "lib"))
from bph_paths import WORKSPACE  # noqa: E402  (config/paths.env)
import glob
import hashlib
import json
import os
from datetime import datetime, timezone

import pandas as pd

ES = f"{WORKSPACE}/evaluation_summary.nf"
RUNS = {"old": f"{ES}/2024-07-01/mus_musculus_census_map_fixes_treatment_fix/100/dataset_id/SCT/gap_false",
        "new": f"{ES}/2024-07-01/mus_musculus_split_taxonomy/100/dataset_id/SCT/gap_false",
        # sensitivity: new minus the three GSE199460.2 samples the old run lacked (make_matched_score_dir.py)
        "matched": f"{ES}/2024-07-01/mus_musculus_split_taxonomy_matched/100/dataset_id/SCT/gap_false"}
FIG3 = {"old": f"{ES}/combined_orgs/cmc_only_treatment_fix/f1_vs_support_spearman.tsv",
        "new": f"{ES}/combined_orgs/split_taxonomy/f1_vs_support_spearman.tsv",
        "matched": f"{ES}/combined_orgs/split_taxonomy_matched/f1_vs_support_spearman.tsv"}
OUT = os.path.dirname(os.path.abspath(__file__))
REF = {"An integrated transcriptomic and epigenomic atlas of mouse primary motor cortex cell types": "Motor Cortex Atlas",
       "Single-cell RNA-seq for all cortical  hippocampal regions 10x": "Ctx & Hippo (10x)",
       "Single-cell RNA-seq for all cortical  hippocampal regions SMART-Seq v4": "Ctx & Hippo (SS v4)",
       "whole cortex": "Whole cortex"}
used = {}


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def read(run, rel):
    hits = glob.glob(os.path.join(RUNS[run], rel))
    assert len(hits) == 1, (run, rel, hits)
    used[hits[0]] = sha(hits[0])
    return hits[0], pd.read_csv(hits[0], sep="\t")


def collect(run):
    rows = []

    def add(section, item, stat, value, src):
        rows.append(dict(section=section, item=item, stat=stat, value=value,
                         source=os.path.relpath(src, ES)))

    m = "aggregated_models/*/files/"
    src, d = read(run, m + "method_emmeans_summary.tsv")
    for r in d.itertuples():
        for s, v in (("emm", r.response), ("lcl", r[5]), ("ucl", r[6])):
            add("classifier_emm", f"{r.key} {r.method}", s, v, src)
    src, d = read(run, m + "method_emmeans_estimates.tsv")
    for r in d[d.key == "subclass"].itertuples():
        add("classifier_contrast", f"subclass {r.contrast}", "p", r[7], src)
    src, d = read(run, m + "method_cutoff_effects.tsv")
    d = d[d.key == "subclass"]
    for meth, g in d.groupby("method"):
        f = g.set_index(g.cutoff.astype(float)).fit
        add("cutoff_effect", f"subclass {meth}", "fit_0", f[0.0], src)
        add("cutoff_effect", f"subclass {meth}", "fit_0.75", f[0.75], src)
        add("cutoff_effect", f"subclass {meth}", "drop_0_to_0.75", f[0.0] - f[0.75], src)
    src, d = read(run, m + "reference_method_emmeans_summary.tsv")
    for r in d[d.key == "subclass"].itertuples():
        for s, v in (("emm", r.response), ("lcl", r[6]), ("ucl", r[7])):
            add("reference_emm", f"subclass {REF.get(r.reference, r.reference)} {r.method}", s, v, src)
    src, d = read(run, m + "model_coefs.tsv")
    sd = d[(d.effect == "ran_pars") & (d.term == "sd__(Intercept)")]
    for r in sd.itertuples():
        add("covariate", f"{r.key} study random-effect SD (logit)", "sd", r.estimate, src)
    for fname, col, sec in (("subsample_ref_emmeans_summary.tsv", "subsample_ref", "reference size"),
                            ("treatment_emmeans_summary.tsv", "treatment_state", "treatment")):
        src, d = read(run, m + fname)
        for r in d[d.key == "subclass"].itertuples():
            lab = getattr(r, col)
            for s, v in (("emm", r.response), ("lcl", r[4]), ("ucl", r[5])):
                add("covariate", f"subclass {sec} {lab}", s, v, src)
    src, d = read(run, "aggregated_results/files/label_results.tsv.gz")
    d = d[(d.key == "subclass") & (d.cutoff == 0) &
          d.label.isin(["OPC", "Microglia", "Macrophage", "Neural stem cell"])]
    g = d.groupby(["label", "method"]).agg(precision_mean=("precision", "mean"), precision_sd=("precision", "std"),
                                           recall_mean=("recall", "mean"), recall_sd=("recall", "std"),
                                           f1_mean=("f1_score", "mean"), n_rows=("recall", "size"))
    for (lab, meth), r in g.iterrows():
        for s, v in r.items():
            add("celltype", f"subclass {lab} {meth}", s, v, src)
    f3 = FIG3[run]
    if os.path.exists(f3):
        used[f3] = sha(f3)
        s = pd.read_csv(f3, sep="\t")
        for r in s[s.organism == "Mouse"].itertuples():
            add("f1_vs_support", f"{r.method} {r.predictor}", "rho_points", r.rho_points, f3)
            add("f1_vs_support", f"{r.method} {r.predictor}", "n_points", r.n_points, f3)
            add("f1_vs_support", f"{r.method} {r.predictor}", "rho_medians", r.rho_medians, f3)
            add("f1_vs_support", f"{r.method} {r.predictor}", "n_celltypes", r.n_celltypes, f3)
    return pd.DataFrame(rows)


def top_rows(d):
    """Top classifier by EMM at each level (the abstract's 'kNN performed best in mouse')."""
    e = d[(d.section == "classifier_emm") & (d.stat == "emm")].copy()
    e[["level", "method"]] = e["item"].str.split(" ", n=1, expand=True)
    out = []
    for lvl, g in e.groupby("level"):
        g = g.sort_values("value", ascending=False)
        out.append(dict(section="classifier_top", item=f"{lvl} top classifier (EMM)", stat=g.method.iloc[0],
                        value=g.value.iloc[0] - g.value.iloc[1], source=g.source.iloc[0]))
    return pd.DataFrame(out)


def main():
    k = ["section", "item"]
    tabs = {}
    for run in RUNS:
        d = collect(run)
        tabs[run] = pd.concat([d, top_rows(d)], ignore_index=True)
    # top-classifier rows carry the winner in "stat"; key them by item only, winner moved to its own column
    w = None
    for run, d in tabs.items():
        d = d.copy()
        top = d.section == "classifier_top"
        d.loc[top, "winner"] = d.loc[top, "stat"]
        d.loc[top, "stat"] = "margin_over_second"
        d = d.rename(columns={"value": f"value_{run}", "source": f"source_{run}", "winner": f"top_{run}"})
        w = d if w is None else w.merge(d, on=k + ["stat"], how="outer")
    w["delta_new_minus_old"] = w.value_new - w.value_old
    w["delta_matched_minus_old"] = w.value_matched - w.value_old
    cols = k + ["stat", "value_old", "value_new", "delta_new_minus_old", "value_matched", "delta_matched_minus_old",
                "top_old", "top_new", "top_matched", "source_old", "source_new", "source_matched"]
    w = w[cols]
    w.to_csv(f"{OUT}/split_switch_numbers.tsv", sep="\t", index=False, float_format="%.4f")
    json.dump({"created": datetime.now(timezone.utc).isoformat(), "script": os.path.abspath(__file__),
               "data_version": "census 2024-07-01; old mus_musculus_census_map_fixes_treatment_fix, "
                               "new mus_musculus_split_taxonomy (score_split_allcutoffs), "
                               "matched mus_musculus_split_taxonomy_matched (score_split_allcutoffs_matched)",
               "outputs": {"split_switch_numbers.tsv": sha(f"{OUT}/split_switch_numbers.tsv")},
               "inputs_sha256": used}, open(f"{OUT}/manifest_split_switch_numbers.json", "w"), indent=1)
    print(len(w), "rows")


if __name__ == "__main__":
    main()
