#!/usr/bin/env python
"""Human vascular and immune subclasses: reference cells, recall, precision and confusion (subclass, cutoff 0).

Run: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python vascular_immune_confusion.py
Metrics come from the label_results.tsv.gz of homo_sapiens_three_classifier_cmc_only (subclass key, author support
> 0, cutoff 0, F1 not NaN, i.e. only references that contain the type). Recall and precision are plain means over
sample x reference x size x classifier rows (precision_skip drops rows with no predictions of the type).
Per-cell predictions (knn-and-ma-et-al run that feeds that summary) give where author cells of each type went
(destinations, raw predicted subclass) and what predicted cells of each type were by author label (purity).
Settings: deployed (scvi_rf, whole cortex, 500 cells per type) and pooled (all classifiers, references, sizes;
only references whose ref_counts.tsv contain the type). Lineages follow the census_map_human hierarchy: vascular
= class Vascular (Endothelial, Pericyte, SMC, VLMC, Erythroid); immune = class Immune (B Cell, Macrophage, Myeloid,
T Cell) plus Microglia. Author "Immune" and "Vascular" are coarse labels; the scorer compares them with the
predicted class, so they are kept but their raw destinations are lineage members, not errors.
Reference cells: ref_counts.tsv per reference and size (sub_50/100/500). Counts before subsampling are not on disk;
a count below the cap equals the full count, a count at the cap means at least that many.
Purity is given over all studies and over only the studies whose authors use the predicted label (other studies
fold e.g. pericytes into Endothelial). The scorer (map_valid_labels) rolls predictions up to the coarsest level at
which an author label appears, so author Microglia cells predicted as an Immune-class subclass read "Immune", and
author Vascular/Immune cells carry class-level predictions.
Writes ref_cells.tsv, metrics.tsv, destinations.tsv, purity.tsv, lineage.tsv, summary.tsv, manifest.json.
"""
import sys as _sys, pathlib as _pl; _sys.path.insert(0, str(_pl.Path(__file__).resolve().parents[1] / "lib"))
from bph_paths import NF_RESULTS, WORKSPACE  # noqa: E402  (config/paths.env)
import hashlib, json
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
LR = Path(f"{WORKSPACE}/evaluation_summary.nf/2024-07-01/homo_sapiens_three_classifier_cmc_only/100/"
          "dataset_id/SCT/gap_false/aggregated_results/files/label_results.tsv.gz")
MAP = Path(f"{WORKSPACE}/evaluation_summary.nf/2024-07-01/homo_sapiens_three_classifier_cmc_only/"
           "census_map_human.HEAD_852f62e5.tsv")
PRED = Path(f"{NF_RESULTS}/knn-and-ma-et-al/2024-07-01/homo_sapiens/100/dataset_id/SCT/"
            "gap_false")
REFC = Path(f"{NF_RESULTS}/cache/refs/knn-and-ma-et-al/homo_sapiens/2024-07-01/brain/"
            "dataset_id")
DATA_VERSION = ("census 2024-07-01; subclass, cutoff 0; homo_sapiens_three_classifier_cmc_only label_results; "
                "predictions knn-and-ma-et-al/2024-07-01/homo_sapiens/100/dataset_id/SCT/gap_false ref_{50,100,500}; "
                "ref caches knn-and-ma-et-al sub_{50,100,500}")
AUTHOR = ["Endothelial", "Pericyte", "SMC", "VLMC", "Vascular", "Microglia", "T Cell", "Immune"]
PREDICTED = ["Endothelial", "Pericyte", "SMC", "VLMC", "Erythroid", "Microglia", "Macrophage", "Myeloid", "T Cell",
             "B Cell"]
SIZES = [50, 100, 500]
DEPLOYED = ("scvi_rf", "whole_cortex", 500)


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def lineage_map():
    m = pd.read_csv(MAP, sep="\t")[["subclass", "class"]].drop_duplicates()
    lin = {s: "vascular" for s in m.subclass[m["class"] == "Vascular"]}
    lin |= {s: "immune" for s in m.subclass[m["class"] == "Immune"]}
    lin |= {"Microglia": "immune", "Vascular": "vascular", "Immune": "immune"}
    return lin


def read_refcounts():
    rows = []
    for s in SIZES:
        for f in sorted((REFC / f"sub_{s}/refs").glob("*.ref_counts.tsv")):
            d = pd.read_csv(f, sep="\t")
            rows.append(d.assign(subsample_ref=s, reference_dir=f.name.removesuffix(".ref_counts.tsv"), file=str(f)))
    return pd.concat(rows, ignore_index=True)


def read_pred(path):
    p = path.parts  # .../ref_N/cutoff_0/method/study/reference/query/predicted_meta/file
    x = pd.read_csv(path, sep="\t", usecols=["subclass", "predicted_subclass"], dtype=str)
    x = x[x.subclass.isin(AUTHOR) | x.predicted_subclass.isin(PREDICTED)]
    return x.assign(subsample_ref=int(p[-8].split("_")[1]), method=p[-6], study=p[-5], reference_dir=p[-4],
                    query=p[-3])


def main():
    lin = lineage_map()
    rc = read_refcounts()
    # ref cells per type: subclass level for fine types, class level for the coarse author labels
    rcs = rc[((rc.key == "subclass") & rc.label.isin(set(AUTHOR) | set(PREDICTED)))
             | ((rc.key == "class") & rc.label.isin(["Vascular", "Immune"]))]
    ref_cells = rcs.pivot_table(index=["label", "reference_dir"], columns="subsample_ref", values="ref_support",
                                aggfunc="first").fillna(0).astype(int)
    ref_cells.columns = [f"ref_cells_sub_{c}" for c in ref_cells.columns]
    ref_cells = ref_cells.reset_index()
    # full count is known only when no subclass hit the 500 cap; class rows are capped if any member subclass is
    capped = {(r.label, r.reference_dir) for r in rc[(rc.key == "subclass") & (rc.subsample_ref == 500)
                                                     & (rc.ref_support >= 500)].itertuples()}
    members = pd.read_csv(MAP, sep="\t").groupby("class").subclass.unique()
    ref_cells["full_count"] = [
        f">={n}" if any((m, r) in capped for m in (members.get(l, []) if l in ("Vascular", "Immune") else [l]))
        else str(n) for l, r, n in zip(ref_cells.label, ref_cells.reference_dir, ref_cells.ref_cells_sub_500)]
    ref_cells.to_csv(HERE / "ref_cells.tsv", sep="\t", index=False)
    has = {(r.label, r.reference_dir, r.subsample_ref) for r in rcs[rcs.ref_support > 0].itertuples()}

    t = pd.read_csv(LR, sep="\t", usecols=["query", "study", "reference", "label", "f1_score", "precision", "recall",
                                           "support", "ref_support", "key", "cutoff", "method", "subsample_ref"])
    t = t[(t.key == "subclass") & (t.cutoff == 0)]
    studies, queries = set(t.study), set(t["query"].str.replace(" ", "_"))
    study_labels = t[t.support > 0].groupby("study").label.agg(set).to_dict()  # author labels each study uses
    t = t[(t.support > 0) & t.label.isin(AUTHOR)].dropna(subset=["f1_score"]).copy()
    t["reference_dir"] = t.reference.str.replace(" ", "_")
    t["query"] = t["query"].str.replace(" ", "_")
    # every scored row must sit on a reference whose ref_counts contain the type
    assert all((r.label, r.reference_dir, r.subsample_ref) in has for r in t.itertuples()), "scored row without ref"

    def settings(x):
        yield "deployed_scvi_rf_aggregated_500", x[(x.method == DEPLOYED[0]) & (x.reference_dir == DEPLOYED[1])
                                                   & (x.subsample_ref == DEPLOYED[2])]
        yield "pooled_refs_with_type", x

    rows = []
    for name, x in settings(t):
        for lab, g in x.groupby("label"):
            rows.append({"setting": name, "label": lab, "n_rows": len(g), "n_samples": g["query"].nunique(),
                         "n_studies": g.study.nunique(), "n_references": g.reference_dir.nunique(),
                         "author_cells_per_sample_median": g.groupby("query").support.first().median(),
                         "recall_mean": g.recall.mean(), "recall_sd": g.recall.std(),
                         "precision_skip_mean": g.precision.mean(), "precision_zero_mean": g.precision.fillna(0).mean(),
                         "f1_mean": g.f1_score.mean(), "n_rows_no_predictions": int(g.precision.isna().sum())})
    metrics = pd.DataFrame(rows)
    metrics.round(4).to_csv(HERE / "metrics.tsv", sep="\t", index=False)

    files = sorted(PRED.glob("ref_*/cutoff_0/*/*/*/*/predicted_meta/*.predictions.0.0.tsv.gz"))
    files = [f for f in files if f.parts[-5] in studies and f.parts[-3] in queries]
    with ThreadPoolExecutor(32) as ex:
        c = pd.concat(ex.map(read_pred, files), ignore_index=True)
    # check: per-cell author counts per row match label_results support
    n = c[c.subclass.isin(AUTHOR)].groupby(["subclass", "method", "reference_dir", "subsample_ref", "query"]).size()
    s = t.set_index(["label", "method", "reference_dir", "subsample_ref", "query"]).support
    n.index.names = s.index.names
    assert (n.reindex(s.index).fillna(0).astype(int) == s.astype(int)).all(), "author counts do not match support"

    c["ref_has_author"] = [(a, r, z) in has for a, r, z in zip(c.subclass, c.reference_dir, c.subsample_ref)]
    dest, pur, lrows = [], [], []
    for name, x in settings(c):
        for lab in AUTHOR:
            a = x[(x.subclass == lab) & x.ref_has_author]
            if a.empty:
                continue
            v = a.predicted_subclass.value_counts()
            dest.append(pd.DataFrame({"setting": name, "author_label": lab, "predicted_label": v.index,
                                      "n_cells": v.values, "pct": 100 * v.values / v.sum()}))
            wrong = a[a.predicted_subclass != lab].predicted_subclass.map(lambda p: lin.get(p, "other"))
            lrows.append({"setting": name, "author_label": lab, "n_cells": len(a),
                          "n_misassigned": len(wrong), "pct_misassigned": 100 * len(wrong) / len(a),
                          "within_lineage_pct_of_errors": 100 * (wrong == lin[lab]).mean() if len(wrong) else None,
                          "cross_lineage_pct_of_errors": 100 * (wrong != lin[lab]).mean() if len(wrong) else None,
                          "within_lineage_pct_of_cells": 100 * (wrong == lin[lab]).sum() / len(a)})
        for lab in PREDICTED:
            for scope, y in (("all_studies", x), ("studies_labelling_type",
                                                  x[[lab in study_labels[st] for st in x.study]])):
                b = y[y.predicted_subclass == lab].subclass.value_counts()
                if b.empty:
                    continue
                pur.append(pd.DataFrame({"setting": name, "study_scope": scope, "predicted_label": lab,
                                         "author_label": b.index, "n_cells": b.values, "pct": 100 * b.values / b.sum()}))
    dest, pur, lineage = pd.concat(dest), pd.concat(pur), pd.DataFrame(lrows)
    dest.round(2).to_csv(HERE / "destinations.tsv", sep="\t", index=False)
    pur.round(2).to_csv(HERE / "purity.tsv", sep="\t", index=False)
    lineage.round(2).to_csv(HERE / "lineage.tsv", sep="\t", index=False)

    # compact summary per type and setting
    srows = []
    for (name, lab), g in dest.groupby(["setting", "author_label"], sort=False):
        top = g[g.predicted_label != lab].nlargest(3, "pct")
        p = pur[(pur.setting == name) & (pur.predicted_label == lab) & (pur.study_scope == "studies_labelling_type")]
        m = metrics[(metrics.setting == name) & (metrics.label == lab)].iloc[0]
        l = lineage[(lineage.setting == name) & (lineage.author_label == lab)].iloc[0]
        rcw = ref_cells[(ref_cells.label == lab) & (ref_cells.reference_dir == "whole_cortex")]
        srows.append({"setting": name, "label": lab,
                      "whole_cortex_ref_cells_sub500": int(rcw.ref_cells_sub_500.iloc[0]) if len(rcw) else 0,
                      "recall_mean": m.recall_mean, "precision_skip_mean": m.precision_skip_mean,
                      "pct_correct_cells": g.loc[g.predicted_label == lab, "pct"].sum(),
                      "purity_pct_studies_labelling_type": p.loc[p.author_label == lab, "pct"].sum() if len(p) else None,
                      "top3_destinations": "; ".join(f"{r.predicted_label} {r.pct:.1f}%" for r in top.itertuples()),
                      "within_lineage_pct_of_errors": l.within_lineage_pct_of_errors, "n_author_cells": l.n_cells})
    pd.DataFrame(srows).round(2).to_csv(HERE / "summary.tsv", sep="\t", index=False)

    h = hashlib.sha256()
    for f in files:
        h.update(sha256(f).encode())
    me = Path(__file__).resolve()
    outs = [HERE / f for f in ("ref_cells.tsv", "metrics.tsv", "destinations.tsv", "purity.tsv", "lineage.tsv",
                              "summary.tsv")]
    json.dump({"script": str(me), "script_sha256": sha256(me), "data_version": DATA_VERSION,
               "timestamp": datetime.now().astimezone().isoformat(timespec="seconds"),
               "inputs_sha256": {str(LR): sha256(LR), str(MAP): sha256(MAP),
                                 **{f: sha256(f) for f in sorted(set(rc.file))},
                                 f"{PRED} ({len(files)} predictions.0.0.tsv.gz files, cutoff_0, 9 final studies; "
                                 "sha256 of their sha256s)": h.hexdigest()},
               "n_prediction_files": len(files),
               "outputs_sha256": {str(o): sha256(o) for o in outs}}, open(HERE / "manifest.json", "w"), indent=1)


if __name__ == "__main__":
    main()
