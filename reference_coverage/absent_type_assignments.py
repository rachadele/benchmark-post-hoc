#!/usr/bin/env python3
"""
What do the classifiers call query cells whose author subclass is absent from the reference?

Absent = author subclass with query support > 0 and ref_support == 0 in the benchmark's per-label F1 table
(ref_100, cutoff 0, subclass; the same definition as reference_coverage.py), restricted to the final studies in
the evaluation_summary sample_results. For each (method, study, reference, query) holding absent-type cells we read
the per-cell predictions (<method>/<study>/<reference>/<query>/predicted_meta/*.predictions.0.0.tsv.gz) of every final
query against every reference that lacks some author type, and compare absent-type cells with correctly predicted cells
(author type present in the reference) of the same method and reference.
Contamination: for each predicted subclass receiving absent-type cells, the percent of all cells called that label that
are absent-type cells, overall and per study (max across studies with at least ten calls of that label), at cutoffs 0, 0.25 and 0.5.
A cutoff c turns a call into "unknown" when confidence <= c (annotation-benchmark/score/bin/utils.py).
"Related" = predicted label in the author label's family, or one of the pairs in RELATED.

Outputs (--out_dir): absent_type_assignments.tsv, contamination_by_predicted_label.tsv, fig_absent_type_assignments.png,
fig_absent_type_contamination.png; adds its inputs to manifest.json.
"""
import sys as _sys, pathlib as _pl; _sys.path.insert(0, str(_pl.Path(__file__).resolve().parents[1] / "lib"))
from bph_paths import NF_RESULTS, WORKSPACE  # noqa: E402  (config/paths.env)
import argparse, hashlib, json, sys
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(WORKSPACE)
SUMMARY = ROOT / "evaluation_summary.nf/2024-07-01"
PRED = NF_RESULTS + "/{tree}/2024-07-01/{org}/100/dataset_id/SCT/gap_false/ref_{ref}/cutoff_0"
ORGS = {
    "homo_sapiens": ("homo_sapiens_three_classifier_cmc_only", "knn-and-ma-et-al", ["WT-DSADAS", "HMCAS", "STDFTD"]),
    "mus_musculus": ("mus_musculus_census_map_fixes", "census-map-fixes", ["SRFACHR1", "SRFACHRSV", "AITAEAOMPMCCT"]),
}
METHODS = {"scvi_rf": "scVI + RF", "scvi_knn": "scVI + kNN", "seurat": "Seurat"}
RELATED = [{"OPC", "Oligodendrocyte"}, {"Neural stem cell", "Astrocyte"}, {"Immune", "Microglia"},
           {"T Cell", "Microglia"}, {"B Cell", "Microglia"}, {"Macrophage", "Microglia"}, {"Myeloid", "Microglia"}]
CUTOFFS = [0, 0.25, 0.5]
COLS = ["sample_id", "cell_id", "subclass", "family", "predicted_subclass", "predicted_family", "confidence"]


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def read_pred(args):
    path, tag = args
    return pd.read_csv(path, sep="\t", usecols=lambda c: c in COLS).assign(**tag)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--out_dir", type=Path, default=Path(__file__).resolve().parent)
    p.add_argument("--threads", type=int, default=16)
    p.add_argument("--ref_size", default="100", help="reference cells per type (subsample_ref); default 100")
    a = p.parse_args()
    a.out_dir.mkdir(parents=True, exist_ok=True)
    rows, crows, inputs, panels = [], [], {}, {}
    for org, (summ, tree, fig_refs) in ORGS.items():
        base = SUMMARY / summ / "100/dataset_id/SCT/gap_false"
        sr, f1 = base / "aggregated_results/files/sample_results.tsv.gz", base / f"params_added/ref_{a.ref_size}_cutoff_0_f1_results.tsv.gz"
        acr = pd.read_csv(sr, sep="\t", usecols=["study", "reference", "reference_acronym"]).drop_duplicates()
        acronym = dict(zip(acr.reference.str.replace(" ", "_"), acr.reference_acronym))
        d = pd.read_csv(f1, sep="\t", usecols=["study", "query", "reference", "label", "support", "ref_support",
                                                "method", "key", "cutoff"])
        d = d[(d.key == "subclass") & (d.cutoff == 0) & d.study.isin(set(acr.study)) & (d.support > 0)]
        d["reference"] = d.reference.str.replace(" ", "_")
        absent = d[d.ref_support == 0]
        present = d[d.ref_support > 0].groupby("reference").label.agg(set).to_dict()
        files = d[d.reference.isin(set(absent.reference))][["method", "study", "reference", "query"]].drop_duplicates()
        root = Path(PRED.format(tree=tree, org=org, ref=a.ref_size))
        jobs = []
        for r in files.itertuples(index=False):
            fdir = root / r.method / r.study / r.reference / r.query / "predicted_meta"
            hits = list(fdir.glob(f"{r.query}_{r.reference}.predictions.0.0.tsv.gz"))
            assert len(hits) == 1, fdir
            jobs.append((hits[0], dict(method=r.method, study=r.study, reference=r.reference, query=r.query)))
        with ThreadPoolExecutor(a.threads) as ex:
            cells = pd.concat(ex.map(read_pred, jobs), ignore_index=True)
        print(org, len(jobs), "prediction files", len(cells), "cells", file=sys.stderr)
        h = hashlib.sha256()
        for path, _ in sorted(jobs, key=lambda j: str(j[0])):
            h.update(sha256(path).encode())
        inputs[str(sr)], inputs[str(f1)] = sha256(sr), sha256(f1)
        inputs[f"{root} ({len(jobs)} predictions.0.0.tsv.gz files; sha256 of their concatenated sha256s)"] = h.hexdigest()

        # the per-cell author labels must reproduce the F1 table's support for every absent type
        n = cells.groupby(["method", "study", "reference", "query", "subclass"]).size()
        s = absent.set_index(["method", "study", "reference", "query", "label"]).support
        assert (n.reindex(s.index).fillna(0).astype(int) == s.astype(int)).all(), "author labels do not match F1 support"

        key = cells.set_index(["method", "reference", "subclass"]).index
        cells["absent"] = key.isin(absent.set_index(["method", "reference", "label"]).index.unique())
        cells["in_ref"] = [l in present.get(r, ()) for l, r in zip(cells.subclass, cells.reference)]
        cells["correct"] = cells.in_ref & (cells.predicted_subclass == cells.subclass)
        cells["related"] = (cells.predicted_family == cells.family) | np.array(
            [{t, q} in RELATED for t, q in zip(cells.subclass, cells.predicted_subclass)])
        cells["ref"] = cells.reference.map(acronym)
        for (meth, ref), g in cells.groupby(["method", "ref"]):
            ok = g[g.correct].confidence
            for t, x in g[g.absent].groupby("subclass"):
                pct = x.predicted_subclass.value_counts(normalize=True) * 100
                top = {f"top{i + 1}": f"{lab} ({v:.1f}%)" for i, (lab, v) in enumerate(pct.head(3).items())}
                rows.append(dict(organism=org, method=meth, reference=ref, absent_type=t, n_cells=len(x),
                                 n_studies=x.study.nunique(), **top, pct_related=100 * x.related.mean(),
                                 median_conf_absent=x.confidence.median(), median_conf_correct=ok.median(),
                                 frac_unknown_025_absent=(x.confidence <= 0.25).mean(),
                                 frac_unknown_050_absent=(x.confidence <= 0.5).mean(),
                                 frac_unknown_025_correct=(ok <= 0.25).mean(), frac_unknown_050_correct=(ok <= 0.5).mean()))
            # contamination of the labels that receive absent-type cells
            for c in CUTOFFS:
                called = g[g.confidence > c] if c > 0 else g
                recv = set(called.predicted_subclass[called.absent])
                for lab in recv:
                    y = called[called.predicted_subclass == lab]
                    per = y.groupby("study").absent.agg(["mean", "size", "sum"])
                    per = per[per["size"] >= 10] if (per["size"] >= 10).any() else per  # max over studies with >= 10 calls
                    top = per.sort_values(["mean", "size"], ascending=False).iloc[0]
                    src = y.subclass[y.absent].value_counts()
                    crows.append(dict(organism=org, method=meth, reference=ref, cutoff=c, predicted_label=lab,
                                      n_pred=len(y), n_absent=int(y.absent.sum()), pct_absent=100 * y.absent.mean(),
                                      max_study=per.sort_values(["mean", "size"], ascending=False).index[0],
                                      max_study_pct_absent=100 * top["mean"], max_study_n_pred=int(top["size"]),
                                      absent_sources=";".join(f"{k} ({v})" for k, v in src.items())))
        for ref in fig_refs:
            for meth in METHODS:
                x = cells[cells.absent & (cells.ref == ref) & (cells.method == meth)]
                panels[(org, ref, meth)] = pd.crosstab(x.subclass, x.predicted_subclass, normalize="index") * 100

    out = pd.DataFrame(rows).sort_values(["organism", "reference", "absent_type", "method"])
    out.to_csv(a.out_dir / "absent_type_assignments.tsv", sep="\t", index=False, float_format="%.4g")
    con = pd.DataFrame(crows).sort_values(["organism", "reference", "method", "cutoff", "pct_absent"],
                                          ascending=[True, True, True, True, False])
    con.to_csv(a.out_dir / "contamination_by_predicted_label.tsv", sep="\t", index=False, float_format="%.4g")

    # figure: rows = organism x reference, columns = method; each panel absent author type x predicted subclass (%)
    keys = [(o, r) for o, (_, _, refs) in ORGS.items() for r in refs]
    plt.rcParams.update({"font.size": 9})
    fig, axes = plt.subplots(len(keys), 3, figsize=(16, 3.0 * len(keys)), squeeze=False)
    for i, (org, ref) in enumerate(keys):
        cols = sorted(set().union(*[set(c for c in panels[(org, ref, m)].columns if panels[(org, ref, m)][c].max() >= 3)
                                    for m in METHODS]))
        for j, meth in enumerate(METHODS):
            ax, t = axes[i, j], panels[(org, ref, meth)]
            t = t.reindex(columns=cols, fill_value=0).assign(other=100 - t.reindex(columns=cols, fill_value=0).sum(1))
            ax.imshow(t.to_numpy(), cmap="Blues", vmin=0, vmax=100, aspect="auto")
            for (y, x), v in np.ndenumerate(t.to_numpy()):
                if v >= 1:
                    ax.text(x, y, f"{v:.0f}", ha="center", va="center", fontsize=7, color="white" if v > 60 else "black")
            ax.set_xticks(range(t.shape[1]), t.columns, rotation=45, ha="right", fontsize=7)
            ax.set_yticks(range(t.shape[0]), t.index if j == 0 else [])
            ax.set_title(f"{org.replace('_', ' ')}, {ref}, {METHODS[meth]}", loc="left", fontsize=9)
    fig.supxlabel(f"Predicted subclass (percent of the absent author type's cells; cutoff 0, ref_{a.ref_size}; 'other' = labels under 3% in every method)")
    fig.supylabel("Author subclass absent from the reference")
    fig.tight_layout()
    fig.savefig(a.out_dir / "fig_absent_type_assignments.png", dpi=200)

    # figure 2: contamination of receiving labels (overall percent absent-type), cutoffs as bar colors
    fig, axes = plt.subplots(len(keys), 3, figsize=(16, 2.6 * len(keys)), squeeze=False)
    ccol = {0: "#7f7f7f", 0.25: "#2563eb", 0.5: "#d97706"}
    for i, (org, ref) in enumerate(keys):
        c0 = con[(con.organism == org) & (con.reference == ref) & (con.cutoff == 0)]
        labs = c0[c0.n_pred >= 20].groupby("predicted_label").pct_absent.max().sort_values(ascending=False)
        labs = labs[labs >= 1].index[:8] if (labs >= 1).any() else labs.index[:3]
        for j, meth in enumerate(METHODS):
            ax = axes[i, j]
            for k, c in enumerate(CUTOFFS):
                t = con[(con.organism == org) & (con.reference == ref) & (con.method == meth) & (con.cutoff == c)]
                v = t.set_index("predicted_label").pct_absent.reindex(labs).fillna(0)
                ax.barh(np.arange(len(labs)) + (k - 1) * 0.27, v, height=0.27, color=ccol[c],
                        label=f"cutoff {c}" if (i, j) == (0, 0) else None)
            ax.set_yticks(range(len(labs)), labs if j == 0 else [])
            ax.invert_yaxis()
            ax.set_xlim(0, 100)
            ax.set_title(f"{org.replace('_', ' ')}, {ref}, {METHODS[meth]}", loc="left", fontsize=9)
    fig.legend(*axes[0, 0].get_legend_handles_labels(), loc="upper center", ncol=3, frameon=False)
    fig.supxlabel("Percent of cells called this subclass whose author type is absent from the reference "
                  f"(all final studies, ref_{a.ref_size}; labels with at least 20 calls at cutoff 0)")
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    fig.savefig(a.out_dir / "fig_absent_type_contamination.png", dpi=200)

    mf = a.out_dir / "manifest.json"
    m = json.load(open(mf)) if mf.exists() else {}
    me = Path(__file__).resolve()
    m["absent_type_assignments"] = {
        "script": str(me), "script_sha256": sha256(me), "command": " ".join(sys.argv),
        "timestamp": datetime.now().astimezone().isoformat(timespec="seconds"),
        "data_version": f"census 2024-07-01; per-cell predictions ref_{a.ref_size} cutoff_0 from knn-and-ma-et-al (human) and "
                        "census-map-fixes (mouse); final studies of the evaluation_summary runs",
        "inputs": {k: {"sha256": v} for k, v in sorted(inputs.items())},
    }
    json.dump(m, open(mf, "w"), indent=1)


if __name__ == "__main__":
    main()
