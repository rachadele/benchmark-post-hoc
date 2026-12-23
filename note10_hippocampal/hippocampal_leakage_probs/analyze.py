#!/usr/bin/env python3
"""Cortical/hippocampal excitatory leakage in the mouse benchmark rerun (annotation-benchmark-mm-probs-2026-10-28).

Writes to this script's folder:
  leakage_probs.tsv          per study x method x reference x subsample x cutoff: cells of each split-truth excitatory
                             family by predicted family, from probs.tsv.gz argmax (full-resolution subclass) mapped with
                             the split hierarchy; cutoff 0.5 calls "unknown" when the top probability is <= 0.5
  leakage_scored.tsv         the same counts from score_split predicted_meta (truth family vs predicted_family after
                             map_valid_labels), plus the difference from leakage_probs.tsv
  family_label_metrics.tsv   per-label precision/recall/F1 of the two families from score_split label metrics
                             (mean over samples with support)
  family_macro_f1.tsv        family-level macro F1 (mean over samples) under no-split and split
  family_f1_per_query.tsv    per-sample family macro F1 under both taxonomies (input to glmm_rank.R)
  leakage_probs.png          figure
  neuron_only_hippocampal.*  predicted family of GSE247339.1 author "Neuron" cells (hippocampal formation, no excitatory truth)
  leakage_vs_f1.tsv/.png     leakage against the true family's F1 (both families), family macro F1 (cortical studies), GSE247339.1 neuron calls
  manifest.json              sha256 of inputs, row counts
"""
import sys as _sys, pathlib as _pl; _sys.path.insert(0, str(_pl.Path(__file__).resolve().parents[2] / "lib"))
from bph_paths import NF_RESULTS, WORKSPACE  # noqa: E402  (config/paths.env)
import glob
import hashlib
import json
import os
import sys
from datetime import datetime, timezone

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = f"{NF_RESULTS}/annotation-benchmark-mm-probs-2026-10-28"
SPLIT_MAP = f"{WORKSPACE}/annotation-benchmark-split/meta/census_map_mouse_author.tsv"
OUTDIR = os.path.dirname(os.path.abspath(__file__))
SIZES = [50, 100, 500]
CUTOFFS = [0, 0.5]
CTX, HIP = "Cortical glutamatergic", "Hippocampal glutamatergic"
NEURON_STUDY = "GSE247339.1"


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def family_map():
    m = pd.read_csv(SPLIT_MAP, sep="\t")
    sub2fam = m.drop_duplicates("subclass").set_index("subclass")["family"].to_dict()
    return sub2fam


def fam_cat(f):
    return {CTX: "cortical", HIP: "hippocampal", "unknown": "unknown"}.get(f, "other")


def tally(df, truth_col, pred_col, keys):
    df = df[df[truth_col].isin([CTX, HIP])]
    t = df.assign(pred=df[pred_col].map(fam_cat)).groupby(keys + [truth_col, "pred"]).size().unstack("pred", fill_value=0)
    for c in ("cortical", "hippocampal", "unknown", "other"):
        if c not in t:
            t[c] = 0
    t["n"] = t[["cortical", "hippocampal", "unknown", "other"]].sum(axis=1)
    t = t.reset_index().rename(columns={truth_col: "truth_family"})
    t["frac_pred_hippocampal"] = t["hippocampal"] / t["n"]
    t["frac_pred_cortical"] = t["cortical"] / t["n"]
    t["frac_unknown"] = t["unknown"] / t["n"]
    return t


def main():
    sub2fam = family_map()
    inputs = {SPLIT_MAP: sha(SPLIT_MAP)}
    keys = ["subsample_ref", "method", "study", "reference", "cutoff"]

    # 1. from probabilities
    rows = []
    for n in SIZES:
        for probs in sorted(glob.glob(f"{ROOT}/predict/ref_{n}/predictions/*/*/*/*/probs.tsv.gz")):
            d = os.path.dirname(probs)
            q = os.path.basename(d)
            ref = os.path.basename(os.path.dirname(d))
            study = os.path.basename(os.path.dirname(os.path.dirname(d)))
            method = os.path.basename(os.path.dirname(os.path.dirname(os.path.dirname(d))))
            truth_path = f"{ROOT}/predict_split/ref_{n}/predictions/{method}/{study}/{ref}/{q}/{q}.obs.relabel.tsv"
            truth = pd.read_csv(truth_path, sep="\t", usecols=["cell_type", "family"], low_memory=False)
            if study != NEURON_STUDY and not truth["family"].isin([CTX, HIP]).any():
                continue
            p = pd.read_csv(probs, sep="\t")
            assert len(p) == len(truth), probs
            inputs[probs] = sha(probs)
            inputs[truth_path] = sha(truth_path)
            top = p.values.argmax(axis=1)
            pmax = p.values.max(axis=1)
            sub = p.columns.values[top]
            for c in CUTOFFS:
                pred = np.where(pmax > c, sub, "unknown") if c > 0 else sub
                rows.append(pd.DataFrame({"subsample_ref": n, "method": method, "study": study, "reference": ref,
                                          "cutoff": c, "query": q, "truth": truth["family"].values,
                                          "pred_family": pd.Series(pred).map(lambda s: sub2fam.get(s, s)).values,
                                          "cell_type": truth["cell_type"].values}))
    cells = pd.concat(rows, ignore_index=True)
    cells = cells[cells["cell_type"] != "author_unlabeled"]
    lp = tally(cells, "truth", "pred_family", keys)
    lp.to_csv(f"{OUTDIR}/leakage_probs.tsv", sep="\t", index=False)

    # 2. from score_split predicted_meta, and 3./4. label metrics
    pm_rows, lab_rows, f1_rows = [], [], []
    for tax in ("nosplit", "split"):
        for n in SIZES:
            for c in CUTOFFS:
                base = f"{ROOT}/score_{tax}/ref_{n}/cutoff_{c:g}"
                for f in sorted(glob.glob(f"{base}/*/*/*/*/label_transfer_metrics/*summary.scores.tsv.gz")):
                    parts = f[len(base) + 1:].split("/")
                    method = parts[0]
                    inputs[f] = sha(f)
                    s = pd.read_csv(f, sep="\t")
                    s = s[s["key"] == "family"]
                    if s.empty:
                        continue
                    first = s.iloc[0]
                    f1_rows.append({"taxonomy": tax, "subsample_ref": n, "method": method, "study": first["study"],
                                    "reference": first["reference"], "cutoff": c, "query": first["query"],
                                    "macro_f1": first["macro_f1"], "treatment": first.get("treatment")})
                    if tax == "split":
                        for _, r in s[s["label"].isin([CTX, HIP])].iterrows():
                            lab_rows.append({"subsample_ref": n, "method": method, "study": r["study"], "reference": r["reference"],
                                             "cutoff": c, "query": r["query"], "label": r["label"], "precision": r["precision"],
                                             "recall": r["recall"], "f1_score": r["f1_score"], "support": r["support"]})
                if tax == "split":
                    for f in sorted(glob.glob(f"{base}/*/*/*/*/predicted_meta/*.tsv.gz")):
                        parts = f[len(base) + 1:].split("/")
                        m = pd.read_csv(f, sep="\t", usecols=["family", "predicted_family"], low_memory=False)
                        if not m["family"].isin([CTX, HIP]).any():
                            continue
                        inputs[f] = sha(f)
                        pm_rows.append(m.assign(subsample_ref=n, method=parts[0], study=parts[1], reference=parts[2], cutoff=c))
    pm = pd.concat(pm_rows, ignore_index=True)
    ls = tally(pm, "family", "predicted_family", keys)
    cmp = ls.merge(lp, on=keys + ["truth_family"], suffixes=("", "_probs"), how="outer")
    for c in ("n", "cortical", "hippocampal", "unknown", "other"):
        cmp[f"diff_{c}"] = cmp[c] - cmp[f"{c}_probs"]
    cmp.to_csv(f"{OUTDIR}/leakage_scored.tsv", sep="\t", index=False)

    lab = pd.DataFrame(lab_rows)
    lab = lab[lab["support"] > 0]
    labs = lab.groupby(keys + ["label"]).agg(n_samples=("query", "size"), precision=("precision", "mean"),
                                             recall=("recall", "mean"), f1=("f1_score", "mean"),
                                             support=("support", "sum")).reset_index()
    labs.to_csv(f"{OUTDIR}/family_label_metrics.tsv", sep="\t", index=False)

    f1 = pd.DataFrame(f1_rows)
    f1.to_csv(f"{OUTDIR}/family_f1_per_query.tsv", sep="\t", index=False)
    f1s = f1.pivot_table(index=keys, columns="taxonomy", values="macro_f1", aggfunc="mean").reset_index()
    f1s["delta_split_minus_nosplit"] = f1s["split"] - f1s["nosplit"]
    f1s.to_csv(f"{OUTDIR}/family_macro_f1.tsv", sep="\t", index=False)

    # figure: leakage pooled over cells, and F1 of the true family (mean over samples, pooled over studies), for
    # the cortical studies (cortical truth) and GSE185454 (hippocampal truth)
    pooled = lp.groupby(["truth_family", "method", "reference", "subsample_ref", "cutoff"])[["hippocampal", "cortical", "n"]].sum().reset_index()
    pooled["leak"] = np.where(pooled["truth_family"] == CTX, pooled["hippocampal"], pooled["cortical"]) / pooled["n"]
    labs["f1_x_n"] = labs["f1"] * labs["n_samples"]
    f1p = labs.groupby(["label", "method", "reference", "subsample_ref", "cutoff"])[["f1_x_n", "n_samples"]].sum(min_count=1).reset_index()
    f1p["f1"] = f1p["f1_x_n"] / f1p["n_samples"]
    rows_ = [(pooled[pooled.truth_family == CTX], "leak", "cortical cells\ncalled hippocampal"),
             (f1p[f1p.label == CTX], "f1", "F1, cortical\nglutamatergic"),
             (pooled[pooled.truth_family == HIP], "leak", "hippocampal cells\ncalled cortical"),
             (f1p[f1p.label == HIP], "f1", "F1, hippocampal\nglutamatergic")]
    refs = sorted(pooled["reference"].unique())
    short = {r: r.replace("Single-cell_RNA-seq_for_all_cortical__hippocampal_regions_", "Yao ").replace(
        "An_integrated_transcriptomic_and_epigenomic_atlas_of_mouse_primary_motor_cortex_cell_types", "MOp atlas") for r in refs}
    colors = {"scvi_knn": "#1b9e77", "scvi_rf": "#d95f02", "seurat": "#7570b3"}
    plt.rcParams.update({"font.size": 18, "axes.titlesize": 20, "axes.labelsize": 18, "xtick.labelsize": 16, "ytick.labelsize": 16,
                         "axes.spines.top": False, "axes.spines.right": False})
    fig, axes = plt.subplots(len(rows_), len(refs), figsize=(4.5 * len(refs), 4 * len(rows_)), sharey=True, sharex=True)
    for i, (df, col_, lab_) in enumerate(rows_):
        for j, r in enumerate(refs):
            ax = axes[i, j]
            for meth, col in colors.items():
                for c, ls_ in ((0, "-"), (0.5, ":")):
                    d = df[(df.reference == r) & (df.method == meth) & (df.cutoff == c)].sort_values("subsample_ref")
                    ax.plot(d["subsample_ref"], d[col_], ls_, marker="o", ms=9, lw=2.5, color=col, label=f"{meth} cutoff {c:g}")
            ax.set_xscale("log")
            ax.set_xticks(SIZES, [str(s) for s in SIZES])
            ax.set_ylim(0, 1.02)
            if i == 0:
                ax.set_title(short[r])
            if j == 0:
                ax.set_ylabel(lab_)
                ax.text(-0.38, 1.0, "abcd"[i], transform=ax.transAxes, fontsize=24, fontweight="bold", va="top")
            if i == len(rows_) - 1:
                ax.set_xlabel("reference cells per subclass")
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=3, frameon=False)
    fig.tight_layout(rect=(0.02, 0.06, 1, 1))
    fig.savefig(f"{OUTDIR}/leakage_probs.png", dpi=200)

    # figure: per study x reference x subsample x method x cutoff, leakage against the true family's F1 (cortical
    # studies and GSE185454) and against family macro F1 (split, cortical studies)
    sc = pd.concat([lp[lp.truth_family == t].merge(labs[labs.label == t][keys + ["f1"]], on=keys) for t in (CTX, HIP)])
    sc["leak"] = np.where(sc["truth_family"] == CTX, sc["frac_pred_hippocampal"], sc["frac_pred_cortical"])
    sc = sc.merge(f1s[keys + ["split"]], on=keys).rename(columns={"split": "macro_f1_split"})
    sc.to_csv(f"{OUTDIR}/leakage_vs_f1.tsv", sep="\t", index=False)

    # GSE247339.1 (hippocampal formation): author labels neurons only "Neuron", so there is no excitatory truth.
    # Scoring collapses predictions to "Neuron", so use the probs argmax from step 1.
    nm = cells[(cells["study"] == NEURON_STUDY) & (cells["truth"] == "Neuron")].copy()
    cat = {CTX: "cortical", HIP: "hippocampal", "GABAergic": "GABAergic", "unknown": "unknown"}
    nm["pred"] = nm["pred_family"].map(lambda x: cat.get(x, "other"))
    nk = ["subsample_ref", "method", "reference", "cutoff"]
    nt = nm.groupby(nk + ["pred"]).size().unstack("pred", fill_value=0).reset_index()
    pcols = [p for p in ("cortical", "hippocampal", "GABAergic", "unknown", "other") if p in nt]
    nt["n"] = nt[pcols].sum(axis=1)
    for p in pcols:
        nt[f"frac_{p}"] = nt[p] / nt["n"]
    nt.to_csv(f"{OUTDIR}/neuron_only_hippocampal.tsv", sep="\t", index=False)
    fig, axes = plt.subplots(1, 4, figsize=(26, 8.5), sharey=True)
    filled = {0: True, 0.5: False}
    panels = [(CTX, "f1", "cortical cells called hippocampal", "F1 of the cells' own family"),
              (HIP, "f1", "hippocampal cells called cortical\n(MOp atlas: no hippocampal types, F1 undefined)", None),
              (CTX, "macro_f1_split", "cortical cells called hippocampal", "family macro F1 (split)")]
    for ax, (tf, ycol, xlab, ylab), letter in zip(axes, panels, "abc"):
        for meth, col in colors.items():
            for c, fill in filled.items():
                d = sc[(sc.truth_family == tf) & (sc.method == meth) & (sc.cutoff == c)]
                ax.scatter(d["leak"], d[ycol], s=110, facecolors=col if fill else "none", edgecolors=col,
                           linewidths=2, label=f"{meth} cutoff {c:g}")
        ax.set_title({"a": "cortical excitatory cells\n(L2/3-6 IT, L5 ET, CT, NP, L6b)\nGSE124952, GSE181021.2, GSE214244.1",
                      "b": "hippocampal excitatory cells\n(CA1, CA2, CA3, DG, SUB-ProS)\nGSE185454",
                      "c": "all cell families\n(macro F1 over every family)\nsame three cortical studies as a"}[letter], fontsize=17)
        ax.yaxis.set_tick_params(labelleft=True)
        if ylab:
            ax.set_ylabel(ylab)
        ax.set_xlabel(xlab)
        ax.set_ylim(0, 1.02)
        ax.set_xlim(-0.03, 1)
        ax.text(-0.18, 1.0, letter, transform=ax.transAxes, fontsize=24, fontweight="bold", va="top")
    # d: GSE247339.1 neurons, no excitatory truth
    ax = axes[3]
    for meth, col in colors.items():
        for c, fill in filled.items():
            d = nt[(nt.method == meth) & (nt.cutoff == c)]
            ax.scatter(d["frac_cortical"], d["frac_hippocampal"], s=110, facecolors=col if fill else "none", edgecolors=col, linewidths=2)
    ax.set_title(f"author \"Neuron\" cells, no excitatory truth\n(hippocampal formation)\n{NEURON_STUDY}", fontsize=17)
    ax.yaxis.set_tick_params(labelleft=True)
    ax.set_xlabel("called cortical excitatory")
    ax.set_ylabel("called hippocampal excitatory")
    ax.set_xlim(-0.03, 1)
    ax.text(-0.18, 1.0, "d", transform=ax.transAxes, fontsize=24, fontweight="bold", va="top")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=3, frameon=False)
    fig.tight_layout(rect=(0, 0.15, 1, 1))
    fig.savefig(f"{OUTDIR}/leakage_vs_f1.png", dpi=200)
    nrows_ = [("frac_cortical", "called cortical\nexcitatory"), ("frac_hippocampal", "called hippocampal\nexcitatory"),
              ("frac_GABAergic", "called GABAergic")]
    fig, axes = plt.subplots(len(nrows_), len(refs), figsize=(4.5 * len(refs), 4 * len(nrows_)), sharey=True, sharex=True)
    for i, (col_, lab_) in enumerate(nrows_):
        for j, r in enumerate(refs):
            ax = axes[i, j]
            for meth, col in colors.items():
                for c, ls_ in ((0, "-"), (0.5, ":")):
                    d = nt[(nt.reference == r) & (nt.method == meth) & (nt.cutoff == c)].sort_values("subsample_ref")
                    ax.plot(d["subsample_ref"], d[col_], ls_, marker="o", ms=9, lw=2.5, color=col, label=f"{meth} cutoff {c:g}")
            ax.set_xscale("log")
            ax.set_xticks(SIZES, [str(s) for s in SIZES])
            ax.set_ylim(0, 1.02)
            if i == 0:
                ax.set_title(short[r])
            if j == 0:
                ax.set_ylabel(lab_)
                ax.text(-0.38, 1.0, "abc"[i], transform=ax.transAxes, fontsize=24, fontweight="bold", va="top")
            if i == len(nrows_) - 1:
                ax.set_xlabel("reference cells per subclass")
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=3, frameon=False)
    fig.suptitle(f"{NEURON_STUDY} (hippocampal formation), {nm.groupby(nk).size().iloc[0]} author \"Neuron\" cells", fontsize=22)
    fig.tight_layout(rect=(0.02, 0.07, 1, 1))
    fig.savefig(f"{OUTDIR}/neuron_only_hippocampal.png", dpi=200)

    manifest = {"created": datetime.now(timezone.utc).isoformat(), "script": os.path.abspath(__file__),
                "data_version": "annotation-benchmark-mm-probs-2026-10-28 (predict main 7f62bc6; split branch split-glutamatergic-family 2d3ce91)",
                "outputs": {f: sha(f"{OUTDIR}/{f}") for f in ("leakage_probs.tsv", "leakage_scored.tsv", "family_label_metrics.tsv",
                                                              "family_macro_f1.tsv", "family_f1_per_query.tsv", "leakage_probs.png",
                                                              "leakage_vs_f1.tsv", "leakage_vs_f1.png",
                                                              "neuron_only_hippocampal.tsv", "neuron_only_hippocampal.png")},
                "n_inputs": len(inputs), "inputs_sha256": inputs}
    json.dump(manifest, open(f"{OUTDIR}/manifest.json", "w"), indent=1)
    print("done", len(inputs), "inputs")


if __name__ == "__main__":
    sys.exit(main())
