#!/usr/bin/env python
"""Across cell types: study-level F1 against query prevalence and reference size (candidate for sc-manuscript Figure S3G).

Run: PYTHONNOUSERSITE=1 /home/rschwartz/anaconda3/envs/scanpyenv/bin/python f1_vs_prevalence.py
Inputs: label_results.tsv.gz of the paper runs (human homo_sapiens_three_classifier_cmc_only, mouse mus_musculus_split_taxonomy;
the mouse dir falls back to gap_false.stale_seurat_ref50_* while the Seurat 50-cell rerun is pending, and the manifest records which).
Rows: subclass key, cutoff 0, support > 0 and ref_support > 0, F1 not NaN. F1 per type: mean over samples within study x
configuration (classifier, reference, reference size), mean over configurations within study, mean over studies (Figure 3).
Predictors per type:
  median_share       median over samples containing the type of its share of the sample's labelled cells (100-cell query subsample)
  mean_share_all     mean share over all samples (zeros included)
  total_query_cells  author-labelled cells of the type summed over samples (subsampled queries)
  ref_pool_cells     Census 2024-07-01 cells of the type in the reference datasets before subsampling (any level of the census map)
  n_refs             individual references (aggregated "whole cortex" excluded) with ref_support > 0
Variants: all (pooled classifiers), each classifier, and for mouse no_seurat50 (Seurat at 50 reference cells dropped).
Outputs: celltype_f1_predictors.tsv, spearman.tsv, fig_f1_vs_prevalence.png, fig_layout_qa.json, manifest.json.
"""
import sys as _sys, pathlib as _pl; _sys.path.insert(0, str(_pl.Path(__file__).resolve().parents[1] / "lib"))
from bph_paths import WORKSPACE  # noqa: E402  (config/paths.env)
import datetime, glob, hashlib, json, os, sys
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

HERE = os.path.dirname(os.path.abspath(__file__))
BPH = os.path.dirname(HERE)
ROOT = WORKSPACE
ESN = f"{ROOT}/evaluation_summary.nf/2024-07-01"
AB = f"{ROOT}/annotation-benchmark"
LR = "100/dataset_id/SCT/gap_false{}/aggregated_results/files/label_results.tsv.gz"
COLS = ["query", "study", "reference", "label", "f1_score", "support", "ref_support", "key", "cutoff", "method", "subsample_ref"]
CENSUS = {"homo_sapiens": f"{AB}/meta/census_map/census_terms_homo_sapiens_2024-07-01.tsv",
          "mus_musculus": f"{AB}/meta/census_info/2024-07-01/mus_musculus_cell_type_info.tsv"}
MAPS = {"homo_sapiens": f"{AB}/meta/census_map_human.tsv", "mus_musculus": f"{AB}/meta/census_map_mouse_author.tsv"}
WC500 = f"{AB}/data/refs_scvi/{{org}}/2024-07-01/brain/dataset_id/sub_500/refs/whole_cortex.ref_counts.tsv"
MOUSE_REF_DATASETS = ["Single-cell RNA-seq for all cortical & hippocampal regions (10x)",
                      "Single-cell RNA-seq for all cortical & hippocampal regions (SMART-Seq v4)",
                      "An integrated transcriptomic and epigenomic atlas of mouse primary motor cortex cell types"]
LEVELS = ["subclass", "class", "family", "global"]
PRED = ["median_share", "mean_share_all", "total_query_cells", "ref_pool_cells", "n_refs"]


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()


def label_results(org):
    run = {"homo_sapiens": f"{ESN}/homo_sapiens_three_classifier_cmc_only_relabel_2026-11-20", "mus_musculus": f"{ESN}/mus_musculus_split_taxonomy"}[org]
    p = f"{run}/{LR.format('')}"
    if os.path.exists(p):
        return p, "current"
    stale = sorted(glob.glob(f"{run}/{LR.format('.stale_seurat_ref50_*')}"))
    if not stale:
        sys.exit(f"no label_results for {org}")
    return stale[-1], "stale_seurat_ref50"


def ref_pool(org):
    """Census cells per benchmark label before subsampling: a cell counts for every level its term maps to
    (the benchmark flattens ref_support across keys the same way)."""
    m = pd.read_csv(MAPS[org], sep="\t")
    if org == "homo_sapiens":
        c = pd.read_csv(CENSUS[org], sep="\t").merge(m, on="cell_type")
        n = "n_cells"
    else:
        c = pd.read_csv(CENSUS[org], sep="\t")
        c = c[c.dataset_title.isin(MOUSE_REF_DATASETS)].merge(m, on="author_cell_type")
        n = "count"
    c = c.reset_index(drop=True)
    long = pd.concat([c.assign(label=c[lv])[["label", n] + LEVELS] for lv in LEVELS])
    long = long.loc[~long.reset_index().duplicated(subset=["index", "label"]).values]  # a term counts once per label
    return long.groupby("label")[n].sum().rename("ref_pool_cells")


def f1_by_type(d):
    st = d.groupby(["label", "study", "method", "reference", "subsample_ref"]).f1_score.mean()
    st = st.groupby(["label", "study"]).mean()
    return st.groupby("label").agg(["mean", "size"]).rename(columns={"mean": "f1", "size": "n_studies"})


def main():
    rows, types, inputs, mouse_src = [], [], {}, None
    for org in ["homo_sapiens", "mus_musculus"]:
        path, src = label_results(org)
        if org == "mus_musculus":
            mouse_src = src
        inputs[path] = {"sha256": sha(path), "mtime": datetime.datetime.fromtimestamp(os.path.getmtime(path)).isoformat()}
        for p in (CENSUS[org], MAPS[org], WC500.format(org=org)):
            inputs[p] = {"sha256": sha(p)}
        d = pd.read_csv(path, sep="\t", usecols=COLS)
        d = d[(d.key == "subclass") & (d.cutoff == 0)]
        d["study"] = d.study.str.split().str[0]
        # query prevalence from every row (labels the reference lacks still count toward the sample)
        q = d[d.support > 0].copy()
        q["share"] = q.support / q.groupby(["query", "reference", "method", "subsample_ref"]).support.transform("sum")
        qs = q.groupby(["query", "label"]).agg(share=("share", "median"), support=("support", "median")).reset_index()
        n_samples = q["query"].nunique()
        prev = qs.groupby("label").agg(median_share=("share", "median"), total_query_cells=("support", "sum"),
                                       n_samples=("query", "nunique"))
        prev["mean_share_all"] = qs.groupby("label").share.sum() / n_samples
        nref = d[(d.ref_support > 0) & (d.reference != "whole cortex")].groupby("label").reference.nunique().rename("n_refs")
        pool = ref_pool(org)
        # check: where the pool is under 500, the sub_500 whole-cortex reference should hold all of it
        wc = pd.read_csv(WC500.format(org=org), sep="\t")
        wc = wc[wc.key == "subclass"].set_index("label").ref_support
        chk = pd.concat([pool, wc.rename("wc500")], axis=1).dropna()
        bad = chk[(chk.ref_pool_cells < 500) & (chk.ref_pool_cells != chk.wc500)]
        if len(bad):
            print(f"WARNING {org}: pool < 500 but whole-cortex sub_500 differs:\n{bad}", file=sys.stderr)
        e = d[(d.support > 0) & (d.ref_support > 0)].dropna(subset=["f1_score"])
        variants = {"all": e, **{m: e[e.method == m] for m in sorted(e.method.unique())}}
        if org == "mus_musculus":
            variants["no_seurat50"] = e[~((e.method == "seurat") & (e.subsample_ref == 50))]
        for v, ev in variants.items():
            t = f1_by_type(ev).join(prev).join(nref).join(pool)
            t["n_refs"] = t.n_refs.fillna(0).astype(int)
            t["coarse"] = ~t.index.isin(pd.read_csv(MAPS[org], sep="\t").subclass.unique())
            t = t.reset_index().assign(organism=org, variant=v)
            types.append(t)
            for pred in PRED:
                for subset, tt in [("all_types", t), ("subclass_only", t[~t.coarse])]:
                    x = tt.dropna(subset=[pred, "f1"])
                    r, p = spearmanr(x[pred], x.f1) if len(x) > 2 else (np.nan, np.nan)
                    rows.append(dict(organism=org, variant=v, types=subset, predictor=pred, n_types=len(x),
                                     rho=round(r, 3), p=p, provisional=(org == "mus_musculus" and src != "current")))
    types = pd.concat(types)
    cols = ["organism", "variant", "label", "coarse", "f1", "n_studies"] + ["n_samples"] + PRED
    types[cols].to_csv(f"{HERE}/celltype_f1_predictors.tsv", sep="\t", index=False, float_format="%.5g")
    rho = pd.DataFrame(rows)
    rho.to_csv(f"{HERE}/spearman.tsv", sep="\t", index=False)
    plot(types, rho, mouse_src)
    outs = ["celltype_f1_predictors.tsv", "spearman.tsv", "fig_f1_vs_prevalence.png"]
    json.dump({"script": "f1_vs_prevalence/f1_vs_prevalence.py", "script_sha256": sha(os.path.abspath(__file__)),
               "data_version": "census 2024-07-01", "mouse_label_results": mouse_src,
               "run_at": datetime.datetime.now().astimezone().isoformat(timespec="seconds"),
               "inputs": inputs, "outputs": {o: sha(f"{HERE}/{o}") for o in outs}},
              open(f"{HERE}/manifest.json", "w"), indent=1)
    print(rho[rho.variant.isin(["all", "no_seurat50"])].to_string())


def plot(types, rho, mouse_src):
    sys.path.insert(0, BPH)
    import figstyle as fs
    import matplotlib.pyplot as plt
    panels = [("median_share", "Median share of sample", True), ("ref_pool_cells", "Reference cells (Census)", True),
              ("n_refs", "References with type", False)]
    names = {"homo_sapiens": "Human", "mus_musculus": "Mouse" + ("" if mouse_src == "current" else " (provisional)")}
    fig, axes = plt.subplots(1, 3, figsize=(fs.FULL_W, 3.0), sharey=True)
    fig.subplots_adjust(left=0.1, right=0.98, bottom=0.2, top=0.8, wspace=0.14)
    t = types[types.variant == "all"]
    for j, (pred, xl, logx) in enumerate(panels):
        ax = axes[j]
        lines = []
        for org in ["homo_sapiens", "mus_musculus"]:
            x = t[t.organism == org]
            ax.scatter(x[pred], x.f1, s=16, color=fs.ORGANISM_COLORS[org], alpha=0.8, lw=0, label=names[org])
            r = rho[(rho.organism == org) & (rho.variant == "all") & (rho.types == "all_types") & (rho.predictor == pred)].iloc[0]
            lines.append((f"{names[org].split()[0]} ρ = {r.rho:.2f}, P = {r.p:.2g}", fs.ORGANISM_COLORS[org]))
        if logx:
            ax.set_xscale("log")
        else:
            ax.set_xticks(range(0, int(t[pred].max()) + 1, 2))
        ax.set_xlabel(xl)
        for k, (s, c) in enumerate(lines):
            ax.text(0.0, 1.03 + 0.11 * k, s, transform=ax.transAxes, color=c, fontsize=fs.TXT, va="bottom")
        fs.letter(fig, ax.get_position().x0 * fs.FULL_W - 0.42, 3.0, "ABC"[j])
    axes[0].set_ylabel("Mean study F1")
    axes[0].set_ylim(0, 1.02)
    fs.save(fig, f"{HERE}/fig_f1_vs_prevalence.png", f"{HERE}/fig_layout_qa.json")


if __name__ == "__main__":
    main()
