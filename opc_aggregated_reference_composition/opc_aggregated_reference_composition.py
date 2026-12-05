#!/usr/bin/env python
"""Does the Aggregated (whole_cortex) mouse reference carry Yao 2021 OPC-like cells under Oligodendrocyte,
and do they sit next to query author OPCs that the scVI classifiers call Oligodendrocyte?

Run: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python opc_aggregated_reference_composition.py

Part 1 (composition). Reads the cached Aggregated reference used by annotation-benchmark-mm-probs-2026-10-28
(git_branch census-map-fixes, census 2024-07-01, split dataset_id, sub_50/100/500) and joins Allen cluster labels
import sys as _sys, pathlib as _pl; _sys.path.insert(0, str(_pl.Path(__file__).resolve().parents[1] / "lib"))
from bph_paths import NF_RESULTS, WORKSPACE  # noqa: E402  (config/paths.env)
from the CELLxGENE author obs (observation_joinid, per dataset). OPC-like Yao clusters are 365_Oligo and 366_Oligo:
Allen cluster medians for the Yao 2021 CTX-HPF 10x taxonomy give them Pdgfra ~11, Cspg4 ~8 and Plp1/Mog/Mobp 0
(/space/grp/rschwartz/rschwartz/annotation-benchmark/validation/bloom_test/full/allen_yao2021/oligo_cluster_markers.tsv).

Part 2 (attribution). Uses saved scVI embeddings only: reference obsm['scvi'] from the cache h5ad and query
obsm['scvi'] from each run's MAP_QUERY *_processed.h5ad (located via predict/ref_*/queries symlinks). For author
OPCs we take their k=15 nearest reference cells (knn_n_neighbors=15, predict/conf/params.config; same Euclidean
metric as KNeighborsClassifier) and tabulate neighbour categories, split by the predicted subclass from
score_split_allcutoffs (cutoff 0) for scvi_rf and scvi_knn. Per sample (mean over cells), then mean per study, then
mean over studies; cells are never pooled across samples. We refit the distance-weighted kNN on the same
embeddings and report agreement with the saved scvi_knn predictions as a check that the embeddings match.
"""
import hashlib, json, subprocess, sys
from datetime import datetime
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from sklearn.neighbors import KNeighborsClassifier

HERE = Path(__file__).resolve().parent
RUN = Path(f"{NF_RESULTS}/annotation-benchmark-mm-probs-2026-10-28")
CACHE = Path(f"{NF_RESULTS}/cache/refs/census-map-fixes/mus_musculus/2024-07-01/brain/dataset_id")
AUTH = Path(f"{WORKSPACE}/annotation-benchmark/meta/author_cell_annotations/2024-07-01")
MARKERS = Path(f"{WORKSPACE}/annotation-benchmark/validation/bloom_test/full/allen_yao2021/oligo_cluster_markers.tsv")
SIZES = [50, 100, 500]
K = 15
OPC_LIKE = {"365_Oligo", "366_Oligo"}
SRC = {"Single-cell_RNA-seq_for_all_cortical__hippocampal_regions_10x": ("Yao 10x", "cluster_label"),
       "Single-cell_RNA-seq_for_all_cortical__hippocampal_regions_SMART-Seq_v4": ("Yao SMART", "cluster_label"),
       "An_integrated_transcriptomic_and_epigenomic_atlas_of_mouse_primary_motor_cortex_cell_types": ("MOp", "BICCN_cluster_label")}
CATS = ["Yao OPC-like Oligo", "Yao other Oligo", "MOp Oligo", "MOp OPC", "other"]
DATA_VERSION = ("census 2024-07-01; Aggregated (whole_cortex) reference cache census-map-fixes/dataset_id sub_50/100/500; "
                "subclass, cutoff 0; predictions annotation-benchmark-mm-probs-2026-10-28/score_split_allcutoffs")


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def author_clusters():
    out = []
    for ds, (src, col) in SRC.items():
        a = pd.read_csv(AUTH / f"{ds}.obs.tsv", sep="\t", usecols=["observation_joinid", col])
        assert a.observation_joinid.is_unique, ds
        out.append(a.rename(columns={col: "cluster"}).assign(new_dataset_title=ds))
    return pd.concat(out)


def load_ref(size, clusters):
    r = ad.read_h5ad(CACHE / f"sub_{size}/refs/whole_cortex.h5ad", backed="r")
    o = r.obs[["new_dataset_title", "observation_joinid", "author_cell_type", "subclass"]].copy()
    o["subclass"] = o.subclass.astype(str)
    o = o.reset_index(names="ref_cell").merge(clusters, on=["new_dataset_title", "observation_joinid"], how="left")
    assert len(o) == r.n_obs and o.cluster.notna().all(), f"cluster join failed sub_{size}"
    o["source"] = o.new_dataset_title.map({k: v[0] for k, v in SRC.items()}).fillna("other")
    yao = o.source.str.startswith("Yao")
    o["category"] = "other"
    o.loc[yao & (o.subclass == "Oligodendrocyte") & o.cluster.isin(OPC_LIKE), "category"] = "Yao OPC-like Oligo"
    o.loc[yao & (o.subclass == "Oligodendrocyte") & ~o.cluster.isin(OPC_LIKE), "category"] = "Yao other Oligo"
    o.loc[(o.source == "MOp") & (o.subclass == "Oligodendrocyte"), "category"] = "MOp Oligo"
    o.loc[(o.source == "MOp") & (o.subclass == "OPC"), "category"] = "MOp OPC"
    # subclass counts must match the run's published reference counts
    rc = pd.read_csv(RUN / f"refs_split/sub_{size}/whole_cortex.ref_counts.tsv", sep="\t")
    rc = rc[rc.key == "subclass"].set_index("label").ref_support
    assert (o.subclass.value_counts().sort_index() == rc.sort_index()).all(), f"ref counts differ sub_{size}"
    return o, np.asarray(r.obsm["scvi"])


def composition(size, o):
    rows, cl = [], []
    for lab in ["Oligodendrocyte", "OPC"]:
        x = o[o.subclass == lab]
        for src in ["Yao 10x", "Yao SMART", "MOp", "other"]:
            n = int((x.source == src).sum())
            rows.append({"subsample_ref": size, "subclass": lab, "source": src, "n_cells": n,
                         "share_of_label": n / len(x) if len(x) else np.nan})
        c = x.groupby(["source", "cluster"]).size().rename("n_cells").reset_index()
        c["share_within_source_label"] = c.n_cells / c.groupby("source").n_cells.transform("sum")
        c["opc_like"] = c.cluster.isin(OPC_LIKE)
        cl.append(c.assign(subsample_ref=size, subclass=lab))
    y = o[(o.subclass == "Oligodendrocyte") & o.source.str.startswith("Yao")]
    summ = {"subsample_ref": size, "n_oligo": int((o.subclass == "Oligodendrocyte").sum()),
            "n_oligo_yao": len(y), "n_oligo_yao_opc_like": int(y.cluster.isin(OPC_LIKE).sum()),
            "share_yao_oligo_opc_like": y.cluster.isin(OPC_LIKE).mean() if len(y) else np.nan,
            "share_all_oligo_opc_like": len(y[y.cluster.isin(OPC_LIKE)]) / int((o.subclass == "Oligodendrocyte").sum()),
            "n_opc": int((o.subclass == "OPC").sum()),
            "opc_sources": ";".join(sorted(o[o.subclass == "OPC"].source.unique())),
            "n_yao_cells_any_label_in_opc_like_clusters": int((o.source.str.startswith("Yao") & o.cluster.isin(OPC_LIKE)).sum())}
    return rows, pd.concat(cl), summ


def query_dirs(size):
    out = {}
    for f in (RUN / f"predict/ref_{size}/queries").glob("*_raw.h5ad"):
        p = f.resolve()
        out[f.name.replace("_raw.h5ad", "")] = p.with_name(p.name.replace("_raw.h5ad", "_processed.h5ad"))
    return out


def attribution(size, o, emb):
    knn = KNeighborsClassifier(n_neighbors=K, weights="distance").fit(emb, o.subclass.values)
    cat = o.category.values
    r = ad.read_h5ad(CACHE / f"sub_{size}/refs/whole_cortex.h5ad", backed="r")
    sub2fam = r.obs[["subclass", "family"]].astype(str).drop_duplicates().set_index("subclass").family
    assert sub2fam.index.is_unique
    qdirs = query_dirs(size)
    rows, checks, inputs = [], [], []
    for method in ["scvi_rf", "scvi_knn"]:
        base = RUN / f"score_split_allcutoffs/ref_{size}/cutoff_0/{method}"
        for f in sorted(base.glob("*/whole_cortex/*/predicted_meta/*.predictions.0.0.tsv.gz")):
            study, query = f.parts[-5], f.parts[-3]
            p = pd.read_csv(f, sep="\t", usecols=["cell_id", "joinid", "subclass", "predicted_subclass"])
            inputs.append(f)
            if not (p.subclass == "OPC").any():
                continue
            q = ad.read_h5ad(qdirs[query], backed="r")
            assert (q.obs.joinid.astype(int).values == p.joinid.astype(int).values).all(), f"cell order {f}"
            assert (q.obs.cell_id.astype(str).values == p.cell_id.astype(str).values).all(), f"cell ids {f}"
            inputs.append(qdirs[query])
            m = (p.subclass == "OPC").values
            qe = np.asarray(q.obsm["scvi"])[m]
            _, idx = knn.kneighbors(qe)
            refit = knn.predict(qe)
            pred = p.predicted_subclass.astype(str).values[m]
            if method == "scvi_knn":
                # the scorer reports predicted_family in predicted_subclass for author OPCs (map_valid_labels)
                # the cache family is unsplit; the scorer splits Glutamatergic into cortical/hippocampal
                fam = pd.Series(refit).map(sub2fam).values
                predu = pd.Series(pred).replace({"Cortical glutamatergic": "Glutamatergic",
                                                 "Hippocampal glutamatergic": "Glutamatergic"}).values
                checks.append({"subsample_ref": size, "study": study, "query": query, "n_author_opc": int(m.sum()),
                               "refit_subclass": ";".join(refit), "saved_predicted": ";".join(pred),
                               "agree_refit_vs_saved": float(((refit == pred) | (fam == predu)).mean())})
            share = np.stack([(cat[idx] == c).mean(1) for c in CATS], 1)
            for grp, sel in [("predicted Oligodendrocyte", pred == "Oligodendrocyte"), ("predicted OPC", pred == "OPC"),
                             ("all author OPC", np.ones_like(pred, bool))]:
                if sel.sum() == 0:
                    continue
                rows.append({"subsample_ref": size, "method": method, "study": study, "query": query, "group": grp,
                             "n_cells": int(sel.sum()), **dict(zip(CATS, share[sel].mean(0)))})
    return rows, checks, inputs


def summarise(d, by):
    s = d.groupby(by + ["study"])[CATS].mean()
    g = s.groupby(by)[CATS]
    out = g.mean().add_suffix("_mean").join(g.min().add_suffix("_min_study")).join(g.max().add_suffix("_max_study"))
    out["n_studies"] = s.groupby(by).size()
    out["n_samples"] = d.groupby(by)["query"].nunique()
    out["n_cells"] = d.groupby(by)["n_cells"].sum()
    return out.reset_index()


def main():
    clusters = author_clusters()
    comp, cl, summ, att, chk, inputs = [], [], [], [], [], []
    for size in SIZES:
        o, emb = load_ref(size, clusters)
        r, c, s = composition(size, o)
        comp += r; cl.append(c); summ.append(s)
        a, k, i = attribution(size, o, emb)
        att += a; chk += k; inputs += i
        inputs.append(CACHE / f"sub_{size}/refs/whole_cortex.h5ad")
        print(f"sub_{size}: done", file=sys.stderr)
    out = {"composition_by_source.tsv": pd.DataFrame(comp),
           "reference_clusters.tsv": pd.concat(cl)[["subsample_ref", "subclass", "source", "cluster", "opc_like",
                                                     "n_cells", "share_within_source_label"]]
                                      .sort_values(["subsample_ref", "subclass", "source", "n_cells"], ascending=[1, 1, 1, 0]),
           "composition_summary.tsv": pd.DataFrame(summ)}
    d = pd.DataFrame(att)
    out["neighbours_per_sample.tsv.gz"] = d
    out["neighbours_summary.tsv"] = summarise(d, ["subsample_ref", "method", "group"])
    out["knn_refit_check.tsv"] = pd.DataFrame(chk)
    for name, df in out.items():
        df.round(4).to_csv(HERE / name, sep="\t", index=False)

    h = hashlib.sha256()
    for f in sorted(set(map(str, inputs))):
        h.update(sha256(f).encode())
    named = [MARKERS] + [AUTH / f"{ds}.obs.tsv" for ds in SRC] + \
            [RUN / f"refs_split/sub_{s}/whole_cortex.ref_counts.tsv" for s in SIZES]
    me = Path(__file__).resolve()
    commit = subprocess.run(["git", "-C", str(HERE.parent), "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
    json.dump({"script": str(me), "script_sha256": sha256(me), "git_commit": commit, "data_version": DATA_VERSION,
               "timestamp": datetime.now().astimezone().isoformat(timespec="seconds"),
               "k_neighbours": K, "opc_like_clusters": sorted(OPC_LIKE),
               "inputs_sha256": {**{str(f): sha256(f) for f in named},
                                 f"{len(set(map(str, inputs)))} files: Aggregated reference h5ad (sub_50/100/500), "
                                 "whole_cortex scvi_rf/scvi_knn cutoff_0 predictions and MAP_QUERY *_processed.h5ad "
                                 "(sha256 of their sorted sha256s)": h.hexdigest()},
               "outputs_sha256": {str(HERE / n): sha256(HERE / n) for n in out}},
              open(HERE / "manifest.json", "w"), indent=1)


if __name__ == "__main__":
    main()
