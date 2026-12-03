#!/usr/bin/env python
"""Are GSE247339 author "NPC" cells neuroblast/IP-like (like the motor cortex atlas Prog/IP) or astrocyte-like stem cells?

Run: PYTHONNOUSERSITE=1 /home/rschwartz/anaconda3/envs/scanpyenv/bin/python npc_markers.py
Markers: share of cells with count > 0, for author NPC vs the same study's astrocytes, by study (GSE247339.1 hippocampal
formation, GSE247339.2 cerebral cortex) and treatment (TBI, T4, sham); all cells of every sample (no subsampling).
Reference: Prog/IP vs astrocytes in the motor cortex atlas 500-cell cache (census-map-fixes). Predictions: per-cell
calls for author Neural stem cell (= NPC) at threshold 0, all classifiers, references and sizes (score_split_allcutoffs).
Also precision and recall of Neural stem cell per configuration (precision_recall.tsv) and author labels of false positives
(false_positives.tsv). Writes markers.tsv, predictions.tsv, precision_recall.tsv, false_positives.tsv, manifest.json.
"""
import sys as _sys, pathlib as _pl; _sys.path.insert(0, str(_pl.Path(__file__).resolve().parents[1] / "lib"))
from bph_paths import NF_RESULTS, WORKSPACE  # noqa: E402  (config/paths.env)
import glob, hashlib, json
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime
from pathlib import Path
import anndata as ad, numpy as np, pandas as pd

HERE = Path(__file__).resolve().parent
Q = f"{WORKSPACE}/get_gemma_data.nf/study_names_mouse.txt_author_true_process_samples_true/h5ad"
REF = (f"{NF_RESULTS}/cache/refs/census-map-fixes/mus_musculus/2024-07-01/brain/dataset_id/"
       "sub_500/refs/An_integrated_transcriptomic_and_epigenomic_atlas_of_mouse_primary_motor_cortex_cell_types.h5ad")
PRED = f"{NF_RESULTS}/annotation-benchmark-mm-probs-2026-10-28/score_split_allcutoffs"
GENES = ["Dcx", "Sox11", "Dlx2", "Mki67", "Top2a", "Ascl1", "Egfr", "Sox2", "Nes", "Hopx", "Eomes", "Prox1", "Neurod1",
         "Aqp4", "Gfap", "Aldh1l1"]


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def detect(a, mask, names):
    X = a.X[np.where(mask)[0]]
    out = {}
    for g in GENES:
        i = np.where(names == g)[0]
        if len(i) == 0:
            out[g] = np.nan
            continue
        v = X[:, i[0]]
        v = v.toarray().ravel() if hasattr(v, "toarray") else np.asarray(v).ravel()
        out[g] = (v > 0).mean()
    return out


def read_query(f):
    a = ad.read_h5ad(f)
    names = np.asarray(a.var["feature_name"])
    study = Path(f).parent.name
    rows = []
    for lab in ["NPC", "Astrocyte"]:
        m = np.asarray(a.obs.cell_type == lab)
        if m.sum():
            rows.append({"source": study, "region": a.obs.region.iloc[0], "treatment": a.obs.treatment.iloc[0],
                         "label": lab, "n": int(m.sum()), **{g: v * m.sum() for g, v in detect(a, m, names).items()}})
    return rows


def main():
    files = sorted(glob.glob(f"{Q}/GSE247339.*/*.h5ad"))
    with ThreadPoolExecutor(8) as ex:
        rows = [r for rs in ex.map(read_query, files) for r in rs]
    d = pd.DataFrame(rows)
    out = []
    for keys in (["source", "region", "label"], ["source", "region", "treatment", "label"]):
        g = d.groupby(keys)
        s = g[GENES].sum().div(g.n.sum(), axis=0).assign(n=g.n.sum()).reset_index()
        out.append(s)
    r = ad.read_h5ad(REF)
    names = np.asarray(r.var["feature_name"])
    for lab, m in [("Prog/IP", r.obs.author_cell_type == "Prog/IP"), ("Astrocyte", r.obs.subclass == "Astrocyte")]:
        out.append(pd.DataFrame([{"source": "MOp atlas reference", "region": "primary motor cortex", "label": lab,
                                  "n": int(m.sum()), **detect(r, np.asarray(m), names)}]))
    mk = pd.concat(out, ignore_index=True)
    mk.round(3).to_csv(HERE / "markers.tsv", sep="\t", index=False)

    pf = sorted(glob.glob(f"{PRED}/ref_*/cutoff_0/*/GSE247339.*/*/*/predicted_meta/*.predictions.0.0.tsv.gz"))

    def rd(p):
        x = pd.read_csv(p, sep="\t", usecols=["subclass", "predicted_subclass"])
        x = x[(x.subclass == "Neural stem cell") | (x.predicted_subclass == "Neural stem cell")]
        q = Path(p).parts
        return x.assign(size=q[-8], method=q[-6], study=q[-5], reference=q[-4], sample=q[-3])
    with ThreadPoolExecutor(8) as ex:
        a = pd.concat(ex.map(rd, pf), ignore_index=True)
    # precision and recall of Neural stem cell (author NPC) per configuration, and author labels of false positives
    a["tp"] = (a.subclass == "Neural stem cell") & (a.predicted_subclass == "Neural stem cell")
    a["fn"] = (a.subclass == "Neural stem cell") & (a.predicted_subclass != "Neural stem cell")
    a["fp"] = (a.subclass != "Neural stem cell") & (a.predicted_subclass == "Neural stem cell")
    # per sample, then mean over the samples of each configuration (as in the manuscript's per-sample metrics);
    # a sample with no author NPC has no recall and one with no NPC prediction has no precision (left out of that mean)
    k = ["size", "method", "reference", "study"]
    s = a.groupby(k + ["sample"])[["tp", "fn", "fp"]].sum().reset_index()
    s["recall"] = s.tp / (s.tp + s.fn)
    s["precision"] = s.tp / (s.tp + s.fp)
    s.round(3).to_csv(HERE / "precision_recall_per_sample.tsv", sep="\t", index=False)
    m = s.groupby(k).agg(tp=("tp", "sum"), fn=("fn", "sum"), fp=("fp", "sum"), n_samples=("sample", "size"),
                         recall=("recall", "mean"), precision=("precision", "mean")).reset_index()
    m["deployed"] = (m["size"] == "ref_500") & (m.method == "scvi_rf") & (m.reference == "whole_cortex")
    m.round(3).to_csv(HERE / "precision_recall.tsv", sep="\t", index=False)
    fpc = (a[a.fp].groupby(k).subclass.value_counts().rename("n_cells").reset_index()
           .rename(columns={"subclass": "author_subclass"}))
    fpc.to_csv(HERE / "false_positives.tsv", sep="\t", index=False)
    c = a[a.subclass == "Neural stem cell"]
    pr = (c.groupby(["method", "reference", "study"]).predicted_subclass.value_counts(normalize=True)
          .rename("share").reset_index())
    pr = pr.merge(c.groupby(["method", "reference", "study"]).size().rename("n_cells").reset_index())
    pr.round(3).to_csv(HERE / "predictions.tsv", sep="\t", index=False)
    me = Path(__file__).resolve()
    h = hashlib.sha256()
    for f in files + pf:
        h.update(sha256(f).encode())
    json.dump({"script": str(me), "script_sha256": sha256(me),
               "data_version": "census 2024-07-01; GSE247339 Gemma h5ad (author labels); census-map-fixes MOp ref sub_500; "
                               "annotation-benchmark-mm-probs-2026-10-28 score_split_allcutoffs cutoff 0 (post Seurat 50 fix)",
               "timestamp": datetime.now().astimezone().isoformat(timespec="seconds"),
               "inputs_sha256": {f"{len(files)} query h5ad + {len(pf)} prediction files (sha256 of sha256s)": h.hexdigest(),
                                 REF: sha256(REF)},
               "outputs_sha256": {str(HERE / o): sha256(HERE / o) for o in ("markers.tsv", "predictions.tsv", "precision_recall.tsv", "precision_recall_per_sample.tsv", "false_positives.tsv")}},
              open(HERE / "manifest.json", "w"), indent=1)


if __name__ == "__main__":
    main()
