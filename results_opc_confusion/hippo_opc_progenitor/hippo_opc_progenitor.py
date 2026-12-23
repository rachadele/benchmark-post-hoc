#!/usr/bin/env python
"""Marker expression of mouse author OPCs called Neural stem cell (neural progenitor), and of reference Prog/IP cells.

Run: $CONDA_ENVS/scanpyenv/bin/python -I hippo_opc_progenitor.py   (existing outputs only, no pipeline rerun)
Primary setting: scvi_rf, reference size 500, Aggregated reference (whole_cortex), cutoff 0. The other classifiers and
the Motor Cortex Atlas reference are in sensitivity.tsv. For each cell: counts per 10,000 (CP10k) and detection (count > 0).
Values are averaged over cells within a sample, over samples within a study x region, then summarised over studies.
Reference cells are averaged within donor. Cells are never pooled across samples or donors.
"""
import hashlib, json, sys
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime
from pathlib import Path
import anndata as ad, h5py, numpy as np, pandas as pd, scipy.sparse as sp
from scipy.stats import wilcoxon

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent.parent / "lib"))
from bph_paths import NF_RESULTS, WORKSPACE  # noqa: E402
RUN = Path(NF_RESULTS) / "mus_musculus_region_split_refs_20studies_cap100_2026-12-18"
QDIR, SDIR = RUN / "predict/ref_500/queries", RUN / "score_allcutoffs/ref_500/cutoff_0"
MOP = "An_integrated_transcriptomic_and_epigenomic_atlas_of_mouse_primary_motor_cortex_cell_types"
REF = Path(NF_RESULTS) / f"cache/refs/mouse_refs_region_split_2026-12-18/mus_musculus/2024-07-01/brain/dataset_id/sub_500/refs/{MOP}.obs.tsv"
# full atlas: raw counts of all genes (the reference cache is gene-filtered and lacks Eomes) and donor_id
ATLAS = Path(WORKSPACE) / f"annotation-benchmark/meta/author_cell_annotations/2024-07-01/{MOP}.h5ad"
REGION = HERE.parent.parent / "mouse_20study_update/mouse_region_split/validation/sample_region_assignment.tsv"
PROG, OPC = ["Mki67", "Top2a", "Sox11", "Dcx", "Eomes"], ["Pdgfra", "Cspg4", "Olig2"]
GENES = PROG + OPC
NSC = "Neural stem cell"
METHODS, REFS = ["scvi_rf", "scvi_knn", "seurat"], {"whole_cortex": "Aggregated", MOP: "Motor Cortex Atlas"}
VAL = [f"cp10k_{g}" for g in GENES] + [f"det_{g}" for g in GENES] + ["cp10k_progenitor", "cp10k_opc", "total_counts"]


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def expr(a):
    names = a.var["feature_name"].astype(str).to_numpy()
    X = a.X.tocsr() if hasattr(a.X, "tocsr") else np.asarray(a.X)
    tot = np.asarray(X.sum(1)).ravel()
    out = {}
    for g in GENES:
        i = np.where(names == g)[0]
        assert len(i) == 1, (g, len(i))
        v = X[:, i[0]]
        v = v.toarray().ravel() if hasattr(v, "toarray") else np.asarray(v).ravel()
        out[f"cp10k_{g}"], out[f"det_{g}"] = v / tot * 1e4, (v > 0).astype(float)
    d = pd.DataFrame(out)
    d["cp10k_progenitor"] = d[[f"cp10k_{g}" for g in PROG]].mean(axis=1)
    d["cp10k_opc"] = d[[f"cp10k_{g}" for g in OPC]].mean(axis=1)
    d["total_counts"] = tot
    return d


def read_sample(r):
    qf = QDIR / f"{r['query']}_raw.h5ad"
    a = ad.read_h5ad(qf)
    e = expr(a)
    e.insert(0, "cell_id", a.obs["cell_id"].astype(str).to_numpy())
    assert e.cell_id.is_unique, qf
    res, used = [], [qf]
    for m in METHODS:
        for ref in REFS:
            f = SDIR / m / r["study"] / ref / r["query"] / "predicted_meta" / f"{r['query']}_{ref}.predictions.0.0.tsv.gz"
            p = pd.read_csv(f, sep="\t", usecols=["cell_id", "subclass", "predicted_subclass", "confidence"], dtype={"cell_id": str})
            assert set(p.cell_id) <= set(e.cell_id) and p.cell_id.is_unique, f
            used.append(f)
            x = p[(p.subclass.isin(["OPC", NSC])) | (p.predicted_subclass == NSC)].merge(e, on="cell_id")
            res.append(x.assign(method=m, reference=REFS[ref], study=r["study"], query=r["query"], region=r["query_region"]))
    return pd.concat(res), used


def read_atlas(o):
    """raw counts of the reference cells in o, read row by row from the full atlas"""
    with h5py.File(ATLAS, "r") as h:
        col = lambda n: n["categories"].asstr()[:][n["codes"][:]] if hasattr(n, "keys") else n.asstr()[:]
        pos = pd.Series(np.arange(h["obs/observation_joinid"].shape[0] if hasattr(h["obs/observation_joinid"], "shape") else len(h["obs/observation_joinid/codes"])),
                        index=col(h["obs/observation_joinid"])).loc[o.observation_joinid].to_numpy()
        assert len(pos) == len(o)
        donor, lab = col(h["obs/donor_id"])[pos], col(h["obs/BICCN_subclass_label"])[pos]
        assert (lab == o.author_cell_type.to_numpy()).all()
        g, ptr = h["raw/X"], h["raw/X/indptr"][:]
        sl = [slice(ptr[i], ptr[i + 1]) for i in pos]
        X = sp.csr_matrix((np.concatenate([g["data"][k] for k in sl]), np.concatenate([g["indices"][k] for k in sl]),
                           np.r_[0, np.cumsum([k.stop - k.start for k in sl])]), shape=(len(pos), h["raw/var/_index"].shape[0]))
        assert np.allclose(X.data, np.round(X.data))
        obs = pd.DataFrame({"subclass": o.subclass.to_numpy(), "donor_id": donor}, index=o.observation_joinid.to_numpy())
        return ad.AnnData(X, obs=obs, var=pd.DataFrame({"feature_name": col(h["raw/var/feature_name"])}, index=h["raw/var/_index"].asstr()[:]))


def main():
    A = pd.read_csv(REGION, sep="\t", dtype=str)
    A = A[A.query_region.isin(["cortex", "hippocampus"])]
    with ProcessPoolExecutor(12) as ex:
        got = list(ex.map(read_sample, A.to_dict("records")))
    d = pd.concat([g[0] for g in got], ignore_index=True)
    inputs = [f for g in got for f in g[1]]

    # author labels of all cells called neural progenitor
    n = d[d.predicted_subclass == NSC]
    c = n.groupby(["method", "reference", "region", "study", "subclass"]).size().rename("n_cells").reset_index()
    c["prop_of_study_progenitor_calls"] = c.n_cells / c.groupby(["method", "reference", "region", "study"]).n_cells.transform("sum")
    c.rename(columns={"subclass": "author_subclass"}).round(3).to_csv(HERE / "progenitor_calls_by_author_label.tsv", sep="\t", index=False)

    d["group"] = np.select([(d.subclass == "OPC") & (d.predicted_subclass == NSC), (d.subclass == "OPC") & (d.predicted_subclass == "OPC"),
                            d.subclass == NSC], ["author OPC, called progenitor", "author OPC, called OPC", "author progenitor"], "")
    k = ["method", "reference", "region", "study", "group"]
    e = d[d.group != ""]
    s = e.groupby(k + ["query"])[VAL + ["confidence"]].mean().join(e.groupby(k + ["query"]).size().rename("n_cells")).reset_index()
    prim = (s.method == "scvi_rf") & (s.reference == "Aggregated")
    s[prim].round(4).to_csv(HERE / "per_sample.tsv", sep="\t", index=False)
    st = s.groupby(k)[VAL + ["confidence"]].mean().join(s.groupby(k).agg(n_samples=("query", "nunique"), n_cells=("n_cells", "sum"))).reset_index()
    st[(st.method == "scvi_rf") & (st.reference == "Aggregated")].round(4).to_csv(HERE / "per_study.tsv", sep="\t", index=False)
    kk = ["method", "reference", "region", "group"]
    su = st.groupby(kk)[VAL + ["confidence"]].mean().join(st.groupby(kk).agg(n_studies=("study", "nunique"), n_samples=("n_samples", "sum"), n_cells=("n_cells", "sum"))).reset_index()
    su[(su.method == "scvi_rf") & (su.reference == "Aggregated")].round(4).to_csv(HERE / "summary.tsv", sep="\t", index=False)
    su.round(4).to_csv(HERE / "sensitivity.tsv", sep="\t", index=False)

    # within-sample difference, called progenitor minus called OPC, samples holding both groups
    rows = []
    for (region, study), g in s[prim].groupby(["region", "study"]):
        P = g.pivot(index="query", columns="group")
        if "author OPC, called progenitor" not in g.group.values or "author OPC, called OPC" not in g.group.values:
            continue
        for v in VAL:
            x = (P[(v, "author OPC, called progenitor")] - P[(v, "author OPC, called OPC")]).dropna()
            if len(x):
                rows.append(dict(region=region, study=study, value=v, n_paired_samples=len(x), mean_difference=x.mean(), median_difference=x.median(),
                                 wilcoxon_p=wilcoxon(x).pvalue if len(x) >= 6 and (x != 0).any() else np.nan))
    pd.DataFrame(rows).round(5).to_csv(HERE / "paired_within_sample.tsv", sep="\t", index=False)

    # reference, per donor (10x v3 nuclei: the only assay with Prog/IP cells)
    o = pd.read_csv(REF, sep="\t", dtype=str)
    o = o[(o.suspension_type == "nucleus") & (o.assay == "10x 3' v3") & o.subclass.isin([NSC, "OPC", "Astrocyte"])]
    r = read_atlas(o)
    x = expr(r).assign(donor_id=r.obs.donor_id.to_numpy())
    x["group"] = r.obs.subclass.astype(str).replace({NSC: "Prog/IP"}).to_numpy()
    rd = x.groupby(["group", "donor_id"])[VAL].mean().join(x.groupby(["group", "donor_id"]).size().rename("n_cells")).reset_index()
    rd.round(4).to_csv(HERE / "reference_per_donor.tsv", sep="\t", index=False)
    rs = rd.groupby("group")[VAL].mean().join(rd.groupby("group").agg(n_donors=("donor_id", "nunique"), n_cells=("n_cells", "sum"))).reset_index()
    rs.round(4).to_csv(HERE / "reference_summary.tsv", sep="\t", index=False)

    me = Path(__file__).resolve()
    with ProcessPoolExecutor(12) as ex:
        hs = list(ex.map(sha256, inputs, chunksize=20))
    outs = ["progenitor_calls_by_author_label.tsv", "per_sample.tsv", "per_study.tsv", "summary.tsv", "sensitivity.tsv",
            "paired_within_sample.tsv", "reference_per_donor.tsv", "reference_summary.tsv"]
    json.dump({"script": str(me), "script_sha256": sha256(me),
               "data_version": f"census 2024-07-01; {RUN.name}; cutoff 0; ref_500; 100 cells per query sample",
               "timestamp": datetime.now().astimezone().isoformat(timespec="seconds"),
               "ingest_timestamps": {str(p): datetime.fromtimestamp(Path(p).stat().st_mtime).astimezone().isoformat(timespec="seconds") for p in (QDIR, REF, ATLAS, REGION)},
               "inputs_sha256": {f"{QDIR} and {SDIR} ({len(inputs)} files; sha256 of their sha256s)": hashlib.sha256("".join(hs).encode()).hexdigest(),
                                 **{str(p): sha256(p) for p in (REF, ATLAS, REGION)}},
               "outputs_sha256": {str(HERE / o): sha256(HERE / o) for o in outs}}, open(HERE / "manifest.json", "w"), indent=1)


if __name__ == "__main__":
    main()
