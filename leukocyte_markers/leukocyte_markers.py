"""Marker genes for the pipeline label "leukocyte" (CL:0000738; pools B cell, T cell, macrophage,
myeloid cell), which must separate leukocytes from microglia (a separate label) and other brain types.

Method follows the October marker check (sc-annotation-pipeline-rachel-dev, branch fix-markers,
marker_check/scripts/marker_eval.py): detection = fraction of nuclei with >0 counts. Differences:
author labels instead of predicted ones, and per sample then mean per study (no pooling of cells).

Per sample (Gemma author h5ad, all deposited cells), for every gene:
  leuk      = detection in author leukocytes (all leukocyte author types together; >= MIN_N nuclei)
  micro     = detection in author microglia (>= MIN_N nuclei)
  max_other = highest detection in any other author type with >= MIN_N nuclei
A sample enters a metric only if its group has >= MIN_N nuclei. Study value = mean over samples.
Overall value = mean of the three study means. score = leuk - max(micro, max_other).

Outputs (this folder):
  candidates_per_sample.tsv.gz  per sample x author type x candidate gene detection (with n)
  candidates_by_study.tsv    candidate genes: leuk / micro / max_other per study and overall
  genome_scan_top.tsv        top 40 genes by overall score among genes present in all studies
Usage: leukocyte_markers.py
"""
import glob, os, sys
from multiprocessing import Pool
import numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp

H5 = "/space/grp/rschwartz/rschwartz/get_gemma_data.nf/all_homo_sapiens_samples/h5ad"
OUT = os.path.dirname(os.path.abspath(__file__))
MIN_N = 10
LEUK = {"CMC": ["Immune"], "Mathys-2023": ["T cells", "CAMs"], "GSE174332": ["T_Cell"]}
MICRO = {"CMC": ["Micro"], "Mathys-2023": ["Mic P2RY12", "Mic TPT1", "Mic MKI67"], "GSE174332": ["Microglia"]}
CAND = ["PTPRC", "CD3E", "MS4A1", "CD247", "SKAP1", "CD163", "MRC1", "F13A1", "LYVE1", "CD74", "LYZ",
        # favoured in the October check (best_markers / literature_markers) or classic leukocyte genes
        "ITK", "GRAP2", "THEMIS", "BANK1", "FGR", "SIGLEC1", "MARCO", "CD2", "IL7R", "CCL5", "ETS1",
        "CD96", "PTPRC", "LCP2", "IKZF1", "CD69", "COLEC12", "LSP1", "EBF1", "IGKC"]
CAND = list(dict.fromkeys(CAND))


def one(path):
    study = path.split("/")[-2]
    a = ad.read_h5ad(path)
    X = sp.csr_matrix(a.X); X.data = (X.data > 0).astype(np.float32); X.eliminate_zeros()
    sym = a.var.feature_name.astype(str).values
    ct = a.obs.cell_type.astype(str).values
    grp = np.where(np.isin(ct, LEUK[study]), "__leuk", np.where(np.isin(ct, MICRO[study]), "__micro", ct))
    rows = {}
    for lab_arr in (ct, grp):
        cats = pd.Categorical(lab_arr)
        G = sp.csr_matrix((np.ones(len(cats), np.float32), (cats.codes, np.arange(len(cats)))),
                          shape=(len(cats.categories), len(cats)))
        n = np.asarray(G.sum(1)).ravel()
        f = pd.DataFrame((G @ X).toarray() / n[:, None], index=cats.categories, columns=sym)
        f = f.T.groupby(level=0).max().T  # duplicate symbols: keep max (as marker_eval.py)
        f.insert(0, "n", n.astype(int))
        for k in f.index:
            rows.setdefault(k, f.loc[k])
    tab = pd.DataFrame(rows).T
    sample = os.path.basename(path)[:-5]
    # candidate detail for every author type and group
    det = tab[["n"] + [g for g in CAND if g in tab.columns]].copy()
    det.index.name = "cell_type"
    det = det.reset_index().melt(id_vars=["cell_type", "n"], var_name="gene", value_name="detection")
    det.insert(0, "sample", sample); det.insert(0, "study", study)
    # per-gene summary for the genome scan
    big = tab[tab.n >= MIN_N].drop(columns="n")
    others = big.drop(index=[i for i in big.index if i.startswith("__") or i in LEUK[study] + MICRO[study]])
    s = pd.DataFrame({"leuk": big.loc["__leuk"] if "__leuk" in big.index else np.nan,
                      "micro": big.loc["__micro"] if "__micro" in big.index else np.nan,
                      "max_other": others.max() if len(others) else np.nan,
                      "max_other_type": others.idxmax() if len(others) else None})
    s.index.name = "gene"
    return study, sample, det, s


if __name__ == "__main__":
    files = sorted(f for s in LEUK for f in glob.glob(f"{H5}/{s}/*.h5ad"))
    print(len(files), "files", flush=True)
    dets, sums = [], {}
    with Pool(12) as p:
        for i, (study, sample, det, s) in enumerate(p.imap_unordered(one, files)):
            dets.append(det); sums.setdefault(study, []).append(s.assign(sample=sample))
            if i % 50 == 0: print(i, flush=True)
    det = pd.concat(dets).sort_values(["study", "sample", "cell_type", "gene"])
    det.round(4).to_csv(f"{OUT}/candidates_per_sample.tsv.gz", sep="\t", index=False, compression="gzip")

    # study means over samples (each metric over samples where that group has >= MIN_N nuclei)
    st = []
    for study, lst in sums.items():
        L = pd.concat(lst).reset_index()
        m = L.groupby("gene")[["leuk", "micro", "max_other"]].mean()
        m["n_samples_leuk"] = L.groupby("gene").leuk.count()
        m["n_samples_micro"] = L.groupby("gene").micro.count()
        m["max_other_type"] = L.groupby("gene").max_other_type.agg(lambda x: x.mode().iat[0] if x.notna().any() else None)
        st.append(m.assign(study=study).reset_index())
    st = pd.concat(st)
    st["score"] = st.leuk - st[["micro", "max_other"]].max(axis=1)
    wide = st.pivot(index="gene", columns="study", values=["leuk", "micro", "max_other", "score"])
    present = wide["leuk"].notna().all(axis=1) & wide["micro"].notna().all(axis=1)
    ov = pd.DataFrame({k: wide[k].mean(axis=1) for k in ["leuk", "micro", "max_other"]})
    ov["score"] = ov.leuk - ov[["micro", "max_other"]].max(axis=1)
    ov["worst_study_score"] = wide["score"].min(axis=1)
    ov["n_studies"] = wide["leuk"].notna().sum(axis=1)

    cand = st[st.gene.isin(CAND)].copy()
    cand = pd.concat([cand, ov.loc[ov.index.intersection(CAND)].reset_index().assign(study="overall")])
    cand.round(3).sort_values(["gene", "study"]).to_csv(f"{OUT}/candidates_by_study.tsv", sep="\t", index=False)

    top = ov[present].sort_values("score", ascending=False).head(40)
    top = top.join(wide["score"].add_prefix("score_"))
    top.round(3).to_csv(f"{OUT}/genome_scan_top.tsv", sep="\t")

    pd.set_option("display.width", 250)
    print(ov.loc[ov.index.intersection(CAND)].sort_values("score", ascending=False).round(3).to_string())
    print(top.round(3).to_string())
    n = det[det.cell_type.isin(["__leuk", "__micro"])].drop_duplicates(["study", "sample", "cell_type"])
    print(n.assign(ok=n.n >= MIN_N).groupby(["study", "cell_type"]).agg(samples=("ok", "size"), ok=("ok", "sum"), cells=("n", "sum")))
