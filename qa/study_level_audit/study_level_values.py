#!/usr/bin/env python3
"""Study-level equivalents of the summary numbers in sc-manuscript (manuscript.md, supplement.md).

Rule: average samples within each study first (per setting), then average settings within the study as the
sentence implies, then report mean +/- SD across studies (SD with ddof=1). For pooled-cell percentages,
cells are pooled within a sample, samples averaged within the study, then studies averaged. Shares of a
label's calls (Note 6) are pooled within study because many samples have no calls of the label.

Run (tmux, ~10 min): PYTHONNOUSERSITE=1 $CONDA_ENVS/scanpyenv/bin/python study_level_values.py
Writes study_level_values.tsv and manifest.json next to this script. --ref_size N (default 100) sets the reference
cells per type of the Note 6 shares (F) and the Note 7 overall and per-classifier hippocampal rates (D); for N != 100
the outputs are study_level_values_ref<N>.tsv and manifest_ref<N>.json. Other blocks do not depend on it.
"""
import sys as _sys, pathlib as _pl; _sys.path.insert(0, str(_pl.Path(__file__).resolve().parents[2] / "lib"))
from bph_paths import NF_RESULTS, REPO_ROOT, WORKSPACE  # noqa: E402  (config/paths.env)
import argparse
import glob
import hashlib
import json
import os
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
_ap = argparse.ArgumentParser()
_ap.add_argument("--ref_size", default="100")
REF = str(_ap.parse_args().ref_size)
SFX = "" if REF == "100" else f"_ref{REF}"
R = Path(WORKSPACE)
BPH = Path(REPO_ROOT)
ES = R / "evaluation_summary.nf/2024-07-01"
RUN = {"human": "homo_sapiens_three_classifier_cmc_only", "mouse": "mus_musculus_split_taxonomy"}
FILES = "100/dataset_id/SCT/gap_false/aggregated_results/files"
SR = {o: ES / r / FILES / "sample_results.tsv.gz" for o, r in RUN.items()}
LR = {o: ES / r / FILES / "label_results.tsv.gz" for o, r in RUN.items()}
F1T = {"human": ES / RUN["human"] / f"100/dataset_id/SCT/gap_false/params_added/ref_{REF}_cutoff_0_f1_results.tsv.gz",
       "mouse": ES / RUN["mouse"] / f"100/dataset_id/SCT/gap_false/params_added/ref_{REF}_cutoff_0_f1_results.tsv.gz"}
UNK = BPH / "fig3_celltype_f1/celltype_study_variance/unknown_by_celltype_counts.tsv.gz"
MGPR = BPH / "note06_references/absent_type_destinations/microglia_precision_recall.tsv"
COV_MM = BPH / "note06_references/reference_coverage/mouse_split_taxonomy/coverage.tsv"
UC = R / "benchmark-post-hoc/note05_unlabeled_qc/unlabeled_cells/cutoff_eval/results"
AUC_STUDY = UC / "manuscript_figure/auc_vs_delta_f1.tsv"
AUC_POOLED = {o: UC / f"{o}/s4_restricted/auc.tsv" for o in ["homo_sapiens", "mus_musculus"]}
OPT = UC / "manuscript_figure/optimal_threshold.tsv"
PROBS = f"{NF_RESULTS}/annotation-benchmark-mm-probs-2026-10-28"
MAP_MM = R / "annotation-benchmark/meta/census_map_mouse_author.tsv"
PRED_HS = Path(f"{NF_RESULTS}/knn-and-ma-et-al/2024-07-01/homo_sapiens/100/dataset_id/SCT/"
               f"gap_false/ref_{REF}/cutoff_0")
PRED_MM = Path(PROBS + f"/score_split_allcutoffs/ref_{REF}/cutoff_0")
NONHIPPO = ["GSE124952", "GSE181021.2", "GSE199460.2", "GSE247339.2"]
HIPPO_REFS = ["whole_cortex", "Single-cell_RNA-seq_for_all_cortical__hippocampal_regions_10x",
              "Single-cell_RNA-seq_for_all_cortical__hippocampal_regions_SMART-Seq_v4"]
MOP = "An integrated transcriptomic and epigenomic atlas of mouse primary motor cortex cell types"
THREADS = 16

INPUTS, OUT = {}, []


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def use(p):
    INPUTS[str(p)] = sha256(p)
    return p


def add(qid, desc, per_study, n_studies, source, sd=None, extra="", lo=None, hi=None, value=None):
    OUT.append(dict(id=qid, description=desc, study_level_mean=value if value is not None else per_study,
                    study_level_sd=sd, range_lo=lo, range_hi=hi, n_studies=n_studies, source=str(source), detail=extra))


def mean_sd(s):
    return float(s.mean()), float(s.std(ddof=1)), int(s.size)


# ---------- A. per-sample macro metrics (Results para 2, deployed setting) ----------
for org in ["human", "mouse"]:
    d = pd.read_csv(use(SR[org]), sep="\t", usecols=["query", "study", "reference", "macro_f1", "macro_precision",
                                                     "macro_recall", "key", "cutoff", "method", "subsample_ref"])
    z = d[d.cutoff == 0]
    for key in ["subclass", "class", "family"]:
        k = z[z.key == key]
        for m in ["macro_f1", "macro_precision", "macro_recall"]:
            st = (k.groupby(["study", "method", "reference", "subsample_ref"])[m].mean()   # samples within study x setting
                   .groupby("study").mean())                                              # settings within study
            mu, sd, n = mean_sd(st)
            rows = k[m]
            add(f"{org}_{key}_{m}_all_configs_t0", f"{org} {key} {m}, all configurations, threshold 0", mu, n, SR[org], sd,
                f"per-row mean {rows.mean():.4f} sd {rows.std():.4f} (n={len(rows)}); per study: "
                + "; ".join(f"{s}={v:.3f}" for s, v in st.items()))
    dep = z[(z.key == "subclass") & (z.method == "scvi_rf") & (z.reference == "whole cortex") & (z.subsample_ref == 500)]
    for m in ["macro_f1", "macro_precision", "macro_recall"]:
        st = dep.groupby("study")[m].mean()
        mu, sd, n = mean_sd(st)
        add(f"{org}_deployed_subclass_{m}", f"{org} deployed (scvi_rf, aggregated, 500, t0) subclass {m}", mu, n, SR[org], sd,
            f"per-sample mean {dep[m].mean():.4f} sd {dep[m].std():.4f} (n={len(dep)}); per study: "
            + "; ".join(f"{s}={v:.3f}" for s, v in st.items()))

# ---------- B. mouse label-level: OPC recall by classifier, macrophage precision ----------
lr = pd.read_csv(use(LR["mouse"]), sep="\t", usecols=["query", "study", "reference", "label", "precision", "recall",
                                                       "support", "key", "cutoff", "method", "subsample_ref"])
lr = lr[(lr.key == "subclass") & (lr.cutoff == 0) & (lr.support > 0)]
opc = lr[(lr.label == "OPC") & lr.reference.isin([MOP, "whole cortex"])]
for meth, x in opc.groupby("method"):
    st = x.groupby(["study", "query"]).recall.mean().groupby("study").mean()
    mu, sd, n = mean_sd(st)
    add(f"mouse_opc_recall_{meth}", f"mouse OPC recall, {meth}, references with OPCs, all sizes, t0", mu, n, LR["mouse"], sd,
        f"per-row mean {x.recall.mean():.4f} (n={len(x)}); per study: " + "; ".join(f"{s}={v:.3f}" for s, v in st.items()))
mac = lr[(lr.label == "Macrophage")].dropna(subset=["precision"])
st = mac.groupby(["study", "query"]).precision.mean().groupby("study").mean()
mu, sd, n = mean_sd(st)
add("mouse_macrophage_precision_all", "mouse Macrophage precision, all classifiers/references/sizes with a prediction, t0",
    mu, n, LR["mouse"], sd, f"per-row mean {mac.precision.mean():.4f} max-by-method-row-mean "
    f"{mac.groupby('method').precision.mean().max():.4f}; per study: " + "; ".join(f"{s}={v:.3f}" for s, v in st.items()))

# microglia / macrophage with the aggregated reference (already samples -> studies)
mg = pd.read_csv(use(MGPR), sep="\t")
for _, r in mg[(mg.level == "overall")].iterrows():
    for m in ["precision_skip", "recall"]:
        add(f"mouse_{r.label.lower()}_{m}_{r.setting}", f"mouse {r.label} {m}, aggregated reference, {r.setting}",
            float(r[m]), int(r.n_studies), MGPR, extra="copied from existing samples->studies producer")

# ---------- C. fraction unknown at threshold 0.5 by classifier (Note 4) ----------
u = pd.read_csv(use(UNK), sep="\t")
f = u.groupby(["organism", "method", "study", "reference", "subsample_ref", "query"])[["n_cells", "u0.5"]].sum()
f["fr"] = f["u0.5"] / f["n_cells"]
st = (f.groupby(["organism", "method", "study", "reference", "subsample_ref"]).fr.mean()   # samples within setting
       .groupby(["organism", "method", "study"]).mean())                                   # settings within study
pooled = u.groupby(["organism", "method"])[["n_cells", "u0.5"]].sum()
for (org, meth), x in st.groupby(["organism", "method"]):
    mu, sd, n = mean_sd(x)
    p = pooled.loc[(org, meth)]
    add(f"unknown_t0.5_{org}_{meth}", f"{org} fraction of cells labelled unknown at t=0.5, {meth}", mu, n, UNK, sd,
        f"pooled cells {p['u0.5'] / p['n_cells']:.4f}; per study: " + "; ".join(f"{s}={v:.3f}" for s, v in x.droplevel([0, 1]).items()))

# ---------- D. hippocampal calls in non-hippocampal mouse tissue (Note 7, Results) ----------
mp = pd.read_csv(use(MAP_MM), sep="\t")
HIPPO_SUB = set(mp.loc[mp["class"] == "Hippocampal neuron", "subclass"])
EXC = {"Cortical glutamatergic", "Hippocampal glutamatergic", "Glutamatergic"}


def read_probs(args):
    path, size, method, study, ref, q = args
    truth = f"{PROBS}/predict_split/{size}/predictions/{method}/{study}/{ref}/{q}/{q}.obs.relabel.tsv"
    t = pd.read_csv(truth, sep="\t", usecols=["cell_id", "cell_type", "family"], low_memory=False)
    p = pd.read_csv(path, sep="\t")
    assert len(p) == len(t), path
    t["hippo"] = p.columns.values[p.values.argmax(axis=1)]
    t["hippo"] = t["hippo"].isin(HIPPO_SUB)
    t = t[t.cell_type != "author_unlabeled"]
    return dict(size=size, method=method, study=study, reference=ref, query=q, n=len(t), n_hippo=int(t.hippo.sum()),
                n_exc=int(t.family.isin(EXC).sum()), n_exc_hippo=int((t.hippo & t.family.isin(EXC)).sum()),
                sha_p=sha256(path), sha_t=sha256(truth), truth=truth)


jobs = []
for size in sorted({"ref_100", "ref_500", f"ref_{REF}"}):
    for path in sorted(glob.glob(f"{PROBS}/predict/{size}/predictions/*/*/*/*/probs.tsv.gz")):
        method, study, ref, q = path.split("/")[-5:-1]
        if study in NONHIPPO and ref in HIPPO_REFS:
            jobs.append((path, size, method, study, ref, q))
with ThreadPoolExecutor(THREADS) as ex:
    hp = pd.DataFrame(list(ex.map(read_probs, jobs)))
for (path, *_), r in zip(jobs, hp.itertuples()):
    INPUTS[path], INPUTS[r.truth] = r.sha_p, r.sha_t
hp = hp[hp.n > 0]
hp["fr"] = hp.n_hippo / hp.n
h1 = hp[hp["size"] == f"ref_{REF}"]
# overall (all methods and references)
st = h1.groupby(["study", "method", "reference"]).fr.mean().groupby("study").mean()
mu, sd, n = mean_sd(st)
add("hippo_pct_all", f"% predictions hippocampal, non-hippocampal studies, ref_{REF}, t0, all methods and 3 references",
    100 * mu, n, f"{PROBS}/predict/ref_{REF} probs.tsv.gz", 100 * sd,
    f"pooled {100 * h1.n_hippo.sum() / h1.n.sum():.2f}% ({h1.n_hippo.sum()}/{h1.n.sum()}); per study: "
    + "; ".join(f"{s}={100 * v:.2f}" for s, v in st.items()))
for meth, x in h1.groupby("method"):
    per_ref = x.groupby(["reference", "study"]).fr.mean().groupby("reference").mean() * 100
    pooled_ref = x.groupby("reference")[["n_hippo", "n"]].sum()
    add(f"hippo_pct_{meth}_range_refs", f"% hippocampal, {meth}, range across 3 references (study-level mean per reference)",
        None, x.study.nunique(), f"{PROBS}/predict/ref_{REF}", lo=per_ref.min(), hi=per_ref.max(),
        extra="per reference: " + "; ".join(f"{k}={v:.2f}" for k, v in per_ref.items())
        + " | pooled: " + "; ".join(f"{k}={100 * r.n_hippo / r.n:.2f}" for k, r in pooled_ref.iterrows()))
# kNN on excitatory neurons (two PFC studies), samples with >= 3 excitatory cells
for size in ["ref_100", "ref_500"]:
    x = hp[(hp["size"] == size) & (hp.method == "scvi_knn") & (hp.n_exc >= 3)].copy()
    x["fe"] = x.n_exc_hippo / x.n_exc
    per_ref = x.groupby(["reference", "study"]).fe.mean().groupby("reference").mean() * 100
    pooled_ref = x.groupby("reference")[["n_exc_hippo", "n_exc"]].sum()
    add(f"hippo_knn_excitatory_{size}", f"% excitatory neurons called hippocampal by kNN, {size}, range across references",
        None, x.study.nunique(), f"{PROBS}/predict/{size}", lo=per_ref.min(), hi=per_ref.max(),
        extra=f"studies {sorted(x.study.unique())}; per reference: " + "; ".join(f"{k}={v:.2f}" for k, v in per_ref.items())
        + " | pooled: " + "; ".join(f"{k}={100 * r.n_exc_hippo / r.n_exc:.2f}" for k, r in pooled_ref.iterrows()))

# ---------- E. mouse query cells of types the isocortex/hippocampus references lack (Note 6) ----------
cv = pd.read_csv(use(COV_MM), sep="\t")
cv = cv[(cv.key == "subclass") & cv.reference.isin(["SRFACHR1", "SRFACHRSV"]) & (cv.study != "ALL")]
st = cv.groupby("study").frac_missing.mean()
mu, sd, n = mean_sd(st)
add("mouse_missing_type_cells_pct", "% mouse query cells of types missing from isocortex/hippocampus references",
    100 * mu, n, COV_MM, 100 * sd, f"pooled {100 * cv.n_cells_missing_type.sum() / cv.n_cells.sum():.2f}%; per study: "
    + "; ".join(f"{s}={100 * v:.1f}" for s, v in st.items()))

# ---------- F. share of VLMC (human) and oligodendrocyte (mouse) calls made on missing types (Note 6) ----------
COLS = ["cell_id", "subclass", "predicted_subclass"]


def read_pred(args):
    path, tag = args
    return pd.read_csv(path, sep="\t", usecols=lambda c: c in COLS).assign(**tag), str(path)


def contamination(org, root, label, types):
    sr = pd.read_csv(SR[org], sep="\t", usecols=["study", "reference", "reference_acronym"]).drop_duplicates()
    acronym = dict(zip(sr.reference.str.replace(" ", "_"), sr.reference_acronym))
    d = pd.read_csv(use(F1T[org]), sep="\t", usecols=["study", "query", "reference", "label", "support", "ref_support",
                                                      "method", "key", "cutoff"])
    d = d[(d.key == "subclass") & (d.cutoff == 0) & d.study.isin(set(sr.study)) & (d.support > 0)]
    d["reference"] = d.reference.str.replace(" ", "_")
    absent = d[d.ref_support == 0]
    files = d[d.reference.isin(set(absent.reference))][["method", "study", "reference", "query"]].drop_duplicates()
    js = []
    for r in files.itertuples(index=False):
        hits = list((root / r.method / r.study / r.reference / r.query / "predicted_meta").glob(
            f"{r.query}_{r.reference}.predictions.0.0.tsv.gz"))
        assert len(hits) == 1, (r, hits)
        js.append((hits[0], dict(method=r.method, study=r.study, reference=r.reference)))
    with ThreadPoolExecutor(THREADS) as ex:
        res = list(ex.map(read_pred, js))
    h = hashlib.sha256()
    for _, p in sorted(res, key=lambda t: t[1]):
        h.update(sha256(p).encode())
    INPUTS[f"{root} ({len(res)} predictions.0.0.tsv.gz; sha256 of concatenated sha256s)"] = h.hexdigest()
    cells = pd.concat([c for c, _ in res], ignore_index=True)
    ab = set(map(tuple, absent[["method", "reference", "label"]].drop_duplicates().values))
    cells["absent"] = [(m, r, s) in ab for m, r, s in zip(cells.method, cells.reference, cells.subclass)]
    y = cells[cells.predicted_subclass == label]
    per = y.groupby(["method", "reference", "study"]).absent.agg(["mean", "size"]).reset_index()
    per = per[per["size"] >= 10]
    out = per.groupby(["method", "reference"])["mean"].agg(["mean", "size"]).reset_index()
    pooled = y.groupby(["method", "reference"]).absent.mean().rename("pooled").reset_index()
    out = out.merge(pooled, on=["method", "reference"])
    out["ref"] = out.reference.map(acronym)
    lacking = set(map(tuple, absent[absent.label.isin(types)][["method", "reference"]].drop_duplicates().values))
    out = out[[(m, r) in lacking for m, r in zip(out.method, out.reference)]]
    return out, per


hs, hs_per = contamination("human", PRED_HS, "VLMC", ["Pericyte", "SMC"])
hs7 = hs[~hs.ref.isin(["DDPCD", "HMCAS"])]  # the seven references of Note 6 (DFC excluded; HMCAS lacks only SMC, gets none)
add("human_vlmc_share_missing", "% of human VLMC calls made on missing types (pericyte, SMC...), 7 references lacking them "
    "(all but DFC), range over method x reference; per study pooled, studies with >=10 VLMC calls", None,
    int(hs_per.study.nunique()), PRED_HS, lo=100 * hs7["mean"].min(), hi=100 * hs7["mean"].max(),
    extra=f"refs {sorted(hs7.ref.unique())}; per cell: " + "; ".join(f"{a}/{b}={100 * c:.1f} (pooled {100 * e:.1f}, {n} studies)" for a, b, c, n, e in zip(hs7.method, hs7.ref, hs7['mean'], hs7['size'], hs7.pooled)) + f"; pooled range {100 * hs7.pooled.min():.1f}-{100 * hs7.pooled.max():.1f}; n studies per cell "
          f"{hs7['size'].min()}-{hs7['size'].max()}; DFC study-level {', '.join(f'{100 * v:.1f}' for v in hs[hs.ref == 'DDPCD']['mean'])}")
mm, mm_per = contamination("mouse", PRED_MM, "Oligodendrocyte", ["OPC"])
mm2 = mm[mm.ref.isin(["SRFACHR1", "SRFACHRSV"])]
add("mouse_oligo_share_opc", "% of mouse oligodendrocyte calls made on OPCs, isocortex/hippocampus references, range over "
    "method x reference; per study pooled, studies with >=10 oligodendrocyte calls", None, int(mm_per.study.nunique()),
    PRED_MM, lo=100 * mm2["mean"].min(), hi=100 * mm2["mean"].max(),
    extra=f"pooled range {100 * mm2.pooled.min():.1f}-{100 * mm2.pooled.max():.1f}; n studies per cell "
          f"{mm2['size'].min()}-{mm2['size'].max()}")

# ---------- G. author-unlabeled cells (Note 5) ----------
a = pd.read_csv(use(AUC_STUDY), sep="\t")
a = a[a.cutoff == 0]
sa = a.groupby(["organism", "method"]).auc_unlabeled_lower.mean()
pa = pd.concat([pd.read_csv(use(p), sep="\t").assign(organism=o) for o, p in AUC_POOLED.items()])
add("unlabeled_auc_range", "AUC unlabeled < labeled, mean of per-study AUCs, range over organism x classifier", None,
    int(a.study.nunique()), AUC_STUDY, lo=sa.min(), hi=sa.max(),
    extra="study-mean: " + "; ".join(f"{o}/{m}={v:.3f}" for (o, m), v in sa.items())
    + f" | pooled range {pa.auc_unlabeled_lower.min():.3f}-{pa.auc_unlabeled_lower.max():.3f}")
o = pd.read_csv(use(OPT), sep="\t")
add("unlabeled_opt_threshold_range", "optimal threshold range over study x classifier", None, int(o.study.nunique()), OPT,
    lo=o.optimal_threshold.min(), hi=o.optimal_threshold.max(), extra="already one value per study x classifier")
for c, lab in [("tpr_unlabeled_unknown", "unlabeled"), ("fpr_labeled_unknown", "labeled")]:
    add(f"unlabeled_opt_median_{lab}", f"median % {lab} cells called unknown at each study's best threshold",
        100 * o[c].median(), int(o.study.nunique()), OPT, extra="already median over study x classifier")

res = pd.DataFrame(OUT)
res.to_csv(HERE / f"study_level_values{SFX}.tsv", sep="\t", index=False, float_format="%.4f")
me = Path(__file__).resolve()
json.dump({"script": str(me), "script_sha256": sha256(me),
           "data_version": "census 2024-07-01; evaluation_summary.nf 2024-07-01 homo_sapiens_three_classifier_cmc_only, "
                           "mus_musculus_split_taxonomy; annotation-benchmark-mm-probs-2026-10-28; "
                           f"knn-and-ma-et-al ref_{REF} cutoff_0",
           "timestamp": datetime.now(timezone.utc).isoformat(timespec="seconds"),
           "outputs_sha256": {f"study_level_values{SFX}.tsv": sha256(HERE / f"study_level_values{SFX}.tsv")},
           "n_inputs": len(INPUTS), "inputs_sha256": INPUTS}, open(HERE / f"manifest{SFX}.json", "w"), indent=1)
print(res.drop(columns=["detail", "source"]).to_string())
