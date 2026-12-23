#!/usr/bin/env python3
"""Why did mouse subclass F1 drop after the L4 RSP-ACA reference rebuild?

Compares the old run (annotation-benchmark-mm-probs-2026-10-28, refs cache census-map-fixes; summarized in
evaluation_summary.nf mus_musculus_glmm_sample_re_2026-12-15) with the new run
(mus_musculus_l4rspaca_refs_20studies_cap100_2026-12-17, refs cache mouse_refs_l4rspaca_2026-12-17)
on the seven studies scored in both, cutoff 0, every reference and size.

Metrics are computed per sample (one query), then averaged per study, then over studies. Cells are never pooled
across samples. F1 follows score/bin/utils.py: labels with query support 0 are excluded from the macro mean.
Outputs TSVs and manifest.json in the script's folder.
"""
import os, glob, json, hashlib, datetime, sys
import numpy as np, pandas as pd
from sklearn.metrics import precision_recall_fscore_support

OUT = os.path.dirname(os.path.abspath(__file__))
RES = "/cosmos/data/nextflow-eval-pipeline/results"
RUNS = {"old": f"{RES}/annotation-benchmark-mm-probs-2026-10-28",
        "new": f"{RES}/mus_musculus_l4rspaca_refs_20studies_cap100_2026-12-17"}
CACHE = {"old": f"{RES}/cache/refs/census-map-fixes/mus_musculus/2024-07-01/brain/dataset_id",
         "new": f"{RES}/cache/refs/mouse_refs_l4rspaca_2026-12-17/mus_musculus/2024-07-01/brain/dataset_id"}
STUDIES = ["GSE124952", "GSE181021.2", "GSE185454", "GSE199460.2", "GSE214244.1", "GSE247339.1", "GSE247339.2"]
METHODS = ["scvi_rf", "scvi_knn", "seurat"]
SIZES = [50, 100, 500]
REFS = ["whole_cortex", "An_integrated_transcriptomic_and_epigenomic_atlas_of_mouse_primary_motor_cortex_cell_types",
        "Single-cell_RNA-seq_for_all_cortical__hippocampal_regions_10x",
        "Single-cell_RNA-seq_for_all_cortical__hippocampal_regions_SMART-Seq_v4"]
SHORT = {REFS[0]: "whole_cortex", REFS[1]: "MOp_atlas", REFS[2]: "WMB_10x", REFS[3]: "WMB_SSv4"}
L4 = "L4 RSP-ACA"
inputs = {}

def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()

# 1. Reference cells per subclass, old vs new cache (soma_joinid)
rows = []
for n in SIZES:
    for r in REFS:
        obs = {}
        for v in ("old", "new"):
            p = f"{CACHE[v]}/sub_{n}/refs/{r}.obs.tsv"
            obs[v] = pd.read_csv(p, sep="\t", usecols=["soma_joinid", "subclass"], low_memory=False)
        for t in sorted(set(obs["old"].subclass.dropna()) | set(obs["new"].subclass.dropna())):
            a = set(obs["old"].soma_joinid[obs["old"].subclass == t]); b = set(obs["new"].soma_joinid[obs["new"].subclass == t])
            rows.append(dict(size=n, reference=SHORT[r], subclass=t, n_old=len(a), n_new=len(b), n_shared=len(a & b),
                             frac_new_replaced=(1 - len(a & b) / len(b)) if b else np.nan))
ref_ov = pd.DataFrame(rows)
ref_ov.to_csv(f"{OUT}/ref_overlap_by_subclass.tsv", sep="\t", index=False)
ref_tot = (ref_ov[ref_ov.subclass != L4].groupby(["size", "reference"])[["n_old", "n_shared"]].sum().reset_index())
ref_tot["frac_old_cells_replaced"] = 1 - ref_tot.n_shared / ref_tot.n_old

# 2. Per-sample predictions at cutoff 0
def read_pred(v, n, m, s, r, q):
    f = glob.glob(f"{RUNS[v]}/score_split_allcutoffs/ref_{n}/cutoff_0/{m}/{s}/{r}/{q}/predicted_meta/*.predictions.0.0.tsv.gz")
    if len(f) != 1:
        return None
    d = pd.read_csv(f[0], sep="\t", usecols=["cell_id", "subclass", "predicted_subclass"], dtype=str)
    return d

def f1s(true, pred, labels):
    p, rc, f, sup = precision_recall_fscore_support(true, pred, labels=labels, zero_division=np.nan)
    return dict(zip(labels, f)), dict(zip(labels, sup))

SUP = {}
def supported(v, n, r):  # labels with reference support at any level (refs_split counts), as in score/bin/utils.py
    if (v, n, r) not in SUP:
        rc = pd.read_csv(f"{RUNS[v]}/refs_split/sub_{n}/{r}.ref_counts.tsv", sep="\t")  # counts each run scored with
        SUP[(v, n, r)] = set(rc.label[rc.ref_support > 0].astype(str))
    return SUP[(v, n, r)]

def macro(true, pred, sup):
    labs = sorted(l for l in set(true) if l in sup)  # query support > 0 and reference support > 0
    f, _ = f1s(true, pred, labs)
    return np.nanmean([f[l] for l in labs]) if labs else np.nan

qid, typ, sam, trans = [], [], [], []
for n in SIZES:
    for m in METHODS:
        for s in STUDIES:
            for r in REFS:
                qdir = f"{RUNS['old']}/score_split_allcutoffs/ref_{n}/cutoff_0/{m}/{s}/{r}"
                if not os.path.isdir(qdir):
                    continue
                for q in sorted(os.listdir(qdir)):
                    o, w = read_pred("old", n, m, s, r, q), read_pred("new", n, m, s, r, q)
                    if o is None or w is None:
                        qid.append(dict(size=n, method=m, study=s, reference=SHORT[r], query=q, missing=True)); continue
                    o = o.set_index("cell_id"); w = w.set_index("cell_id")
                    same_cells = set(o.index) == set(w.index) and len(o) == len(w)
                    w = w.reindex(o.index)
                    same_truth = bool((o.subclass == w.subclass).all())
                    qid.append(dict(size=n, method=m, study=s, reference=SHORT[r], query=q, missing=False,
                                    n_old=len(o), n_new=int(w.subclass.notna().sum()), same_cells=same_cells, same_truth=same_truth))
                    t, po, pn = o.subclass.values, o.predicted_subclass.values, w.predicted_subclass.values
                    tn = w.subclass.values  # new truth (differs from old only for GSE247339 Ependymal: Vascular -> Non-neuron)
                    # counterfactual: cells newly called L4 RSP-ACA keep their old call
                    pcf = np.where(pn == L4, po, pn)
                    so, sn = supported("old", n, r), supported("new", n, r)
                    labs = sorted(l for l in set(t) if l in so and l in sn)
                    fo, sup = f1s(t, po, labs); fn, _ = f1s(tn, pn, labs); fc, _ = f1s(tn, pcf, labs)
                    for l in labs:
                        typ.append(dict(size=n, method=m, study=s, reference=SHORT[r], query=q, subclass=l, support=int(sup[l]),
                                        f1_old=fo[l], f1_new=fn[l], f1_new_no_l4=fc[l]))
                    sam.append(dict(size=n, method=m, study=s, reference=SHORT[r], query=q, n_cells=len(t),
                                    macro_f1_old=macro(t, po, so), macro_f1_new=macro(tn, pn, sn), macro_f1_new_no_l4=macro(tn, pcf, sn), macro_f1_new_old_truth=macro(t, pn, sn),
                                    frac_pred_changed=float(np.mean(po != pn)), frac_pred_l4=float(np.mean(pn == L4))))
                    ch = po != pn
                    for (a, b, c), k in pd.Series(1, index=pd.MultiIndex.from_arrays([t[ch], po[ch], pn[ch]])).groupby(level=[0, 1, 2]).sum().items():
                        trans.append(dict(size=n, method=m, study=s, reference=SHORT[r], query=q, true=a, pred_old=b, pred_new=c, n=int(k)))

qid = pd.DataFrame(qid); typ = pd.DataFrame(typ); sam = pd.DataFrame(sam); trans = pd.DataFrame(trans)
qid.to_csv(f"{OUT}/query_identity.tsv", sep="\t", index=False)
sam.to_csv(f"{OUT}/per_sample_macro_f1.tsv", sep="\t", index=False)

# Check recomputed study means against the previous comparison (built from the pipeline's sample_results)
CMP = "/space/grp/rschwartz/rschwartz/benchmark-tracking/unattended/runs/mouse_rebuild_refs_and_rerun_20261217T1947/comparison/per_study_macro_f1_all_settings.tsv"
inputs[CMP] = sha(CMP)
c = pd.read_csv(CMP, sep="\t"); c = c[(c.key == "subclass") & (c.cutoff == 0) & (c.study_set == "old7")]
LONG = {"whole_cortex": "whole cortex", "MOp_atlas": REFS[1].replace("_", " "), "WMB_10x": REFS[2].replace("_", " "), "WMB_SSv4": REFS[3].replace("_", " ")}
_st = sam.groupby(["size", "method", "reference", "study"])[["macro_f1_old", "macro_f1_new"]].mean().reset_index()
_st["reference"] = _st.reference.map(LONG)
x = _st.merge(c, left_on=["size", "method", "reference", "study"], right_on=["subsample_ref", "method", "reference", "study"])
x["absdiff_old"] = (x.macro_f1_old_x - x.macro_f1_old_y).abs(); x["absdiff_new"] = (x.macro_f1_new_x - x.macro_f1_new_y).abs()
x.groupby(["reference", "study"])[["absdiff_old", "absdiff_new"]].max().reset_index().to_csv(f"{OUT}/check_vs_pipeline.tsv", sep="\t", index=False)

# 3. Study means, then mean over studies
grp = ["size", "method", "reference"]
st = sam.groupby(grp + ["study"])[["macro_f1_old", "macro_f1_new", "macro_f1_new_no_l4", "frac_pred_changed", "frac_pred_l4"]].mean().reset_index()
st["delta"] = st.macro_f1_new - st.macro_f1_old
st["delta_from_l4_calls"] = st.macro_f1_new - st.macro_f1_new_no_l4
st.to_csv(f"{OUT}/study_macro_f1.tsv", sep="\t", index=False)
setting = st.groupby(grp)[["macro_f1_old", "macro_f1_new", "macro_f1_new_no_l4", "delta", "delta_from_l4_calls", "frac_pred_changed", "frac_pred_l4"]].mean().reset_index()
setting["sd_delta_over_studies"] = st.groupby(grp)["delta"].std().values
setting = setting.merge(ref_tot[["size", "reference", "frac_old_cells_replaced"]], on=["size", "reference"], how="left")
setting.to_csv(f"{OUT}/setting_summary.tsv", sep="\t", index=False)

# 4. Per subclass: sample -> study mean -> mean over studies, with that subclass's reference overlap
ts = typ.groupby(grp + ["subclass", "study"])[["f1_old", "f1_new", "f1_new_no_l4"]].mean().reset_index()
tt = ts.groupby(grp + ["subclass"]).agg(f1_old=("f1_old", "mean"), f1_new=("f1_new", "mean"), f1_new_no_l4=("f1_new_no_l4", "mean"),
                                        n_studies=("study", "nunique")).reset_index()
tt["delta"] = tt.f1_new - tt.f1_old
tt = tt.merge(ref_ov[["size", "reference", "subclass", "n_new", "n_shared", "frac_new_replaced"]], on=["size", "reference", "subclass"], how="left")
tt.to_csv(f"{OUT}/subclass_f1.tsv", sep="\t", index=False)
ts.assign(delta=ts.f1_new - ts.f1_old).to_csv(f"{OUT}/subclass_f1_by_study.tsv", sep="\t", index=False)

# 5. Changed calls: per sample share of cells of each true subclass, then study mean (deployed refs only, size 500)
tr = trans.copy()
tr.to_csv(f"{OUT}/changed_calls_per_sample.tsv.gz", sep="\t", index=False, compression={"method": "gzip", "mtime": 0})
dep = tr[(tr["size"] == 500) & (tr.reference == "whole_cortex")]
tops = (dep.groupby(["method", "true", "pred_old", "pred_new"]).agg(n_cells=("n", "sum"), n_samples=("query", "nunique"), n_studies=("study", "nunique"))
        .reset_index().sort_values(["method", "n_cells"], ascending=[True, False]))
tops.to_csv(f"{OUT}/changed_calls_deployed_ref500_counts.tsv", sep="\t", index=False)

# 6. Noise: correlation between share of reference cells replaced and |delta| across references and sizes
nz = setting.groupby("method")[["delta", "frac_old_cells_replaced"]].apply(lambda g: pd.Series(dict(
    spearman_absdelta_vs_replaced=g.delta.abs().corr(g.frac_old_cells_replaced, method="spearman"),
    mean_absdelta_unchanged_ref=g.loc[g.frac_old_cells_replaced == 0, "delta"].abs().mean(),
    mean_absdelta_changed_ref=g.loc[g.frac_old_cells_replaced > 0, "delta"].abs().mean()))).reset_index()
nz.to_csv(f"{OUT}/noise_vs_replacement.tsv", sep="\t", index=False)

outs = sorted(glob.glob(f"{OUT}/*.tsv") + glob.glob(f"{OUT}/*.tsv.gz") + [os.path.abspath(__file__)])
json.dump(dict(generated=datetime.datetime.now().isoformat(timespec="seconds"), data_version=dict(runs=RUNS, ref_caches=CACHE,
          census_version="2024-07-01"), inputs_sha256=inputs, outputs_sha256={p: sha(p) for p in outs}),
          open(f"{OUT}/manifest.json", "w"), indent=1)
print(setting[(setting.reference == "whole_cortex")].round(3).to_string())
