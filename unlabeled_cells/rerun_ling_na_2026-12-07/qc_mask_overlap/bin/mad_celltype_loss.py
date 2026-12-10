#!/usr/bin/env python
"""Which author cell types does a stricter MAD filter remove? Labeled cells flagged at k = 2 vs k = 5, per cell type.

Run: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python bin/mad_celltype_loss.py   (from qc_mask_overlap/; saved outputs only)
Per-cell MAD distances: results/<organism>/mad_sweep_full/cell_distances.tsv.gz (bin/mad_sweep.py --full_roc; per sample,
log1p UMI and log1p genes two-sided, % mito upper side, d_resid the pipeline's genes-vs-counts residual; d_combined =
cutoff-normalized max of the available four, max(d / c) with c = 5, 5, 20, 5, compared on the k scale as 5 x d_combined). A cell is flagged at k
when its distance > k. Labeled cells only (unlabeled = False), Figure S4 studies only (as mad_optimal_k.py).
Author cell type: <gemma_dir>/cell_type_assignments/<study>.celltypes.tsv (bin/studies.py), mapped to the benchmark
subclass with annotation-benchmark/meta/relabel_{homo_sapiens,mus_musculus}/<study>_relabel.tsv, then to the census-map
family (meta/census_map_human.tsv, census_map_mouse_author.tsv: the family of the first column holding the label; labels
not in the map, such as "Neuron", are kept). Per study and family with >= MIN_CELLS labeled cells: fraction flagged at
k = 2 and k = 5 (combined and each metric), and the ratio to the study's overall labeled fraction flagged at that k
(1 = removed in proportion). Then median, min and max over studies per organism and family.
Writes results/mad_celltype_loss/: mad_celltype_loss_per_study.tsv, mad_celltype_loss_summary.tsv (pooled over the
study's cells, as above), manifest.json.
Per-sample version (no pooling of cells across samples): per sample and family with >= MIN_SAMPLE_CELLS labeled cells, the
fraction flagged (each metric, k = 2 and 5); median over the qualifying samples in each study (n_samples recorded; a study
with no qualifying sample is left out for that family); then median, min and max over studies. Writes
mad_celltype_loss_per_sample.tsv, mad_celltype_loss_per_sample_by_study.tsv, mad_celltype_loss_per_sample_summary.tsv.
Per-sample at each study's own cutoff: as the per-sample version, combined filter only, flagged when d_combined > k_opt,
k_opt = the study's Youden-optimal combined cutoff (results/mad_optimal_k/mad_optimal_k_per_study.tsv, filter mad_combined,
rule exact, as stored there: 5 significant digits). Writes mad_celltype_loss_per_sample_optimal_k.tsv,
mad_celltype_loss_per_sample_optimal_k_by_study.tsv, mad_celltype_loss_per_sample_optimal_k_summary.tsv.
"""
import datetime, hashlib, json, subprocess, sys
from pathlib import Path
import numpy as np, pandas as pd

BIN = Path(__file__).resolve().parent
ROOT, REPO = BIN.parent, BIN.parent.parent
sys.path.insert(0, str(BIN))
from studies import ORGANISMS  # noqa: E402

META = Path("/space/grp/rschwartz/rschwartz/annotation-benchmark/meta")
CMAP = {"homo_sapiens": META / "census_map_human.tsv", "mus_musculus": META / "census_map_mouse_author.tsv"}
KS = (2.0, 5.0)
METRICS = ["combined", "umi", "genes", "mito", "resid"]
MIN_CELLS = 50
MIN_SAMPLE_CELLS = 10  # per-sample version: labeled cells per family and sample
OUT = ROOT / "results/mad_celltype_loss"


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()


def family_lookup(f):
    cm = pd.read_csv(f, sep="\t", dtype=str)
    look = {}
    for col in ("family", "class", "subclass", cm.columns[0]):  # first column holding the label wins, coarsest first
        for lab, fam in zip(cm[col], cm["family"]):
            look.setdefault(lab, fam)
    return look


rows, srows, orows, inputs = [], [], [], {}
OPT_F = ROOT / "results/mad_optimal_k/mad_optimal_k_per_study.tsv"
_opt = pd.read_csv(OPT_F, sep="\t").query("filter == 'mad_combined' and rule == 'exact'")
KOPT = {(r.organism, r.study): float(r.threshold) for r in _opt.itertuples()}
inputs[str(OPT_F)] = sha(OPT_F)
for o in ("homo_sapiens", "mus_musculus"):
    cd_f, sw_f = ROOT / f"results/{o}/mad_sweep_full/cell_distances.tsv.gz", ROOT / f"results/{o}/mad_sweep_full/mad_sweep_full.tsv"
    inputs[str(cd_f)], inputs[str(CMAP[o])] = sha(cd_f), sha(CMAP[o])
    sw = pd.read_csv(sw_f, sep="\t", usecols=["study", "in_fig_s4"])
    studies = sorted(s for s in sw.loc[sw.in_fig_s4.astype(str) == "True", "study"].unique() if not s.startswith("pooled"))
    cd = pd.read_csv(cd_f, sep="\t", dtype={"sample_id": str, "cell_id": str})
    cd = cd[(cd.unlabeled.astype(str) == "False") & cd.study.isin(studies)]
    # d_combined is the cutoff-normalized max (mad_sweep.py, 2026-12-09); x 5 puts it on the MAD-cutoff scale k of the
    # sweep and of mad_optimal_k.py, so "d_combined > k" below flags max_i(d_i / c_i) > k / 5 (k = 5: pipeline defaults)
    cd["d_combined"] = 5 * cd["d_combined"]
    fam = family_lookup(CMAP[o])
    for s in studies:
        ct_f = Path(ORGANISMS[o]["gemma_dir"]) / f"cell_type_assignments/{s}.celltypes.tsv"
        rl_f = META / f"relabel_{o}/{s}_relabel.tsv"
        inputs[str(ct_f)], inputs[str(rl_f)] = sha(ct_f), sha(rl_f)
        ct = pd.read_csv(ct_f, sep="\t", dtype=str, usecols=["sample_id", "cell_id", "cell_type"]).drop_duplicates(["sample_id", "cell_id"])
        rl = pd.read_csv(rl_f, sep="\t", dtype=str).set_index("cell_type")["subclass"]
        c = cd[cd.study == s].merge(ct, on=["sample_id", "cell_id"], how="left")
        c["subclass"] = c.cell_type.map(rl).fillna(c.cell_type)
        c["family"] = c.subclass.map(lambda x: fam.get(x, x))
        overall = {(m, k): (c[f"d_{m}"] > k)[c[f"d_{m}"].notna()].mean() for m in METRICS for k in KS}
        for (sid, f_), t in c.groupby(["sample_id", "family"]):
            if len(t) < MIN_SAMPLE_CELLS: continue
            r = {"organism": o, "study": s, "sample_id": sid, "family": f_, "n_labeled": len(t)}
            for m in METRICS:
                d = t[f"d_{m}"].dropna()
                for k in KS:
                    r[f"frac_{m}_k{k:g}"] = (d > k).mean() if len(d) else np.nan
            srows.append(r)
            ko = KOPT[(o, s)]
            orows.append({"organism": o, "study": s, "sample_id": sid, "family": f_, "n_labeled": len(t), "k_opt": ko,
                          "frac_combined_kopt": (t.d_combined.dropna() > ko).mean()})
        for f_, t in c.groupby("family"):
            if len(t) < MIN_CELLS or pd.isna(f_):
                continue
            r = {"organism": o, "study": s, "family": f_, "n_labeled": len(t), "n_unjoined": int(c.cell_type.isna().sum())}
            for m in METRICS:
                d = t[f"d_{m}"].dropna()
                for k in KS:
                    fr = (d > k).mean() if len(d) else np.nan
                    r[f"frac_{m}_k{k:g}"] = fr
                    r[f"ratio_{m}_k{k:g}"] = fr / overall[(m, k)] if overall[(m, k)] else np.nan
            rows.append(r)
ps = pd.DataFrame(rows)
val = [c for c in ps.columns if c.startswith(("frac_", "ratio_"))]
g = ps.groupby(["organism", "family"])
summ = g[val].median().add_prefix("median_")
summ.insert(0, "n_studies", g.size())
summ.insert(1, "min_frac_combined_k2", g.frac_combined_k2.min())
summ.insert(2, "max_frac_combined_k2", g.frac_combined_k2.max())
summ = summ.reset_index()
OUT.mkdir(parents=True, exist_ok=True)
ps.to_csv(OUT / "mad_celltype_loss_per_study.tsv", sep="\t", index=False, float_format="%.5g")
summ.to_csv(OUT / "mad_celltype_loss_summary.tsv", sep="\t", index=False, float_format="%.5g")
SS = pd.DataFrame(srows)
sval = [c for c in SS.columns if c.startswith("frac_")]
SB = SS.groupby(["organism", "family", "study"]).agg(n_samples=("sample_id", "size"), n_labeled=("n_labeled", "sum"),
                                                    **{c: (c, "median") for c in sval}).reset_index()
gs = SB.groupby(["organism", "family"])
ST = gs[sval].median().add_prefix("median_")
ST.insert(0, "n_studies", gs.size()); ST.insert(1, "n_samples", gs.n_samples.sum())
ST.insert(2, "min_frac_combined_k2", gs.frac_combined_k2.min()); ST.insert(3, "max_frac_combined_k2", gs.frac_combined_k2.max())
ST = ST.reset_index()
OS = pd.DataFrame(orows)
OB = OS.groupby(["organism", "family", "study"]).agg(k_opt=("k_opt", "first"), n_samples=("sample_id", "size"),
                                                    n_labeled=("n_labeled", "sum"), frac_combined_kopt=("frac_combined_kopt", "median")).reset_index()
go = OB.groupby(["organism", "family"])
OT = go.agg(n_studies=("study", "size"), n_samples=("n_samples", "sum"), median_frac_combined_kopt=("frac_combined_kopt", "median"),
            min_frac_combined_kopt=("frac_combined_kopt", "min"), max_frac_combined_kopt=("frac_combined_kopt", "max")).reset_index()
for n_, df in (("per_sample", SS), ("per_sample_by_study", SB), ("per_sample_summary", ST), ("per_sample_optimal_k", OS),
               ("per_sample_optimal_k_by_study", OB), ("per_sample_optimal_k_summary", OT)):
    df.to_csv(OUT / f"mad_celltype_loss_{n_}.tsv", sep="\t", index=False, float_format="%.5g")
git = lambda *x: subprocess.run(["git", "-C", str(REPO), *x], capture_output=True, text=True).stdout.strip()
man = {"timestamp": datetime.datetime.now().isoformat(timespec="seconds"), "git_commit": git("rev-parse", "HEAD"),
       "script_sha256": sha(__file__), "ks": KS, "min_cells": MIN_CELLS, "min_sample_cells": MIN_SAMPLE_CELLS,
       "data_version": {o: sha(ROOT / f"results/{o}/mad_sweep_full/manifest.json") for o in ("homo_sapiens", "mus_musculus")},
       "inputs": inputs, "outputs": {n: sha(OUT / n) for n in ("mad_celltype_loss_per_study.tsv", "mad_celltype_loss_summary.tsv", "mad_celltype_loss_per_sample.tsv",
                                                      "mad_celltype_loss_per_sample_by_study.tsv", "mad_celltype_loss_per_sample_summary.tsv",
                                                      "mad_celltype_loss_per_sample_optimal_k.tsv", "mad_celltype_loss_per_sample_optimal_k_by_study.tsv",
                                                      "mad_celltype_loss_per_sample_optimal_k_summary.tsv")}}
(OUT / "manifest.json").write_text(json.dumps(man, indent=1))
pd.set_option("display.width", 250)
print("unjoined labeled cells per study:", ps.groupby(["organism", "study"]).n_unjoined.first().to_dict())
cols = ["organism", "family", "n_studies", "median_frac_combined_k2", "min_frac_combined_k2", "max_frac_combined_k2",
        "median_ratio_combined_k2", "median_frac_combined_k5", "median_ratio_combined_k5",
        "median_frac_umi_k2", "median_frac_genes_k2", "median_frac_mito_k2", "median_frac_resid_k2"]
print(summ[cols].round(3).to_string())
