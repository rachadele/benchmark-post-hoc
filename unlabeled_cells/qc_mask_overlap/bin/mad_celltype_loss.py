#!/usr/bin/env python
"""Which author cell types does a stricter MAD filter remove? Labeled cells flagged at k = 2 vs k = 5, per cell type.

Run: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python bin/mad_celltype_loss.py   (from qc_mask_overlap/; saved outputs only)
Per-cell MAD distances: results/<organism>/mad_sweep_full/cell_distances.tsv.gz (bin/mad_sweep.py --full_roc; per sample,
log1p UMI and log1p genes two-sided, % mito upper side, d_resid the pipeline's genes-vs-counts residual; d_combined =
largest available of the four). A cell is flagged at k
when its distance > k. Labeled cells only (unlabeled = False), Figure S4 studies only (as mad_optimal_k.py).
Author cell type: <gemma_dir>/cell_type_assignments/<study>.celltypes.tsv (bin/studies.py), mapped to the benchmark
subclass with annotation-benchmark/meta/relabel_{homo_sapiens,mus_musculus}/<study>_relabel.tsv, then to the census-map
family (meta/census_map_human.tsv, census_map_mouse_author.tsv: the family of the first column holding the label; labels
not in the map, such as "Neuron", are kept). Per study and family with >= MIN_CELLS labeled cells: fraction flagged at
k = 2 and k = 5 (combined and each metric), and the ratio to the study's overall labeled fraction flagged at that k
(1 = removed in proportion). Then median, min and max over studies per organism and family.
Writes results/mad_celltype_loss/: mad_celltype_loss_per_study.tsv, mad_celltype_loss_summary.tsv, manifest.json.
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


rows, inputs = [], {}
for o in ("homo_sapiens", "mus_musculus"):
    cd_f, sw_f = ROOT / f"results/{o}/mad_sweep_full/cell_distances.tsv.gz", ROOT / f"results/{o}/mad_sweep_full/mad_sweep_full.tsv"
    inputs[str(cd_f)], inputs[str(CMAP[o])] = sha(cd_f), sha(CMAP[o])
    sw = pd.read_csv(sw_f, sep="\t", usecols=["study", "in_fig_s4"])
    studies = sorted(s for s in sw.loc[sw.in_fig_s4.astype(str) == "True", "study"].unique() if not s.startswith("pooled"))
    cd = pd.read_csv(cd_f, sep="\t", dtype={"sample_id": str, "cell_id": str})
    cd = cd[(cd.unlabeled.astype(str) == "False") & cd.study.isin(studies)]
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
git = lambda *x: subprocess.run(["git", "-C", str(REPO), *x], capture_output=True, text=True).stdout.strip()
man = {"timestamp": datetime.datetime.now().isoformat(timespec="seconds"), "git_commit": git("rev-parse", "HEAD"),
       "script_sha256": sha(__file__), "ks": KS, "min_cells": MIN_CELLS,
       "data_version": {o: sha(ROOT / f"results/{o}/mad_sweep_full/manifest.json") for o in ("homo_sapiens", "mus_musculus")},
       "inputs": inputs, "outputs": {n: sha(OUT / n) for n in ("mad_celltype_loss_per_study.tsv", "mad_celltype_loss_summary.tsv")}}
(OUT / "manifest.json").write_text(json.dumps(man, indent=1))
pd.set_option("display.width", 250)
print("unjoined labeled cells per study:", ps.groupby(["organism", "study"]).n_unjoined.first().to_dict())
cols = ["organism", "family", "n_studies", "median_frac_combined_k2", "min_frac_combined_k2", "max_frac_combined_k2",
        "median_ratio_combined_k2", "median_frac_combined_k5", "median_ratio_combined_k5",
        "median_frac_umi_k2", "median_frac_genes_k2", "median_frac_mito_k2", "median_frac_resid_k2"]
print(summ[cols].round(3).to_string())
