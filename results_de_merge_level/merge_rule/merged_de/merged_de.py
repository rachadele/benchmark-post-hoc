#!/usr/bin/env python3
"""Pooled (10-cohort) DE of each candidate merged type and its agreement with author-label DE.

Pipeline side: the merged type's pseudobulk is the sum of its members' v2.2.0 per-donor pseudobulk
counts, expressing-cell counts, kept cells and library sizes (as de_reproducibility/per_cohort_limma.R;
pseudobulks are sums over cells, so this equals pseudobulking the merged label). The sum is fitted with
the unchanged psychENCODE-reanalysis/bin/limma_voom_analysis.R (env r4.3, the pipeline's env) with the
settings of results_v2.2.0_limma_10cohort_2026-12 (metadata meta/, min_cells_per_sample 0,
min_cells_per_gene 3, min_variance 0.01, cell_counts given).
Author side: the author types that map to the members (assets/author_to_pipeline_map.subclass.json, as
merged_author_de_agreement.py) are summed the same way from the v2.2.0 author pseudobulks and fitted
the same way.
Agreement: as aggregate_pairwise.py (inner join on gene, Spearman of the limma moderated t, per contrast),
averaged over the Figure 4 contrasts (utils.CONTRAST_DISPLAY) present in both, as
merged_author_de_agreement.py (mean_rho_t). Members are scored the same way from the v2.2.0 merged-author
arm (author types summed per pipeline label), and the v6 panel D value (mean over author types) is kept.
Method check: the summed four-way vascular pseudobulk vs the subclassvasc run's own brain.vascular.cell DE.
Run: python merged_de.py <scratch_dir>   (writes tables to the folder of this script)
"""
import datetime
import hashlib
import json
import os
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
SCRATCH = sys.argv[1]
REPO = "/space/grp/rschwartz/rschwartz/psychENCODE-reanalysis"
RUN = f"{REPO}/results_v2.2.0_limma_10cohort_2026-12"
VASC = f"{REPO}/results_subclassvasc_limma_10cohort_2026-12-09"
PB_PIPE = f"{RUN}/pseudobulks/pavlab_subclass/ct_10"
PB_AUTH = f"{RUN}/pseudobulks/author/ct_10"
META = f"{RUN}/meta"
DE_PIPE = f"{RUN}/de_10cohort/author_submitted_false/subclass/limma_voom/gemma"
DE_AUTH_MERGED = f"{RUN}/de_10cohort/merged/author_submitted_true/subclass/limma_voom/gemma"
VASC_PIPE = f"{VASC}/de_10cohort/author_submitted_false/subclass/limma_voom/gemma/brain.vascular.cell"
VASC_AUTH = f"{VASC}/de_10cohort/merged/author_submitted_true/subclass/limma_voom/gemma/brain.vascular.cell"
VASC_AGREE = f"{VASC}/de_10cohort/merged/de_agreement/celltype_merged.tsv"
LIMMA = f"{REPO}/bin/limma_voom_analysis.R"
RSCRIPT = "/home/rschwartz/anaconda3/envs/r4.3/bin/Rscript"
AMAP = f"{REPO}/assets/author_to_pipeline_map.subclass.json"
PANEL_D = f"{HERE}/../noise_floor_family/v6/panel_d_by_type.tsv"
CONTRASTS = ["Disorder_Schizophrenia_vs_Control", "Disorder_Bipolar.Disorder_vs_Control", "Disorder_ASD_vs_Control",
             "Disorder_MDD_vs_Control", "Disorder_PTSD_vs_Control", "Disorder_Williams.Syndrome_vs_Control",
             "Age_death", "Biological_Sex_male_vs_female"]   # utils.CONTRAST_DISPLAY keys
S = {"IT": "L2.3.6.intratelencephalic.projecting.glutamatergic.neuron",
     "L5 ET": "L5.extratelencephalic.projecting.glutamatergic.cortical.neuron",
     "L6 CT": "corticothalamic.projecting.glutamatergic.cortical.neuron",
     "L6b": "L6b.glutamatergic.cortical.neuron", "L5/6 NP": "near.projecting.glutamatergic.cortical.neuron",
     "LAMP5": "lamp5.GABAergic.cortical.interneuron", "SNCG": "sncg.GABAergic.cortical.interneuron",
     "PAX6": "PAX6.GABAergic.cortical.interneuron", "VIP": "VIP.GABAergic.interneuron",
     "PVALB": "pvalb.GABAergic.cortical.interneuron", "Chand": "chandelier.pvalb.GABAergic.cortical.interneuron",
     "SST": "sst.GABAergic.cortical.interneuron", "PC": "pericyte", "VLMC": "vascular.leptomeningeal.cell",
     "SMC": "smooth.muscle.cell", "Endo": "endothelial.cell", "Erythroid": "erythroid.lineage.cell",
     "Myeloid": "myeloid.cell", "T Cell": "T.cell"}
# panel D (v6) benchmark-type names
PD_NAME = {"IT": "L2/3-6 IT", "Chand": "Chandelier", "PC": "Pericyte", "Endo": "Endothelial"}
# order: priority and vascular first (task step 4), then the rest
PAIRS = [("PC", "VLMC"), ("SMC", "VLMC"), ("Endo", "VLMC"), ("Endo", "PC"), ("Endo", "SMC"), ("Endo", "Erythroid"),
         ("Endo", "PC", "SMC", "VLMC"),
         ("IT", "L5 ET"), ("L6 CT", "L6b"), ("IT", "L6b"), ("L5 ET", "L6b"), ("IT", "L5/6 NP"), ("SNCG", "PAX6"),
         ("PVALB", "Chand"), ("LAMP5", "SNCG"), ("VIP", "SNCG"), ("LAMP5", "PAX6"), ("PAX6", "SST"), ("PVALB", "SST"),
         ("LAMP5", "SST"), ("Myeloid", "T Cell")]
NJOBS = 8

amap = json.load(open(AMAP))
authors_of = {}
for t, lab in amap.items():
    authors_of.setdefault(lab, []).append(t)
meta_ids = set()
for f in sorted(os.listdir(META)):
    if f.endswith("_sample_meta.tsv"):
        meta_ids |= set(pd.read_csv(os.path.join(META, f), sep="\t", dtype=str)["Individual_ID"])


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for c in iter(lambda: fh.read(1 << 20), b""):
            h.update(c)
    return h.hexdigest()


def rd(p):
    return pd.read_csv(p, sep="\t", index_col="feature_name")


def build(name, pb_dir, cts, outdir):
    """Sum per-donor pseudobulks of cts; write <name>_{pseudobulk_matrix,gene_ncells}.tsv.gz and cell_counts."""
    cnt = nc = None
    for ct in cts:
        a, b = rd(f"{pb_dir}/{ct}/{ct}_pseudobulk_matrix.tsv.gz"), rd(f"{pb_dir}/{ct}/{ct}_gene_ncells.tsv.gz")
        if cnt is None:
            cnt, nc = a, b
        else:
            assert a.index.equals(cnt.index) and b.index.equals(nc.index)
            cnt, nc = cnt.add(a, fill_value=0), nc.add(b, fill_value=0)   # union of donors, absent = 0
    cnt, nc = cnt.fillna(0), nc.fillna(0)
    cc = pd.read_csv(f"{pb_dir}/cell_counts.tsv", sep="\t", dtype={"sample": str})
    cc = cc[cc["ct"].isin(cts)].groupby(["study", "sample"], as_index=False)[["n_kept", "lib_size"]].sum()
    cc = cc[cc["lib_size"] > 0].assign(ct=name)
    os.makedirs(outdir, exist_ok=True)
    pm, gn, cf = (f"{outdir}/{name}_pseudobulk_matrix.tsv.gz", f"{outdir}/{name}_gene_ncells.tsv.gz",
                  f"{outdir}/cell_counts.tsv")
    cnt.to_csv(pm, sep="\t", float_format="%.10g")
    nc.to_csv(gn, sep="\t", float_format="%.10g")
    cc[["study", "sample", "ct", "n_kept", "lib_size"]].to_csv(cf, sep="\t", index=False)
    # donors in the fit: library size > 0, in the matrix and in the metadata (as limma_voom_analysis.R)
    don = cc[cc["sample"].isin(cnt.columns) & cc["sample"].isin(meta_ids)]
    return pm, gn, cf, don


def fit(side, unit, pb_dir, cts):
    name = unit.replace(" + ", "__").replace("/", "_").replace(" ", "_")
    d = f"{SCRATCH}/{side}/{name}"
    t0 = time.time()
    pm, gn, cf, don = build(name, pb_dir, cts, d)
    with open(f"{d}/limma.log", "w") as log:
        r = subprocess.run([RSCRIPT, LIMMA, "--pseudobulk_matrix", pm, "--metadata", META, "--cell_type", name,
                            "--min_cells_per_sample", "0", "--min_cells_per_gene", "3", "--min_variance", "0.01",
                            "--cell_counts", cf, "--gene_ncells", gn], cwd=d, stdout=log, stderr=subprocess.STDOUT)
    if r.returncode:
        raise RuntimeError(f"limma failed for {side} {unit}; see {d}/limma.log")
    print(f"{side} {unit}: {len(don)} donors, {time.time() - t0:.0f} s", flush=True)
    return {"side": side, "unit": unit, "dir": d, "name": name, "donors": don}


def read_de(d, name):
    """contrast -> DataFrame(gene, stat, padj) for the Figure 4 contrasts present."""
    out = {}
    for c in CONTRASTS:
        f = f"{d}/{c}/{c}_{name}_results.tsv"
        if os.path.exists(f):
            out[c] = pd.read_csv(f, sep="\t", usecols=["gene", "stat", "padj"])
    return out


def agreement(a, b):
    """mean over shared contrasts of Spearman(stat) on genes in both (aggregate_pairwise.py)."""
    rhos = {}
    for c in CONTRASTS:
        if c in a and c in b:
            m = a[c].merge(b[c], on="gene", suffixes=("_a", "_b"), how="inner")
            rhos[c] = m["stat_a"].astype(float).corr(m["stat_b"].astype(float), method="spearman")
    return (float(np.mean(list(rhos.values()))) if rhos else np.nan), len(rhos)


def t_table(de):
    return pd.concat([v.set_index("gene")["stat"].rename(c) for c, v in de.items()], axis=1)


def main():
    started = datetime.datetime.now().astimezone().isoformat()
    os.makedirs(f"{HERE}/data/t", exist_ok=True)
    jobs = []
    for p in PAIRS:
        unit = " + ".join(p)
        jobs.append(("pipeline", unit, PB_PIPE, [S[m] for m in p]))
        auth = [authors_of.get(S[m], []) for m in p]
        if all(auth):
            jobs.append(("author", unit, PB_AUTH, sum(auth, [])))
    with ThreadPoolExecutor(NJOBS) as ex:
        res = list(ex.map(lambda j: fit(*j), jobs))
    R = {(r["side"], r["unit"]): r for r in res}

    pd_cur = pd.read_csv(PANEL_D, sep="\t").set_index("benchmark_type")["rho_t"]
    pipe_de = {m: read_de(f"{DE_PIPE}/{S[m]}", S[m]) for m in S}
    auth_de = {m: read_de(f"{DE_AUTH_MERGED}/{S[m]}", S[m]) for m in S if os.path.isdir(f"{DE_AUTH_MERGED}/{S[m]}")}
    rows = []
    for p in PAIRS:
        unit = " + ".join(p)
        pr = R[("pipeline", unit)]
        pde = read_de(pr["dir"], pr["name"])
        t_table(pde).to_csv(f"{HERE}/data/t/{pr['name']}_pipeline_t.tsv.gz", sep="\t", float_format="%.6g")
        don = pr["donors"]
        row = {"pair": unit, "n_members": len(p)}
        for i, m in enumerate(p, 1):
            row[f"member_{i}"] = m
            row[f"agree_{i}_panelD_v6"] = pd_cur.get(PD_NAME.get(m, m), np.nan)
            row[f"agree_{i}"] = agreement(auth_de[m], pipe_de[m])[0] if m in auth_de else np.nan
        if ("author", unit) in R:
            ar = R[("author", unit)]
            ade = read_de(ar["dir"], ar["name"])
            t_table(ade).to_csv(f"{HERE}/data/t/{ar['name']}_author_t.tsv.gz", sep="\t", float_format="%.6g")
            row["agree_merged"], row["n_contrasts"] = agreement(ade, pde)
            row["author_types_merged"] = ";".join(sum([authors_of[S[m]] for m in p], []))
        else:
            row["agree_merged"], row["n_contrasts"] = np.nan, 0
            row["author_types_merged"] = "none for " + ", ".join(m for m in p if not authors_of.get(S[m]))
        best = np.nanmax([row[f"agree_{i}"] for i in range(1, len(p) + 1)]) if any(
            pd.notna(row[f"agree_{i}"]) for i in range(1, len(p) + 1)) else np.nan
        row["agree_better_member"] = best
        row["diff_vs_better_member"] = row["agree_merged"] - best
        row["n_cohorts"] = don["study"].nunique()
        row["n_donors"] = len(don)
        row["median_cells_per_donor"] = float(don.loc[don["n_kept"] > 0, "n_kept"].median())
        row["n_de_fdr05_scz"] = int((pde["Disorder_Schizophrenia_vs_Control"]["padj"] < 0.05).sum()) \
            if "Disorder_Schizophrenia_vs_Control" in pde else np.nan
        row["n_de_fdr05_any_contrast"] = len(set().union(*[set(v.loc[v["padj"] < 0.05, "gene"]) for v in pde.values()]))
        rows.append(row)
    cols = ["pair", "n_members", "member_1", "member_2", "member_3", "member_4", "agree_1", "agree_2", "agree_3",
            "agree_4", "agree_1_panelD_v6", "agree_2_panelD_v6", "agree_3_panelD_v6", "agree_4_panelD_v6",
            "agree_merged", "agree_better_member", "diff_vs_better_member", "n_contrasts", "n_cohorts", "n_donors",
            "median_cells_per_donor", "n_de_fdr05_scz", "n_de_fdr05_any_contrast", "author_types_merged"]
    tab = pd.DataFrame(rows).reindex(columns=cols)
    tab.to_csv(f"{HERE}/merged_de_agreement.tsv", sep="\t", index=False, float_format="%.4f")

    # method check: summed four-way vascular vs the subclassvasc run's own DE
    unit = "Endo + PC + SMC + VLMC"
    pr, ar = R[("pipeline", unit)], R[("author", unit)]
    mine_p, mine_a = read_de(pr["dir"], pr["name"]), read_de(ar["dir"], ar["name"])
    run_p, run_a = read_de(VASC_PIPE, "brain.vascular.cell"), read_de(VASC_AUTH, "brain.vascular.cell")
    chk = []
    for side, mine, run in (("pipeline", mine_p, run_p), ("author", mine_a, run_a)):
        for c in CONTRASTS:
            if c in mine and c in run:
                m = mine[c].merge(run[c], on="gene", suffixes=("_mine", "_run"), how="inner")
                chk.append({"side": side, "contrast": c, "genes_mine": len(mine[c]), "genes_run": len(run[c]),
                            "genes_shared": len(m),
                            "spearman_t": m["stat_mine"].corr(m["stat_run"], method="spearman")})
    chk = pd.DataFrame(chk)
    chk.to_csv(f"{HERE}/method_check_vascular.tsv", sep="\t", index=False, float_format="%.5f")
    vasc_run = pd.read_csv(VASC_AGREE, sep="\t").set_index("celltype").loc["brain.vascular.cell", "mean_rho_t"]
    summary = {"min_spearman_t_pipeline": float(chk.loc[chk.side == "pipeline", "spearman_t"].min()),
               "min_spearman_t_author": float(chk.loc[chk.side == "author", "spearman_t"].min()),
               "contrasts_compared": int((chk.side == "pipeline").sum()),
               "agreement_mine": float(tab.set_index("pair").loc[unit, "agree_merged"]),
               "agreement_subclassvasc_run": float(vasc_run),
               "pass": bool(chk["spearman_t"].min() > 0.99)}
    json.dump(summary, open(f"{HERE}/method_check_vascular.json", "w"), indent=1)
    print(json.dumps(summary))
    pd.set_option("display.width", 250)
    print(tab.drop(columns=["author_types_merged"]).round(3).to_string(index=False))

    inputs = [LIMMA, AMAP, PANEL_D, VASC_AGREE, f"{PB_PIPE}/cell_counts.tsv", f"{PB_AUTH}/cell_counts.tsv"]
    outs = sorted([f"{HERE}/{f}" for f in os.listdir(HERE) if f.endswith((".tsv", ".json")) and f != "manifest.json"]
                  + [f"{HERE}/data/t/{f}" for f in os.listdir(f"{HERE}/data/t")])
    man = {"script": os.path.abspath(__file__), "script_sha256": sha256(os.path.abspath(__file__)),
           "data_version": "PsychENCODE 10 cohorts; sc-annotation-pipeline v2.2.0 subclass pseudobulks "
                           "(results_v2.2.0_limma_10cohort_2026-12, pseudobulks built 2026-12-03); "
                           "limma-voom r4.3 env; check vs results_subclassvasc_limma_10cohort_2026-12-09",
           "started": started, "finished": datetime.datetime.now().astimezone().isoformat(),
           "scratch_dir": SCRATCH,
           "inputs_sha256": {f: sha256(f) for f in inputs},
           "inputs_mtime": {f: datetime.datetime.fromtimestamp(os.path.getmtime(f)).astimezone().isoformat()
                            for f in inputs},
           "outputs_sha256": {f: sha256(f) for f in outs}}
    json.dump(man, open(f"{HERE}/manifest.json", "w"), indent=1)


if __name__ == "__main__":
    main()
