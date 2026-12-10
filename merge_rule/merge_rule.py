#!/usr/bin/env python3
"""One rule for merging human subclasses: confusion, F1 gain, reference coverage and DE agreement.

Inputs
- counts_scvi_rf_500.tsv.gz (build_counts.py): per-sample author x predicted subclass counts, scVI RF, 500 reference
  cells per type, threshold 0, 11 references, 911 samples, 9 studies.
- label_results.tsv.gz of homo_sapiens_three_classifier_cmc_only_relabel_2026-11-20: reference support per type
  (a type is absent from a reference when ref_support is 0 at scvi_rf / 500 / cutoff 0).
- psychENCODE-reanalysis DE: celltype_summary.tsv of the plain-subclass v2.2.0 run and of the subclassvasc run, and
  the limma-voom tables (8 contrasts) for numbers of DE genes (adj.P.Val < 0.05).

Rule versions (Rachel, 2026-12-10): "all" (MAIN) = mean over all 11 references, so confusion caused by a type being
absent from a reference counts; "with" (secondary) = only references that contain A; "dep" = whole cortex only.
Settings: "deployed" = whole cortex reference; "all_refs" = mean over the 11 references; "refs_with_A" / "refs_without_A"
= only references that do / do not contain the author type A.
Averaging: rate per sample (and reference), mean per study (over samples, then references), mean across studies.
Cells are never pooled; cell counts are context.
Labels: author subclass-level types only (coarse author labels such as "Immune" or "GABAergic" are excluded). The scorer
already stored class-level predictions for cells whose author label also sits at class level; for L2/3-6 IT cells this
hides which deep-layer type was predicted (only "deep layer non-IT" is visible). Predicted counts (precision) miss
predictions on such coarse-label cells, as in deep_layer_split.

Run: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python -I merge_rule.py
"""
import concurrent.futures as cf
import datetime as dt
import hashlib
import itertools as it
import json
import os

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

HERE = os.path.dirname(os.path.abspath(__file__))
COUNTS = f"{HERE}/counts_scvi_rf_500.tsv.gz"
LR = ("/space/grp/rschwartz/rschwartz/evaluation_summary.nf/2024-07-01/homo_sapiens_three_classifier_cmc_only_relabel_"
      "2026-11-20/100/dataset_id/SCT/gap_false/aggregated_results/files/label_results.tsv.gz")
PE = "/space/grp/rschwartz/rschwartz/psychENCODE-reanalysis"
V22 = f"{PE}/results_v2.2.0_limma_10cohort_2026-12/de_10cohort"
VASC = f"{PE}/results_subclassvasc_limma_10cohort_2026-12-09/de_10cohort"
RENAME = "/space/grp/rschwartz/rschwartz/sc-annotation-pipeline-rachel-dev/assets/rename_cells_homo_sapiens.tsv"
GEMMA_REPORT = "/space/grp/rschwartz/rschwartz/benchmark-tracking/unattended/runs/subclassvasc2_20261209T1307/REPORT.md"
DEPLOYED_REF = "whole_cortex"
THRESHOLDS = [0.15, 0.25, 0.35]
MIN_STUDIES = 2
CONTRASTS = ["Age_death", "Biological_Sex_male_vs_female", "Disorder_ASD_vs_Control",
             "Disorder_Bipolar.Disorder_vs_Control", "Disorder_MDD_vs_Control", "Disorder_PTSD_vs_Control",
             "Disorder_Schizophrenia_vs_Control", "Disorder_Williams.Syndrome_vs_Control"]

LINEAGE = {
    "excitatory": ["L2/3-6 IT", "L5 ET", "L5/6 NP", "L6 CT", "L6b"],
    "inhibitory": ["LAMP5", "VIP", "SNCG", "PAX6", "PVALB", "SST", "Chandelier"],
    "glia": ["Astrocyte", "Oligodendrocyte", "OPC"],
    "vascular": ["Endothelial", "Pericyte", "SMC", "VLMC", "Erythroid"],
    "immune": ["Microglia", "Macrophage", "Myeloid", "B Cell", "T Cell"],
}
LIN = {t: l for l, ts in LINEAGE.items() for t in ts}
TYPES = list(LIN)
# benchmark subclass -> PsychENCODE author DE type(s) it corresponds to (several author types for taxonomy merges)
TO_AUTHOR = {"Astrocyte": ["Astro"], "Oligodendrocyte": ["Oligo"], "OPC": ["OPC"], "Microglia": ["Micro"],
             "PVALB": ["Pvalb"], "Chandelier": ["Chandelier"], "VIP": ["Vip"], "SNCG": ["Sncg"], "PAX6": ["Pax6"],
             "SST": ["Sst", "Sst_Chodl"], "LAMP5": ["Lamp5", "Lamp5_Lhx6"],
             "L2/3-6 IT": ["L2.3_IT", "L4_IT", "L5_IT", "L6_IT", "L6_IT_Car3"], "L5 ET": ["L5_ET"],
             "L5/6 NP": ["L5.6_NP"], "L6 CT": ["L6_CT"], "L6b": ["L6b"], "Endothelial": ["Endo"],
             "Pericyte": ["PC"], "SMC": ["SMC"], "VLMC": ["VLMC"], "Macrophage": ["Immune"], "Myeloid": ["Immune"],
             "B Cell": ["Immune"], "T Cell": ["Immune"], "Erythroid": []}
# pipeline-arm DE folder names
PIPE_DIR = {"Astrocyte": "astrocyte", "Oligodendrocyte": "oligodendrocyte", "OPC": "oligodendrocyte.precursor.cell",
            "Microglia": "microglial.cell", "PVALB": "pvalb.GABAergic.cortical.interneuron",
            "Chandelier": "chandelier.pvalb.GABAergic.cortical.interneuron", "VIP": "VIP.GABAergic.interneuron",
            "SNCG": "sncg.GABAergic.cortical.interneuron", "PAX6": "PAX6.GABAergic.cortical.interneuron",
            "SST": "sst.GABAergic.cortical.interneuron", "LAMP5": "lamp5.GABAergic.cortical.interneuron",
            "L2/3-6 IT": "L2.3.6.intratelencephalic.projecting.glutamatergic.neuron",
            "L5 ET": "L5.extratelencephalic.projecting.glutamatergic.cortical.neuron",
            "L5/6 NP": "near.projecting.glutamatergic.cortical.neuron",
            "L6 CT": "corticothalamic.projecting.glutamatergic.cortical.neuron",
            "L6b": "L6b.glutamatergic.cortical.neuron", "Endothelial": "endothelial.cell", "Pericyte": "pericyte",
            "SMC": "smooth.muscle.cell", "VLMC": "vascular.leptomeningeal.cell", "Macrophage": "macrophage",
            "Myeloid": "myeloid.cell", "B Cell": "B.cell", "T Cell": "T.cell", "Erythroid": "erythroid.lineage.cell"}
# today's merges (subclassvasc, 18 DE types). Taxonomy merges have no split in any benchmark reference.
TODAY = {
    "vascular four-way": {"kind": "confusion", "members": ["Endothelial", "Pericyte", "SMC", "VLMC"]},
    "pericyte + VLMC only": {"kind": "confusion", "members": ["Pericyte", "VLMC"]},
    "immune (non-microglial)": {"kind": "confusion", "members": ["Macrophage", "Myeloid", "B Cell", "T Cell"]},
    "IT pooling": {"kind": "taxonomy", "members": ["L2.3_IT", "L4_IT", "L5_IT", "L6_IT", "L6_IT_Car3"]},
    "Lamp5 + Lamp5 Lhx6": {"kind": "taxonomy", "members": ["Lamp5", "Lamp5_Lhx6"]},
    "Sst + Sst Chodl": {"kind": "taxonomy", "members": ["Sst", "Sst_Chodl"]},
}


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


def study_avg(df, val, keys):
    """df has one row per (keys, study, query, reference). Mean over samples per study x reference, then over
    references per study, then across studies."""
    s1 = df.groupby(keys + ["study", "reference"])[val].mean().reset_index()
    s2 = s1.groupby(keys + ["study"])[val].mean().reset_index()
    out = s2.groupby(keys)[val].agg(["mean", "std", "size"]).rename(
        columns={"mean": val, "std": f"{val}_sd_across_studies", "size": "n_studies"}).reset_index()
    return out, s2


def coverage():
    t = pd.read_csv(LR, sep="\t", usecols=["reference", "label", "key", "cutoff", "method", "subsample_ref",
                                           "ref_support"])
    t = t[(t.key == "subclass") & (t.cutoff == 0) & (t.method == "scvi_rf") & (t.subsample_ref == 500)]
    t["reference"] = t.reference.str.replace(" ", "_")
    cov = t.groupby(["label", "reference"]).ref_support.max().reset_index()
    return {(r.label, r.reference) for r in cov[cov.ref_support > 0].itertuples()}, sorted(cov.reference.unique())


def confusion(c, has, refs):
    """rate A->B per sample x reference for sibling ordered pairs; also A->'deep layer non-IT' for L2/3-6 IT."""
    a = c[c.author_subclass.isin(TYPES)]
    n = a.groupby(["study", "query", "reference", "author_subclass"]).n.sum().rename("n_A").reset_index()
    pairs = [(x, y) for l in LINEAGE.values() for x in l for y in l]  # x == y: share correct
    pairs += [("L2/3-6 IT", "deep layer non-IT")]
    x = a.groupby(["study", "query", "reference", "author_subclass", "predicted_subclass"]).n.sum().reset_index()
    rows = []
    for A, B in pairs:
        base = n[n.author_subclass == A]
        hit = x[(x.author_subclass == A) & (x.predicted_subclass == B)][["study", "query", "reference", "n"]]
        m = base.merge(hit, how="left", on=["study", "query", "reference"]).fillna({"n": 0})
        rows.append(m.assign(A=A, B=B, rate=m.n / m.n_A))
    r = pd.concat(rows, ignore_index=True)
    r["ref_has_A"] = [(A, ref) in has for A, ref in zip(r.A, r.reference)]
    r["ref_has_B"] = [(B, ref) in has for B, ref in zip(r.B, r.reference)]
    return r


def summarize_conf(r):
    sets = {"deployed": r[r.reference == DEPLOYED_REF], "all_refs": r,
            "refs_with_A": r[r.ref_has_A], "refs_without_A": r[~r.ref_has_A]}
    out, per_study = [], []
    for name, d in sets.items():
        if d.empty:
            continue
        s, st = study_avg(d, "rate", ["A", "B"])
        cells = d.groupby(["A", "B"]).agg(cells_A=("n_A", "sum"), cells_A_to_B=("n", "sum"),
                                           n_samples=("query", "nunique"),
                                           n_refs_without_A=("ref_has_A", lambda v: 0)).reset_index()
        nref_wo = d[~d.ref_has_A].groupby(["A", "B"]).reference.nunique().rename("n_refs_without_A")
        cells = cells.drop(columns="n_refs_without_A").merge(nref_wo, how="left", on=["A", "B"]).fillna(
            {"n_refs_without_A": 0})
        s = s.merge(cells, on=["A", "B"])
        for thr in THRESHOLDS:
            k = st[st.rate >= thr].groupby(["A", "B"]).size().rename(f"n_studies_ge_{int(thr * 100)}")
            s = s.merge(k, how="left", on=["A", "B"]).fillna({f"n_studies_ge_{int(thr * 100)}": 0})
        out.append(s.assign(setting=name))
        per_study.append(st.assign(setting=name))
    s = pd.concat(out, ignore_index=True)
    s["lineage"] = s.A.map(LIN)
    return s, pd.concat(per_study, ignore_index=True)


def f1_table(c, has, groups):
    """per-sample F1 for each single type and each merged group (tuple of types), deployed and refs containing all
    members; author support > 0 in the sample."""
    a = c.copy()
    out = []
    for g in groups:
        gs = set(g)
        yt = a.author_subclass.isin(gs)
        yp = a.predicted_subclass.isin(gs)
        d = a.assign(tp=a.n * (yt & yp), nt=a.n * yt, npd=a.n * yp)
        s = d.groupby(["study", "query", "reference"])[["tp", "nt", "npd"]].sum().reset_index()
        s = s[s.nt > 0]
        s["f1"] = 2 * s.tp / (s.nt + s.npd)
        s["ref_has_all"] = [all((m, ref) in has for m in g) for ref in s.reference]
        out.append(s.assign(group=" + ".join(g)))
    return pd.concat(out, ignore_index=True)


def summarize_f1(f):
    res = []
    f = f.assign(ref_has_all=f.ref_has_all.astype(bool))
    for name, d in {"deployed": f[f.reference == DEPLOYED_REF], "all_refs": f,
                    "all_refs_with_type": f[f.ref_has_all]}.items():
        s, _ = study_avg(d, "f1", ["group"])
        cells = d.groupby("group").nt.sum().rename("author_cells")
        res.append(s.merge(cells, on="group").assign(setting=name))
    return pd.concat(res, ignore_index=True)


def components(pairs):
    parent = {}

    def find(x):
        parent.setdefault(x, x)
        while parent[x] != x:
            x = parent[x]
        return x
    for a, b in pairs:
        parent[find(a)] = find(b)
    g = {}
    for x in list(parent):
        g.setdefault(find(x), set()).add(x)
    return [sorted(v) for v in g.values() if len(v) > 1]


def de_counts_one(arg):
    run, arm, folder, contrast = arg
    p = f"{run}/author_submitted_{arm}/subclass/limma_voom/gemma/{folder}/{contrast}/{contrast}_{folder}_results.tsv"
    if not os.path.exists(p):
        return dict(run=run, arm=arm, folder=folder, contrast=contrast, n_de_fdr05=np.nan, n_genes=np.nan, path=p)
    d = pd.read_csv(p, sep="\t", usecols=["adj.P.Val"])
    return dict(run=run, arm=arm, folder=folder, contrast=contrast, n_de_fdr05=int((d["adj.P.Val"] < 0.05).sum()),
                n_genes=len(d), path=p)


def main():
    started = dt.datetime.now().astimezone().isoformat(timespec="seconds")
    has, refs = coverage()
    c = pd.read_csv(COUNTS, sep="\t", dtype={"n": int})
    # check: author L2/3-6 IT cells never carry a raw deep-type subclass prediction (scorer rolled them up)
    it_deep = c[(c.author_subclass == "L2/3-6 IT") & c.predicted_subclass.isin(LINEAGE["excitatory"][1:])].n.sum()

    r = confusion(c, has, refs)
    conf, conf_study = summarize_conf(r)
    conf.round(4).to_csv(f"{HERE}/confusion_pairs.tsv", sep="\t", index=False)
    conf_study.round(4).to_csv(f"{HERE}/confusion_pairs_by_study.tsv", sep="\t", index=False)

    # candidate pairs: every unordered sibling pair + today's confusion-type groups
    upairs = [tuple(sorted(p)) for l in LINEAGE.values() for p in it.combinations(l, 2)]
    groups = [(t,) for t in TYPES] + upairs + [tuple(v["members"]) for v in TODAY.values() if v["kind"] == "confusion"]
    groups = list(dict.fromkeys(groups))
    f1 = summarize_f1(f1_table(c, has, groups))
    f1.round(4).to_csv(f"{HERE}/f1_groups.tsv", sep="\t", index=False)

    dep = conf[conf.setting == "deployed"].set_index(["A", "B"])
    allr = conf[conf.setting == "all_refs"].set_index(["A", "B"])
    withA = conf[conf.setting == "refs_with_A"].set_index(["A", "B"])
    wo = conf[conf.setting == "refs_without_A"].set_index(["A", "B"])
    F = {(s, g): v for s, g, v in zip(f1.setting, f1.group, f1.f1)}
    rows = []
    for a, b in upairs:
        row = dict(lineage=LIN[a], A=a, B=b)
        for tag, tb in (("dep", dep), ("all", allr), ("with", withA)):
            ab = tb.loc[(a, b)] if (a, b) in tb.index else None
            ba = tb.loc[(b, a)] if (b, a) in tb.index else None
            row[f"{tag}_A_to_B"] = ab.rate if ab is not None else np.nan
            row[f"{tag}_B_to_A"] = ba.rate if ba is not None else np.nan
            row[f"{tag}_studies_A"] = ab.n_studies if ab is not None else 0
            row[f"{tag}_studies_B"] = ba.n_studies if ba is not None else 0
            row[f"{tag}_cells_A"] = ab.cells_A if ab is not None else 0
            row[f"{tag}_cells_B"] = ba.cells_A if ba is not None else 0
            row[f"{tag}_sym"] = np.nanmax([row[f"{tag}_A_to_B"], row[f"{tag}_B_to_A"], -1])
            if row[f"{tag}_sym"] < 0:
                row[f"{tag}_sym"] = np.nan
            for thr in THRESHOLDS:
                k = f"n_studies_ge_{int(thr * 100)}"
                row[f"{tag}_{k}"] = max(ab[k] if ab is not None else 0, ba[k] if ba is not None else 0)
        sname = "deployed"
        fa, fb, fm = F.get((sname, a), np.nan), F.get((sname, b), np.nan), F.get((sname, f"{a} + {b}"), np.nan)
        row.update(dep_f1_A=fa, dep_f1_B=fb, dep_f1_merged=fm,
                   dep_f1_gain_vs_mean=(fm - np.nanmean([fa, fb])) if not (np.isnan(fm) or (np.isnan(fa) and np.isnan(fb))) else np.nan)
        for sname, tag in (("all_refs", "all"), ("all_refs_with_type", "with")):
            fa, fb, fm = F.get((sname, a), np.nan), F.get((sname, b), np.nan), F.get((sname, f"{a} + {b}"), np.nan)
            row.update({f"{tag}_f1_A": fa, f"{tag}_f1_B": fb, f"{tag}_f1_merged": fm,
                        f"{tag}_f1_gain_vs_mean": (fm - np.nanmean([fa, fb])) if not (np.isnan(fm) or (np.isnan(fa) and np.isnan(fb)))
                        else np.nan})
        # coverage artefact: confusion mostly from references that lack the type
        nA = sum((a, ref) not in has for ref in refs)
        nB = sum((b, ref) not in has for ref in refs)
        row.update(refs_without_A=nA, refs_without_B=nB,
                   A_to_B_refs_without_A=wo.loc[(a, b)].rate if (a, b) in wo.index else np.nan,
                   B_to_A_refs_without_B=wo.loc[(b, a)].rate if (b, a) in wo.index else np.nan)
        # A or B absent from at least one reference; "artefact" = the pair reaches 15% over all references but not
        # on the references that contain the types
        row["type_absent_from_some_reference"] = bool(nA or nB)
        row["coverage_artefact_flag"] = bool(row["all_sym"] >= 0.15 and not row["with_sym"] >= 0.15)
        rows.append(row)
    pt = pd.DataFrame(rows)

    # rule: merge when max(A->B, B->A) >= thr (study-weighted) and >= 2 studies reach thr in that pair
    rule_rows, passing = [], {}
    for tag in ("all", "with", "dep"):
        for thr in THRESHOLDS:
            k = f"{tag}_n_studies_ge_{int(thr * 100)}"
            ok = pt[(pt[f"{tag}_sym"] >= thr) & (pt[k] >= MIN_STUDIES)]
            pt[f"merge_{tag}_{int(thr * 100)}"] = pt.index.isin(ok.index)
            comp = components(list(zip(ok.A, ok.B)))
            passing[(tag, thr)] = comp
    pt.round(4).to_csv(f"{HERE}/merge_pairs.tsv", sep="\t", index=False)

    # DE: author-type agreement, cells, donors; number of DE genes
    keep = ["ct_author", "pipeline_label", "mean_rho", "benchmark_f1", "author_median_cells_per_donor",
            "author_donors_with_cells", "pipeline_median_cells_per_donor", "pipeline_donors_with_cells"]
    s22 = pd.read_csv(f"{V22}/de_agreement_vs_annotation/celltype_summary.tsv", sep="\t")[keep]
    svs = pd.read_csv(f"{VASC}/de_agreement_vs_annotation/celltype_summary.tsv", sep="\t")[keep]
    de = s22.merge(svs, on="ct_author", suffixes=("_v220", "_subclassvasc"))
    jobs = [(V22, "true", t, ct) for t in de.ct_author for ct in CONTRASTS]
    jobs += [(V22, "false", PIPE_DIR[t], ct) for t in TYPES for ct in CONTRASTS]
    jobs += [(VASC, "false", "brain.vascular.cell", ct) for ct in CONTRASTS]
    with cf.ThreadPoolExecutor(8) as ex:
        dc = pd.DataFrame(list(ex.map(de_counts_one, jobs)))
    dc["run"] = dc.run.map({V22: "v2.2.0", VASC: "subclassvasc"})
    dc.to_csv(f"{HERE}/de_gene_counts.tsv", sep="\t", index=False)
    med = dc.groupby(["run", "arm", "folder"]).n_de_fdr05.agg(["median", "sum", "count"]).reset_index()
    au = med[(med.arm == "true")].set_index("folder")
    de["author_n_de_median_per_contrast"] = de.ct_author.map(au["median"])
    de["author_n_de_total_8_contrasts"] = de.ct_author.map(au["sum"])
    # benchmark side: deployed F1 and max outgoing sibling confusion per type, mapped to author types
    dF = f1[(f1.setting == "deployed")].set_index("group").f1
    dconf = conf[(conf.setting == "deployed") & (conf.B != "deep layer non-IT") & (conf.A != conf.B)]
    out_max = dconf.groupby("A").rate.max()
    inv = {a: t for t, al in TO_AUTHOR.items() for a in al}
    inv["Immune"] = "Macrophage"  # pipeline label paired with author Immune in the DE comparison
    aF = f1[(f1.setting == "all_refs")].set_index("group").f1
    aconf = conf[(conf.setting == "all_refs") & (conf.B != "deep layer non-IT") & (conf.A != conf.B)]
    a_max = aconf.groupby("A").rate.max()
    de["benchmark_type"] = de.ct_author.map(inv)
    de["deployed_f1_type"] = de.benchmark_type.map(dF)
    de["deployed_max_sibling_confusion"] = de.benchmark_type.map(out_max)
    de["all_refs_f1_type"] = de.benchmark_type.map(aF)
    de["all_refs_max_sibling_confusion"] = de.benchmark_type.map(a_max)
    de["one_to_one"] = de.ct_author.map(lambda a: len(TO_AUTHOR.get(inv.get(a), [])) == 1
                                        and inv.get(a) not in ("Macrophage", "Myeloid", "B Cell", "T Cell"))
    pm = med[(med.arm == "false")].set_index(["run", "folder"])
    de["pipeline_n_de_median_v220"] = [pm["median"].get(("v2.2.0", PIPE_DIR.get(t)), np.nan) if isinstance(t, str)
                                       else np.nan for t in de.benchmark_type]
    de["pipeline_n_de_median_subclassvasc"] = [
        pm["median"].get(("subclassvasc", "brain.vascular.cell"), np.nan) if t in LINEAGE["vascular"]
        else pm["median"].get(("v2.2.0", PIPE_DIR.get(t)), np.nan) if isinstance(t, str) else np.nan
        for t in de.benchmark_type]
    de["rho_change_merged_minus_separate"] = de.mean_rho_subclassvasc - de.mean_rho_v220
    de.round(4).to_csv(f"{HERE}/de_by_type.tsv", sep="\t", index=False)

    # across types: does low F1 or high confusion go with low DE agreement?
    cor = []
    for scope, d in (("one_to_one_types", de[de.one_to_one]), ("all_author_types", de)):
        for x in ("all_refs_f1_type", "all_refs_max_sibling_confusion", "deployed_f1_type",
                  "deployed_max_sibling_confusion", "benchmark_f1_v220"):
            dd = d[["mean_rho_v220", x]].dropna()
            rho, p = spearmanr(dd.mean_rho_v220, dd[x])
            cor.append(dict(scope=scope, x=x, y="mean_rho_v220", n=len(dd), spearman=rho, p=p))
    pd.DataFrame(cor).round(4).to_csv(f"{HERE}/de_vs_benchmark_correlation.tsv", sep="\t", index=False)

    # versions: groups per threshold, merged DE type count, failed / thin subsets, reruns
    base_auth = list(de.ct_author)  # 27 author types
    gemma_failed = {"B Cell": 6, "Myeloid": 3, "L5 ET": 1}  # failed Gemma subsets, subclassvasc REPORT.md
    thin = set(de.loc[de.author_median_cells_per_donor_v220 < 10, "ct_author"])
    vers = []

    def version(name, conf_groups):
        lab = {a: a for a in base_auth}
        for t, al in TO_AUTHOR.items():  # taxonomy merges and immune class (author has one "Immune")
            for a in al:
                lab[a] = "+".join(al)
        for g in conf_groups:
            al = sorted({a for t in g for a in TO_AUTHOR[t]})
            key = "+".join(al)
            for a in al:
                for k2, v2 in list(lab.items()):
                    if v2 == lab[a]:
                        lab[k2] = key
        n = len(set(lab.values()))
        # a failed Gemma subset is assumed rescued once its pipeline type is merged with another type
        fail = sum(v for t, v in gemma_failed.items() if not any(t in g for g in conf_groups))
        thin_n = len({lab[a] for a in thin if all(b in thin for b in lab if lab[b] == lab[a])})
        vasc = sorted({lab[a] for a in ["Endo", "PC", "SMC", "VLMC"]})
        same_as = "subclassvasc (18)" if n == 18 and vasc == ["Endo+PC+SMC+VLMC"] else \
            "v2.2.0 plain subclass (21)" if n == 21 else "none"
        rerun = "none" if same_as != "none" else (
            "psychENCODE-reanalysis 10-cohort DE with this label map (pipeline and author arms); "
            "Gemma subclassvasc CTA + DEA")
        # claim check: largest confusion left between two reported (unmerged) sibling types, main setting (all refs)
        grp = {t: i for i, g in enumerate(conf_groups) for t in g}
        res = pt[[grp.get(a, a) != grp.get(b, b) for a, b in zip(pt.A, pt.B)]]
        top = res.loc[res.all_sym.idxmax()] if res.all_sym.notna().any() else None
        vers.append(dict(version=name, merged_groups="; ".join(" + ".join(g) for g in conf_groups) or "-",
                         max_residual_confusion_all_refs=round(top.all_sym, 4) if top is not None else np.nan,
                         max_residual_pair=f"{top.A} / {top.B} ({int(max(top.all_studies_A, top.all_studies_B))} studies)"
                         if top is not None else "-",
                         n_de_types=n, gemma_failed_subsets=fail, thin_de_types_median_lt10_cells=thin_n,
                         matches_existing_run=same_as, de_reruns_needed=rerun))
    version("v2.2.0 plain subclass", [])
    version("today (subclassvasc)", [TODAY["vascular four-way"]["members"]])
    version("pericyte + VLMC only", [TODAY["pericyte + VLMC only"]["members"]])
    for tag in ("all", "with", "dep"):
        for thr in THRESHOLDS:
            version(f"rule {tag} >= {int(thr * 100)}%", passing[(tag, thr)])
    vt = pd.DataFrame(vers)
    vt.to_csv(f"{HERE}/versions.tsv", sep="\t", index=False)

    # which of today's merges pass each threshold
    tr = []
    for name, v in TODAY.items():
        row = dict(merge=name, kind=v["kind"], members=" + ".join(v["members"]))
        for tag in ("all", "with", "dep"):
            for thr in THRESHOLDS:
                if v["kind"] == "taxonomy":
                    row[f"{tag}_{int(thr * 100)}"] = "forced (no reference split)"
                    continue
                comp = passing[(tag, thr)]
                m = set(v["members"])
                inside = [g for g in comp if m & set(g)]
                full = any(m <= set(g) for g in comp)
                row[f"{tag}_{int(thr * 100)}"] = "pass" if full else "; ".join(
                    f"partial: {' + '.join(sorted(set(g) & m))}" if len(set(g) & m) > 1
                    else f"{' + '.join(sorted(set(g) & m))} joins {' + '.join(sorted(set(g) - m))} instead"
                    for g in inside) if inside else "fail"
        tr.append(row)
    pd.DataFrame(tr).to_csv(f"{HERE}/today_merges_vs_rule.tsv", sep="\t", index=False)

    outs = [f"{HERE}/{f}" for f in ("confusion_pairs.tsv", "confusion_pairs_by_study.tsv", "f1_groups.tsv",
                                     "merge_pairs.tsv", "de_gene_counts.tsv", "de_by_type.tsv",
                                     "de_vs_benchmark_correlation.tsv", "versions.tsv",
                                     "today_merges_vs_rule.tsv")]
    ins = [COUNTS, LR, f"{V22}/de_agreement_vs_annotation/celltype_summary.tsv",
           f"{VASC}/de_agreement_vs_annotation/celltype_summary.tsv", RENAME, GEMMA_REPORT]
    hde = hashlib.sha256()
    for p in sorted(dc.path):
        if os.path.exists(p):
            hde.update(sha(p).encode())
    json.dump({"script": os.path.abspath(__file__), "script_sha256": sha(os.path.abspath(__file__)),
               "data_version": "census 2024-07-01; human; scvi_rf; ref_500; cutoff 0; relabel_2026-11-20 scoring; "
                               "psychENCODE v2.2.0 limma 10-cohort and subclassvasc 2026-12-09",
               "started": started, "finished": dt.datetime.now().astimezone().isoformat(timespec="seconds"),
               "check_it_cells_with_raw_deep_prediction": int(it_deep),
               "inputs_sha256": {p: sha(p) for p in ins},
               "de_tables_sha256_of_sha256": {"n_files": int(dc.path.map(os.path.exists).sum()),
                                              "sha256": hde.hexdigest()},
               "outputs_sha256": {p: sha(p) for p in outs}}, open(f"{HERE}/manifest.json", "w"), indent=1)


if __name__ == "__main__":
    main()
