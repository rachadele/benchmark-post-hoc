#!/usr/bin/env python3
"""DE reproducibility across PsychENCODE cohorts, per cell type and per candidate merge.

Reads the per-cohort moderated t statistics written by per_cohort_limma.R (data/t/<unit>.tsv.gz, fits.tsv).
For each unit (type or merged type) and contrast, and for each pair of cohorts that both fitted the unit,
reproducibility is the Spearman correlation of the moderated t across the genes tested in both cohorts.
Per contrast: mean over cohort pairs. Per unit: mean over contrasts (Age_death, Biological_Sex and every
Disorder_X_vs_Control contrast fitted in two or more cohorts), each contrast weighted equally. Interval:
leave-one-cohort-out (drop every pair containing one cohort, recompute; min and max over cohorts).
Check: t from the summed four-way vascular pseudobulk vs the subclassvasc run's own pseudobulk (Spearman).
The two Velmeshev 2019 cohorts come from one study (one donor in common), so their pair is not used.
Merges are compared with their member types on the cohort pairs where every member and the merge fitted.
Also joins pooled 10-cohort DE gene counts (v2.2.0 and subclassvasc runs) and the pooled agreement with
author-label DE from ../de_by_type.tsv (no per-cohort author DE exists).
Run: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python -I summarize_reproducibility.py
"""
import datetime as dt
import glob
import hashlib
import itertools
import json
import os
import re

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = "/space/grp/rschwartz/rschwartz/psychENCODE-reanalysis"
POOLED = {"v2.2.0": f"{REPO}/results_v2.2.0_limma_10cohort_2026-12/de_10cohort/author_submitted_false/subclass/limma_voom/gemma",
          "subclassvasc": f"{REPO}/results_subclassvasc_limma_10cohort_2026-12-09/de_10cohort/author_submitted_false/subclass/limma_voom/gemma"}
NOT_INDEPENDENT = {frozenset({"Velmeshev-2019.1", "Velmeshev-2019.2"})}
KEEP = re.compile(r"^(Age_death|Biological_Sex_male_vs_female|Disorder_.+_vs_Control)$")


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def slug(u):
    return re.sub(r"[^A-Za-z0-9]+", "_", u)


def pair_rhos(unit):
    w = pd.read_csv(f"{HERE}/data/t/{slug(unit)}.tsv.gz", sep="\t", index_col=0)
    cols = [c.split("|") for c in w.columns]
    rows = []
    for k in sorted({c for _, c in cols if KEEP.match(c)}):
        cos = sorted(co for co, c in cols if c == k)
        for a, b in itertools.combinations(cos, 2):
            if frozenset({a, b}) in NOT_INDEPENDENT:
                continue
            x = w[[f"{a}|{k}", f"{b}|{k}"]].dropna()
            rows.append(dict(unit=unit, contrast=k, cohort_a=a, cohort_b=b, n_genes=len(x),
                             rho=x.iloc[:, 0].rank().corr(x.iloc[:, 1].rank())))
    return rows


def summary(p):
    """Mean over pairs per contrast, then mean over contrasts."""
    if p.empty:
        return np.nan, 0, 0
    per = p.groupby("contrast").rho.mean()
    return per.mean(), len(p), len(per)


def loco(p):
    cos = sorted(set(p.cohort_a) | set(p.cohort_b))
    v = [summary(p[(p.cohort_a != c) & (p.cohort_b != c)])[0] for c in cos]
    v = [x for x in v if pd.notna(x)]
    return (min(v), max(v)) if v else (np.nan, np.nan)


def pooled_counts(run, ct):
    d = f"{POOLED[run]}/{ct}"
    if not os.path.isdir(d):
        return np.nan, np.nan
    n = {}
    for f in glob.glob(f"{d}/*/*_results.tsv"):
        k = os.path.basename(os.path.dirname(f))
        if KEEP.match(k):
            n[k] = int((pd.read_csv(f, sep="\t", usecols=["adj.P.Val"])["adj.P.Val"] < 0.05).sum())
    return (np.median(list(n.values())) if n else np.nan), (sum(n.values()) if n else np.nan)


def main():
    started = dt.datetime.now().astimezone().isoformat(timespec="seconds")
    src = open(f"{HERE}/per_cohort_limma.R").read()
    blk = src.split("S <- c(")[1].split("MERGES")[0]
    S = {(a or b): c for a, b, c in re.findall(r'(?:`([^`]+)`|([A-Za-z0-9]+)) = "([^"]+)"', blk)}
    assert len(S) == 25, len(S)
    fits = pd.read_csv(f"{HERE}/fits.tsv", sep="\t")
    units = list(dict.fromkeys(fits.unit))
    pr = pd.DataFrame([r for u in units if os.path.exists(f"{HERE}/data/t/{slug(u)}.tsv.gz") for r in pair_rhos(u)])
    pr.to_csv(f"{HERE}/pair_rho.tsv", sep="\t", index=False, float_format="%.4f")

    # per contrast
    pc = (pr.groupby(["unit", "contrast"]).agg(mean_rho=("rho", "mean"), sd_rho=("rho", "std"),
                                                n_pairs=("rho", "size"), median_genes=("n_genes", "median"))
          .reset_index())
    pc.to_csv(f"{HERE}/reproducibility_by_contrast.tsv", sep="\t", index=False, float_format="%.4f")

    # per unit
    ok = fits[fits.contrast.notna()]
    rows = []
    for u in units:
        p = pr[pr.unit == u]
        m, npairs, ncon = summary(p)
        lo, hi = loco(p)
        fu = ok[ok.unit == u]
        don = fits[fits.unit == u].drop_duplicates("cohort")
        fitted = don[~don.design.isin(["too few donors", "residual df < 3"])]
        members = u.split(" + ")
        ct = "brain.vascular.cell" if u.startswith("Vascular") else (S.get(u) if len(members) == 1 else None)
        run = "subclassvasc" if u.startswith("Vascular") else "v2.2.0"
        med, tot = pooled_counts(run, ct) if ct else (np.nan, np.nan)
        rows.append(dict(
            unit=u, kind="merged" if (len(members) > 1 or u.startswith("Vascular")) else "type",
            reproducibility=m, loco_min=lo, loco_max=hi, n_cohort_pairs=npairs, n_contrasts=ncon,
            rho_age=p[p.contrast == "Age_death"].rho.mean(),
            rho_sex=p[p.contrast == "Biological_Sex_male_vs_female"].rho.mean(),
            rho_disorder=p[p.contrast.str.startswith("Disorder")].groupby("contrast").rho.mean().mean(),
            n_pairs_disorder=int(p.contrast.str.startswith("Disorder").sum()),
            cohorts_fitted=len(fitted), donors_fitted=int(fitted.donors.sum()),
            cohorts=";".join(f"{r.cohort}:{r.donors}" for r in fitted.itertuples()),
            per_cohort_n_de_median=fu[fu.contrast.str.match(KEEP.pattern)].n_de_fdr05.median(),
            pooled_n_de_median_per_contrast=med, pooled_n_de_total=tot))
    rt = pd.DataFrame(rows)

    # pooled agreement with author-label DE (10 cohorts pooled), from ../de_by_type.tsv
    dbt = pd.read_csv(f"{HERE}/../de_by_type.tsv", sep="\t")
    inv = {v: k for k, v in S.items()}
    ag = dbt.groupby("pipeline_label_v220").mean_rho_v220.mean()
    rt["pooled_agreement_with_author_de"] = rt.unit.map(lambda u: ag.get(S.get(u), np.nan))
    agv = dbt.groupby("pipeline_label_subclassvasc").mean_rho_subclassvasc.mean()
    rt.loc[rt.unit.str.startswith("Vascular"), "pooled_agreement_with_author_de"] = agv.get("brain.vascular.cell", np.nan)
    rt.to_csv(f"{HERE}/reproducibility_by_type.tsv", sep="\t", index=False, float_format="%.4f")

    # merges vs members on matched cohort pairs
    mrows = []
    for u in [u for u in units if " + " in u] + ["Vascular (subclassvasc run)"]:
        members = u.split(" + ") if " + " in u else ["Endo", "PC", "SMC", "VLMC"]
        key = ["contrast", "cohort_a", "cohort_b"]
        sets = [pr[pr.unit == x].set_index(key).rho for x in members + [u]]
        common = sets[0].index
        for s in sets[1:]:
            common = common.intersection(s.index)
        d = dict(merge=u, members=" + ".join(members), n_matched_pairs=len(common),
                 n_matched_contrasts=len({c for c, _, _ in common}))
        for x, s in zip(members + ["merged"], sets):
            sub = s.loc[common].reset_index()
            d[f"rho_{'merged' if x == 'merged' else x}"] = summary(sub)[0] if len(sub) else np.nan
        sep = [d[f"rho_{x}"] for x in members]
        d["rho_best_member"] = np.nanmax(sep) if len(common) else np.nan
        d["rho_mean_members"] = np.nanmean(sep) if len(common) else np.nan
        d["merged_minus_best"] = d["rho_merged"] - d["rho_best_member"]
        d["merged_minus_mean"] = d["rho_merged"] - d["rho_mean_members"]
        d["members_summary"] = "; ".join(f"{x} {d[f'rho_{x}']:.3f}" for x in members)
        mrows.append(d)
    mt = pd.DataFrame(mrows)
    mt.to_csv(f"{HERE}/merge_vs_members.tsv", sep="\t", index=False, float_format="%.4f")

    # check: summed four-way vascular pseudobulk vs the subclassvasc run's own pseudobulk
    a = pd.read_csv(f"{HERE}/data/t/{slug('Endo + PC + SMC + VLMC')}.tsv.gz", sep="\t", index_col=0)
    b = pd.read_csv(f"{HERE}/data/t/{slug('Vascular (subclassvasc run)')}.tsv.gz", sep="\t", index_col=0)
    cols = a.columns.intersection(b.columns)
    g = a.index.intersection(b.index)
    chk = {c: round(float(a.loc[g, c].corr(b.loc[g, c], method="spearman")), 4) for c in cols}
    diff = {"median_spearman": float(np.median(list(chk.values()))), "min_spearman": min(chk.values()),
            "per_cohort_contrast": chk}
    ins = [f"{HERE}/fits.tsv", f"{HERE}/../de_by_type.tsv"] + sorted(glob.glob(f"{HERE}/data/t/*.tsv.gz"))
    outs = [f"{HERE}/{f}" for f in ("pair_rho.tsv", "reproducibility_by_contrast.tsv", "reproducibility_by_type.tsv",
                                    "merge_vs_members.tsv")]
    json.dump({"script": os.path.abspath(__file__), "script_sha256": sha(os.path.abspath(__file__)),
               "producer": f"{HERE}/per_cohort_limma.R", "producer_sha256": sha(f"{HERE}/per_cohort_limma.R"),
               "data_version": "psychENCODE-reanalysis v2.2.0 10-cohort pavlab_subclass pseudobulks "
                               "(results_v2.2.0_limma_10cohort_2026-12) and subclassvasc pseudobulks "
                               "(results_subclassvasc_limma_10cohort_2026-12-09); per-cohort limma-voom",
               "check_summed_vascular_vs_subclassvasc_t_spearman": diff,
               "inputs_sha256": {p: sha(p) for p in ins}, "outputs_sha256": {p: sha(p) for p in outs},
               "started": started, "finished": dt.datetime.now().astimezone().isoformat(timespec="seconds")},
              open(f"{HERE}/manifest.json", "w"), indent=1)
    pd.set_option("display.width", 250)
    print(rt[["unit", "reproducibility", "loco_min", "loco_max", "n_cohort_pairs", "n_contrasts", "rho_age",
              "rho_sex", "rho_disorder", "cohorts_fitted", "donors_fitted", "pooled_n_de_median_per_contrast",
              "pooled_agreement_with_author_de"]].round(3).to_string())
    print(mt[["merge", "n_matched_pairs", "rho_merged", "members_summary", "merged_minus_best"]].round(3).to_string())
    print("summed vascular vs subclassvasc t Spearman: median", diff["median_spearman"], "min", diff["min_spearman"])


if __name__ == "__main__":
    main()
