#!/usr/bin/env python3
"""Agreement of pooled pipeline DE (separate types and merged pairs) with the PUBLISHED PsychENCODE DE tables.

Published side: psychENCODE-reanalysis/source_data/DEGs/<contrast>_DEGcombined.csv (Emani et al.), contrasts
Schizophrenia, Bipolar, ASD, Aging (Aging-schizophrenia has no term in our design), as
author_de_comparison/bin/compare_de_results.py (Figure S10, pipeline subclass arm). Statistic as there: Spearman
rho of the signed Wald statistic lfc / lfcSE between published and our tables, genes inner-joined, at least 10
genes. For our limma tables lfcSE = logFC / t, so lfc / lfcSE is the moderated t.
Author type -> pipeline type: assets/author_to_pipeline_map.subclass.json (cell-type names normalised as norm_ct).

Per pair (members m with author types A(m) that have published tables):
  sep_m        mean over a in A(m) and contrasts of rho(t of m's own pooled DE, published a)
  merged_vs_m  same, with the merged pooled DE in place of m's own DE
  merged_comb  (derived reference) rho(t of merged DE, z_comb) averaged over contrasts, where
               z_comb(g) = sum_a z_a(g) / sqrt(k), z_a = lfc_a / lfcSE_a over all k author types of all members,
               genes present in all k published tables (equal-weight Stouffer; the published tables carry no n).
Only contrasts where every member has a published table enter sep_m, merged_vs_m and merged_comb for a pair, so
the separate and merged values use the same contrasts. Check: sep_m over all of m's contrasts equals the Figure
S10 table (de_comparison_summary.tsv) averaged the same way.
Run: python published_agreement.py   (after merged_de.py; reads data/t/*_pipeline_t.tsv.gz)
"""
import datetime
import hashlib
import json
import os
import re

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = "/space/grp/rschwartz/rschwartz/psychENCODE-reanalysis"
DEGS = f"{REPO}/source_data/DEGs"
DE_PIPE = f"{REPO}/results_v2.2.0_limma_10cohort_2026-12/de_10cohort/author_submitted_false/subclass/limma_voom/gemma"
S10 = (f"{REPO}/author_de_comparison/results_v2.2.0_limma_10cohort_2026-12/de_10cohort/"
       "limma_voom_pipeline_v2.2.0_subclass/de_comparison_summary.tsv")
AMAP = f"{REPO}/assets/author_to_pipeline_map.subclass.json"
CONTRAST_MAP = {"Schizophrenia": "Disorder_Schizophrenia_vs_Control", "Bipolar": "Disorder_Bipolar.Disorder_vs_Control",
                "ASD": "Disorder_ASD_vs_Control", "Aging": "Age_death"}   # compare_de_results.CONTRAST_MAP
MIN_GENES = 10

src = open(f"{HERE}/merged_de.py").read()
S = eval(re.search(r"^S = (\{.*?\})\n", src, re.S | re.M).group(1))
PAIRS = eval(re.search(r"^PAIRS = (\[.*?\])\n", src, re.S | re.M).group(1))


def norm_ct(s):
    return re.sub(r"[._]", "", str(s)).lower()


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for c in iter(lambda: fh.read(1 << 20), b""):
            h.update(c)
    return h.hexdigest()


def rho(a, b):
    m = pd.concat([a.rename("a"), b.rename("b")], axis=1, join="inner").replace([np.inf, -np.inf], np.nan).dropna()
    return (spearmanr(m["a"], m["b"])[0], len(m)) if len(m) >= MIN_GENES else (np.nan, len(m))


def main():
    amap = json.load(open(AMAP))
    authors_of = {}
    for t, lab in amap.items():
        authors_of.setdefault(lab, []).append(norm_ct(t))
    # published z = lfc / lfcSE per (contrast, normalised author type)
    pub = {}
    for ac, oc in CONTRAST_MAP.items():
        d = pd.read_csv(f"{DEGS}/{ac}_DEGcombined.csv", index_col=0)
        for ct, sub in d.groupby("cell_type"):
            sub = sub.dropna(subset=["gene"]).drop_duplicates("gene").set_index("gene")
            pub[(oc, norm_ct(ct))] = (sub["log2FoldChange"] / sub["lfcSE"]).replace([np.inf, -np.inf], np.nan)
    author_name = {norm_ct(t): t for t in amap}

    def own_t(m, c):
        lab = S.get(m, m)   # short name or pipeline label
        f = f"{DE_PIPE}/{lab}/{c}/{c}_{lab}_results.tsv"
        if not os.path.exists(f):
            return None
        o = pd.read_csv(f, sep="\t").dropna(subset=["gene"]).drop_duplicates("gene").set_index("gene")
        return o["log2FoldChange"] / o["lfcSE"]

    def pub_types(m, c):
        return [a for a in authors_of.get(S[m], []) if (c, a) in pub]

    # check: separate values over all contrasts vs the Figure S10 table
    s10 = pd.read_csv(S10, sep="\t")
    s10 = s10[s10.status == "ok"]
    chk = []
    for r in s10.itertuples():
        a, c = norm_ct(r.author_cell_type), CONTRAST_MAP[r.author_contrast]
        val, n = rho(own_t(amap[author_name[a]], c), pub[(c, a)])
        chk.append({"author_type": r.author_cell_type, "contrast": r.author_contrast, "rho_mine": val,
                    "rho_s10": r.spearman_signed_wald, "n_mine": n, "n_s10": r.n_genes_wald})
    chk = pd.DataFrame(chk)
    chk["abs_diff"] = (chk.rho_mine - chk.rho_s10).abs()
    chk.to_csv(f"{HERE}/published_check_vs_s10.tsv", sep="\t", index=False, float_format="%.6f")

    rows, long = [], []
    for p in PAIRS:
        unit = " + ".join(p)
        name = unit.replace(" + ", "__").replace("/", "_").replace(" ", "_")
        mt = pd.read_csv(f"{HERE}/data/t/{name}_pipeline_t.tsv.gz", sep="\t", index_col=0)
        have = [m for m in p if any(pub_types(m, c) for c in CONTRAST_MAP.values())]
        shared = [c for c in CONTRAST_MAP.values() if all(pub_types(m, c) for m in p)]
        row = {"pair": unit, "members_with_published": ";".join(have) or "none",
               "published_contrasts_all_members": ";".join(k for k, v in CONTRAST_MAP.items() if v in shared)}
        # per member: own vs merged against the member's published tables, on the contrasts where it has tables
        # (all members' shared contrasts when every member has tables)
        for i, m in enumerate(p, 1):
            row[f"member_{i}"] = m
            cs = shared if shared else [c for c in CONTRAST_MAP.values() if pub_types(m, c)]
            so, sm = [], []
            for c in cs:
                for a in pub_types(m, c):
                    ro, no = rho(own_t(m, c), pub[(c, a)])
                    rm, nm = rho(mt[c] if c in mt else pd.Series(dtype=float), pub[(c, a)])
                    so.append(ro); sm.append(rm)
                    long.append({"pair": unit, "member": m, "author_type": author_name[a], "contrast": c,
                                 "rho_own": ro, "rho_merged": rm, "n_genes_own": no, "n_genes_merged": nm})
            row[f"sep_{i}"] = np.nanmean(so) if so else np.nan
            row[f"merged_vs_{i}"] = np.nanmean(sm) if sm else np.nan
            row[f"n_contrasts_{i}"] = len(cs) if so else 0
        if shared:
            rc = []
            for c in shared:
                zs = [pub[(c, a)] for m in p for a in pub_types(m, c)]
                z = pd.concat(zs, axis=1, join="inner").dropna()
                zc = z.sum(axis=1) / np.sqrt(z.shape[1])
                r_, n_ = rho(mt[c], zc)
                rc.append(r_)
                long.append({"pair": unit, "member": "combined", "author_type": f"Stouffer of {z.shape[1]}",
                             "contrast": c, "rho_own": np.nan, "rho_merged": r_, "n_genes_own": 0, "n_genes_merged": n_})
            row["merged_vs_combined"] = np.nanmean(rc)
            best = max(row[f"sep_{i}"] for i in range(1, len(p) + 1))
            row["better_member_sep"] = best
            row["diff_combined_vs_better_member"] = row["merged_vs_combined"] - best
            row["n_contrasts"] = len(shared)
        rows.append(row)
    cols = ["pair", "members_with_published", "published_contrasts_all_members", "n_contrasts"] + \
           [f"{k}_{i}" for i in range(1, 5) for k in ("member", "sep", "merged_vs", "n_contrasts")] + \
           ["merged_vs_combined", "better_member_sep", "diff_combined_vs_better_member"]
    tab = pd.DataFrame(rows).reindex(columns=cols)
    tab.to_csv(f"{HERE}/published_agreement.tsv", sep="\t", index=False, float_format="%.4f")
    pd.DataFrame(long).to_csv(f"{HERE}/published_agreement_long.tsv", sep="\t", index=False, float_format="%.5f")
    summary = {"s10_check_rows": len(chk), "s10_check_max_abs_diff": float(chk.abs_diff.max()),
               "s10_check_genes_equal": bool((chk.n_mine == chk.n_s10).all())}
    json.dump(summary, open(f"{HERE}/published_check_vs_s10.json", "w"), indent=1)
    pd.set_option("display.width", 250)
    print(json.dumps(summary))
    print(tab.dropna(axis=1, how="all").round(3).to_string(index=False))

    ins = [f"{DEGS}/{k}_DEGcombined.csv" for k in CONTRAST_MAP] + [S10, AMAP]
    outs = [f"{HERE}/{f}" for f in ("published_agreement.tsv", "published_agreement_long.tsv",
                                     "published_check_vs_s10.tsv", "published_check_vs_s10.json")]
    json.dump({"script": os.path.abspath(__file__), "script_sha256": sha256(os.path.abspath(__file__)),
               "data_version": "Emani et al. published DEGs (source_data/DEGs); v2.2.0 10-cohort limma pipeline DE",
               "created": datetime.datetime.now().astimezone().isoformat(),
               "inputs_sha256": {f: sha256(f) for f in ins},
               "inputs_mtime": {f: datetime.datetime.fromtimestamp(os.path.getmtime(f)).astimezone().isoformat()
                                for f in ins},
               "outputs_sha256": {f: sha256(f) for f in outs}},
              open(f"{HERE}/manifest_published.json", "w"), indent=1)


if __name__ == "__main__":
    main()
