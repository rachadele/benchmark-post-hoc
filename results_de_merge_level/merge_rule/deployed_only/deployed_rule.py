#!/usr/bin/env python3
"""Merge rule on the deployed reference only (scVI RF, whole cortex, 500 cells per type, cutoff 0).

Reads the cached tables written by ../merge_rule.py (no prediction files are read):
  ../confusion_pairs.tsv, ../confusion_pairs_by_study.tsv, ../merge_pairs.tsv, ../f1_groups.tsv,
  ../de_by_type.tsv, ../today_merges_vs_rule.tsv
and run timestamps from the subclassvasc DE rerun and Gemma batch logs.
Rule: pool A and B when max(A->B, B->A) >= X (per sample, then per study, then across studies)
and at least two studies reach X (per study, max over both directions).
Writes pair_table.tsv, groups_by_x.tsv, group_effects.tsv, rerun_needs.tsv, fig_confusion_deployed.png,
manifest.json.
Run: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python -I deployed_rule.py
"""
import datetime as dt
import hashlib
import json
import os
import re
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
UP = os.path.dirname(HERE)
sys.path.insert(0, os.path.dirname(os.path.dirname(UP)))
import figstyle as fs  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

XS = (0.15, 0.25, 0.35)
MIN_STUDIES = 2
TODAY = ("Endothelial", "Pericyte", "SMC", "VLMC")  # subclassvasc four-way merge
DE_LOG = "/space/grp/rschwartz/rschwartz/psychENCODE-reanalysis/results_subclassvasc_limma_10cohort_2026-12-09/logs/run_all.log"
GEMMA = "/space/grp/rschwartz/rschwartz/benchmark-tracking/unattended/runs/subclassvasc2_20261209T1307/gemma"
GEMMA_LOGS = {"canary": f"{GEMMA}/canary_console.log", "batch": f"{GEMMA}/batch_console.log"}
LINEAGE = {
    "excitatory": ["L2/3-6 IT", "L5 ET", "L5/6 NP", "L6 CT", "L6b"],
    "inhibitory": ["LAMP5", "VIP", "SNCG", "PAX6", "PVALB", "SST", "Chandelier"],
    "glia": ["Astrocyte", "Oligodendrocyte", "OPC"],
    "vascular": ["Endothelial", "Pericyte", "SMC", "VLMC", "Erythroid"],
    "immune": ["Microglia", "Macrophage", "Myeloid", "B Cell", "T Cell"],
}
IN = {k: f"{UP}/{k}" for k in ("confusion_pairs.tsv", "confusion_pairs_by_study.tsv", "merge_pairs.tsv",
                               "f1_groups.tsv", "de_by_type.tsv", "today_merges_vs_rule.tsv")}


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def components(pairs):
    parent = {}

    def find(x):
        parent.setdefault(x, x)
        while parent[x] != x:
            x = parent[x]
        return x
    for a, b in pairs:
        parent[find(a)] = find(b)
    groups = {}
    for x in list(parent):
        groups.setdefault(find(x), set()).add(x)
    return [tuple(sorted(g, key=lambda t: [u for l in LINEAGE.values() for u in l].index(t))) for g in groups.values()]


def stamps(path):
    ts = re.findall(r"\d{4}-\d{2}-\d{2}T\d{2}:\d{2}:\d{2}[-+]\d{2}:\d{2}", open(path).read())
    t = [dt.datetime.fromisoformat(x) for x in ts]
    return min(t), max(t)


def main():
    mp = pd.read_csv(IN["merge_pairs.tsv"], sep="\t")
    st = pd.read_csv(IN["confusion_pairs_by_study.tsv"], sep="\t")
    st = st[st.setting == "deployed"]
    rate = {(r.A, r.B, r.study): r.rate for r in st.itertuples()}
    studies = sorted(st.study.unique())

    # 1. pair table
    rows = []
    for r in mp.itertuples():
        a, b = r.A, r.B
        per_study = {s: np.nanmax([rate.get((a, b, s), np.nan), rate.get((b, a, s), np.nan), -1]) for s in studies}
        per_study = {s: v for s, v in per_study.items() if v >= 0}
        sym = np.nanmax([r.dep_A_to_B, r.dep_B_to_A, -1])
        row = dict(lineage=r.lineage, A=a, B=b, A_to_B=r.dep_A_to_B, B_to_A=r.dep_B_to_A,
                   max_both=sym if sym >= 0 else np.nan, studies_with_A=r.dep_studies_A,
                   studies_with_B=r.dep_studies_B, studies_with_either=len(per_study),
                   testable=len(per_study) >= MIN_STUDIES,
                   both_directions_testable=bool(r.dep_studies_A >= MIN_STUDIES and r.dep_studies_B >= MIN_STUDIES))
        for x in XS:
            k = int(x * 100)
            n = sum(v >= x for v in per_study.values())
            row[f"studies_reach_{k}"] = n
            row[f"pass_{k}"] = bool(sym >= x and n >= MIN_STUDIES)
            row[f"studies_reaching_{k}"] = ";".join(s for s, v in per_study.items() if v >= x)
        row.update(f1_A=r.dep_f1_A, f1_B=r.dep_f1_B, f1_merged=r.dep_f1_merged)
        rows.append(row)
    pt = pd.DataFrame(rows)
    # consistency with the earlier run's deployed flags
    for x in XS:
        k = int(x * 100)
        assert (pt[f"pass_{k}"].values == mp[f"merge_dep_{k}"].values).all(), f"pass_{k} differs from merge_pairs.tsv"
    pt.round(4).to_csv(f"{HERE}/pair_table.tsv", sep="\t", index=False)

    # 2. groups and DE type counts
    de = pd.read_csv(IN["de_by_type.tsv"], sep="\t")
    lab = dict(zip(de.benchmark_type, de.pipeline_label_v220))
    n_plain = de.pipeline_label_v220.nunique()

    def n_de(groups):
        m = {l: l for l in de.pipeline_label_v220}
        for g in groups:
            ls = [lab[t] for t in g if t in lab]
            for l in ls:
                m[l] = ls[0]
        return len(set(m[l] for l in de.pipeline_label_v220))

    tm = pd.read_csv(IN["today_merges_vs_rule.tsv"], sep="\t")
    untestable = "; ".join(f"{r.merge} ({r.dep_15})" for r in tm.itertuples() if "forced" in str(r.dep_15))
    n_st = {**dict(zip(pt.A, pt.studies_with_A)), **dict(zip(pt.B, pt.studies_with_B))}
    no_data = [f"{t} ({int(n_st.get(t, 0))})" for l in LINEAGE.values() for t in l if n_st.get(t, 0) < MIN_STUDIES]
    gx, groups_by_x = [], {}
    for x in XS:
        k = int(x * 100)
        ok = pt[pt[f"pass_{k}"]]
        g = components(list(zip(ok.A, ok.B)))
        groups_by_x[k] = g
        gs = [" + ".join(t) for t in g]
        nd = n_de(g)
        left_out = [t for t in TODAY if not any(t in gg for gg in g)]
        gx.append(dict(X=k, groups="; ".join(gs) or "none", n_de_types=nd, n_de_types_plain=n_plain,
                       n_de_types_today=n_de([TODAY]),
                       vs_today=f"today pools {' + '.join(TODAY)}; rule leaves {', '.join(left_out)} separate",
                       untestable_taxonomy_merges=untestable,
                       types_in_fewer_than_2_studies=", ".join(no_data)))
    gx = pd.DataFrame(gx)
    gx.to_csv(f"{HERE}/groups_by_x.tsv", sep="\t", index=False)

    # 3. F1 and DE agreement per member type, separate vs merged
    f1 = pd.read_csv(IN["f1_groups.tsv"], sep="\t")
    f1 = f1[f1.setting == "deployed"].set_index("group")
    ge = []
    for g in sorted({gg for v in groups_by_x.values() for gg in v} | {TODAY}):
        name = " + ".join(g)
        f1g = f1.f1.get(name, np.nan)
        xs = ",".join(str(k) for k, v in groups_by_x.items() if g in v) or "none (today's merge)"
        for t in g:
            for r in de[de.benchmark_type == t].itertuples():
                ge.append(dict(group=name, passes_at_X=xs, type=t, author_type=r.ct_author,
                               f1_separate=f1.f1.get(t, np.nan), f1_merged=f1g,
                               de_rho_separate_v220=r.mean_rho_v220,
                               de_rho_fourway_subclassvasc=r.mean_rho_subclassvasc,
                               de_rho_change_fourway=r.rho_change_merged_minus_separate,
                               de_rho_this_group="measured (subclassvasc)" if g == TODAY else
                               "not measured: needs a DE run with this label map"))
            if not (de.benchmark_type == t).any():
                ge.append(dict(group=name, passes_at_X=xs, type=t, author_type="none in DE",
                               f1_separate=f1.f1.get(t, np.nan), f1_merged=f1g))
    ge = pd.DataFrame(ge)
    ge.round(4).to_csv(f"{HERE}/group_effects.tsv", sep="\t", index=False)

    # 4. rerun needs with durations from the earlier runs
    d0, d1 = stamps(DE_LOG)
    c0, c1 = stamps(GEMMA_LOGS["canary"])
    b0, b1 = stamps(GEMMA_LOGS["batch"])
    h = lambda a, b: round((b - a).total_seconds() / 3600, 2)  # noqa: E731
    rr = []
    for r in gx.itertuples():
        same_as_existing = r.n_de_types in (r.n_de_types_plain,) and r.groups == "none"
        rr.append(dict(X=r.X, groups=r.groups, n_de_types=r.n_de_types,
                       de_rerun="none (matches v2.2.0)" if same_as_existing else
                       "psychENCODE-reanalysis 10-cohort DE (18-type analysis, Figure 4) with this label map",
                       de_rerun_hours_prev=h(d0, d1), de_prev_log=DE_LOG,
                       gemma="none" if same_as_existing else "new CTA protocol + DEAs on 8 cohorts (canary + batch)",
                       gemma_canary_hours_prev=h(c0, c1), gemma_batch_hours_prev=h(b0, b1),
                       gemma_prev_logs=";".join(GEMMA_LOGS.values())))
    pd.DataFrame(rr).to_csv(f"{HERE}/rerun_needs.tsv", sep="\t", index=False)

    # 5. figure
    c = pd.read_csv(IN["confusion_pairs.tsv"], sep="\t")
    c = c[(c.setting == "deployed") & (c.B != "deep layer non-IT")]
    types = [t for l in LINEAGE.values() for t in l if t in set(c.A)]
    M = np.full((len(types), len(types)), np.nan)
    S = {}
    for r in c.itertuples():
        if r.A in types and r.B in types:
            M[types.index(r.A), types.index(r.B)] = 100 * r.rate
            S[r.A] = int(r.n_studies)
    fig, ax = plt.subplots(figsize=(fs.FULL_W, fs.FULL_W * 0.86), constrained_layout=True)
    im = ax.imshow(M, cmap="Blues", vmin=0, vmax=100)
    ax.set_facecolor("#e6e6e6")
    for i in range(len(types)):
        for j in range(len(types)):
            v = M[i, j]
            if not np.isnan(v) and (v >= 5 or i == j):
                ax.text(j, i, f"{v:.0f}", ha="center", va="center", fontsize=fs.TXT,
                        color="white" if v > 55 else "black", fontweight="bold" if i != j and v >= 15 else None)
    k = 0
    for ts in LINEAGE.values():
        n = sum(t in types for t in ts)
        if n:
            ax.add_patch(plt.Rectangle((k - .5, k - .5), n, n, fill=False, lw=1.2, ec="#7f7f7f"))
        k += n
    for p in pt[pt.pass_15].itertuples():
        for a, b in ((p.A, p.B), (p.B, p.A)):
            if a in types and b in types:
                ax.add_patch(plt.Rectangle((types.index(b) - .5, types.index(a) - .5), 1, 1, fill=False,
                                           lw=2.2, ec="#B64342"))
    ax.set_xticks(range(len(types)), types, rotation=90)
    ax.set_yticks(range(len(types)), [f"{t} ({S.get(t, 0)})" for t in types])
    ax.set_xlabel("Predicted subclass")
    ax.set_ylabel("Author subclass (studies)")
    for s in ax.spines.values():
        s.set_visible(False)
    cb = fig.colorbar(im, ax=ax, shrink=0.6, pad=0.01)
    cb.set_label("% of author cells")
    out = f"{HERE}/fig_confusion_deployed.png"
    fs.save(fig, out, qa_json=f"{HERE}/fig_confusion_deployed_qa.json")

    outs = ["pair_table.tsv", "groups_by_x.tsv", "group_effects.tsv", "rerun_needs.tsv", "fig_confusion_deployed.png"]
    json.dump({"script": os.path.abspath(__file__), "script_sha256": sha(os.path.abspath(__file__)),
               "data_version": "census 2024-07-01; human; scvi_rf; ref_500; cutoff 0; deployed whole cortex reference; "
                               "relabel_2026-11-20 scoring; psychENCODE v2.2.0 and subclassvasc 2026-12-09",
               "inputs_sha256": {p: sha(p) for p in list(IN.values()) + [DE_LOG] + list(GEMMA_LOGS.values())},
               "outputs_sha256": {f"{HERE}/{o}": sha(f"{HERE}/{o}") for o in outs},
               "timestamp": dt.datetime.now().astimezone().isoformat(timespec="seconds")},
              open(f"{HERE}/manifest.json", "w"), indent=1)


if __name__ == "__main__":
    main()
