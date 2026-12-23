#!/usr/bin/env python3
"""Merge threshold from a noise floor of clearly distinct cell-type pairs (deployed reference).

Deployed classifier: scVI RF, whole cortex reference, 500 cells per type, cutoff 0.
Reads only cached tables (no prediction files):
  ../counts_scvi_rf_500.tsv.gz  per-sample author x predicted subclass counts (build_counts.py)
  ../f1_groups.tsv              deployed F1 per type and merged pair (check of the F1 recomputed here)
  ../de_by_type.tsv             benchmark type -> v2.2.0 pipeline DE label (to count DE types)
  annotation-benchmark meta/census_map/census_terms_homo_sapiens_2024-07-01.tsv (git tracked) and
  sc-annotation-pipeline-rachel-dev assets/rename_cells_homo_sapiens.tsv: raw reference labels per collection.

Statistic for an unordered pair (A, B): rate A->B = share of author A cells called B, per sample; mean over samples
per study; mean across studies; s = max(A->B, B->A). Cells are never pooled.
Noise pairs: (i) cross-lineage pairs; (ii) sibling pairs with deployed F1 >= 0.9 for both types and s < 0.05.
Pairs need data in >= 2 studies. X = 99th percentile of s over noise pairs.
Bootstrap: resample samples with replacement within each study (B = 2000), recompute s for every pair.
Rule: pool A and B when s >= X and at least two studies reach X (per-study max over both directions).

Run: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python -I noise_floor.py
"""
import datetime as dt
import hashlib
import itertools as it
import json
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
UP = os.path.dirname(HERE)
sys.path.insert(0, os.path.dirname(os.path.dirname(UP)))
import figstyle as fs  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

COUNTS = f"{UP}/counts_scvi_rf_500.tsv.gz"
F1_CACHE = f"{UP}/f1_groups.tsv"
DE = f"{UP}/de_by_type.tsv"
TERMS = ("/space/grp/rschwartz/rschwartz/annotation-benchmark/meta/census_map/"
         "census_terms_homo_sapiens_2024-07-01.tsv")
RENAME = "/space/grp/rschwartz/rschwartz/sc-annotation-pipeline-rachel-dev/assets/rename_cells_homo_sapiens.tsv"
COLL2REF = {  # cellxgene collection -> benchmark references (annotation-benchmark predict/bin/get_ref_support.py).
    # whole_cortex pools collections: its sub_500 ref_counts hold B cell 53, Myeloid 81, Erythroid 239 = Ma et al. counts.
    "Molecular and cellular evolution of the primate dorsolateral prefrontal cortex":
        "Single-nucleus_transcriptome_data_from_the_dlPFC (Ma et al. 2022); also in whole_cortex (deployed)",
    "SEA-AD: Seattle Alzheimer’s Disease Brain Cell Atlas": "SEA-AD DLPFC, SEA-AD MTG",
    "Transcriptomic cytoarchitecture reveals principles of human neocortex organization":
        "six Dissection_* references, Human_Multiple_Cortical_Areas_SMART-seq; also in whole_cortex (deployed)",
}
DEPLOYED = "whole_cortex"
SEED, NBOOT, PCT, F1_MIN, SIB_MAX, MIN_STUDIES = 1, 2000, 99, 0.9, 0.05, 2
TODAY = ("Endothelial", "Pericyte", "SMC", "VLMC")
LINEAGE = {
    "excitatory": ["L2/3-6 IT", "L5 ET", "L5/6 NP", "L6 CT", "L6b"],
    "inhibitory": ["LAMP5", "VIP", "SNCG", "PAX6", "PVALB", "SST", "Chandelier"],
    "glia": ["Astrocyte", "Oligodendrocyte", "OPC"],
    "vascular": ["Endothelial", "Pericyte", "SMC", "VLMC", "Erythroid"],
    "immune": ["Microglia", "Macrophage", "Myeloid", "B Cell", "T Cell"],
}
LIN = {t: l for l, ts in LINEAGE.items() for t in ts}
TYPES = list(LIN)
NAMED = [("Pericyte", "VLMC"), ("SMC", "VLMC"), ("Endothelial", "VLMC"), ("Endothelial", "Pericyte"),
         ("L6 CT", "L6b"), ("Chandelier", "PVALB"), ("Microglia", "T Cell")]
SHORT = {"Endothelial": "Endo", "Pericyte": "PC", "Oligodendrocyte": "Oligo", "Astrocyte": "Astro",
         "Microglia": "Micro", "Chandelier": "Chand", "L2/3-6 IT": "IT"}


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


def short(t):
    return SHORT.get(t, t)


def rate_arrays(c):
    """Per study: array (samples x A x B) of rate A->B, NaN where the sample has no author A cells."""
    a = c[c.author_subclass.isin(TYPES)]
    n = a.groupby(["study", "query", "author_subclass", "predicted_subclass"]).n.sum()
    out = {}
    for s, d in n.groupby(level="study"):
        w = d.droplevel("study").unstack("predicted_subclass", fill_value=0)
        w = w.reindex(columns=TYPES, fill_value=0)
        tot = d.droplevel("study").groupby(level=["query", "author_subclass"]).sum()
        r = w.div(tot, axis=0)  # denominator: all predictions on A cells, including coarse labels
        qs = sorted(r.index.get_level_values("query").unique())
        arr = np.full((len(qs), len(TYPES), len(TYPES)), np.nan)
        qi = {q: i for i, q in enumerate(qs)}
        for (q, A), row in r.iterrows():
            arr[qi[q], TYPES.index(A), :] = row.values
        out[s] = arr
    return out


def summarise(arrs, idx=None):
    """study means (study x A x B) and cross-study mean (A x B). idx: per-study sample index arrays."""
    sm = []
    for s, arr in arrs.items():
        x = arr if idx is None else arr[idx[s]]
        with np.errstate(all="ignore"):
            sm.append(np.nanmean(x, axis=0))
    sm = np.stack(sm)
    with np.errstate(all="ignore"):
        return sm, np.nanmean(sm, axis=0)


def pair_stat(M):
    """unordered pair statistic: max over both directions (ignoring untestable directions)."""
    with np.errstate(all="ignore"):
        return np.fmax(M, M.T)


def f1_per_group(c, groups):
    """deployed F1 per sample, then per study, then across studies (as merge_rule.f1_table)."""
    res = {}
    for g in groups:
        gs = set(g)
        yt, yp = c.author_subclass.isin(gs), c.predicted_subclass.isin(gs)
        d = c.assign(tp=c.n * (yt & yp), nt=c.n * yt, npd=c.n * yp)
        s = d.groupby(["study", "query"])[["tp", "nt", "npd"]].sum().reset_index()
        s = s[s.nt > 0]
        s["f1"] = 2 * s.tp / (s.nt + s.npd)
        res[" + ".join(g)] = s.groupby("study").f1.mean().mean() if len(s) else np.nan
    return res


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
    return [tuple(sorted(v, key=TYPES.index)) for v in g.values() if len(v) > 1]


def reference_splits():
    t = pd.read_csv(TERMS, sep="\t")
    ren = pd.read_csv(RENAME, sep="\t")
    sub = dict(zip(ren.cell_type, ren.subclass_cell_type))
    t["pipeline_subclass"] = t.cell_type.map(sub).fillna("(not in rename table)")
    t["references"] = t.collection_name.map(COLL2REF)
    fam = {"IT layers": t.pipeline_subclass.str.contains("intratelencephalic"),
           "Lamp5 / Lamp5 Lhx6": t.cell_type.str.contains("lamp5|Lhx6", case=False),
           "Sst / Sst Chodl": t.cell_type.str.contains("sst|Chodl", case=False),
           "immune": t.cell_type.isin(["microglial cell", "macrophage", "myeloid cell", "B cell", "T cell"])}
    rows = []
    for name, m in fam.items():
        for coll, d in t[m].groupby("collection_name"):
            labs = sorted(d.cell_type)
            rows.append(dict(split=name, collection=coll, references=COLL2REF[coll], n_raw_labels=len(labs),
                             raw_labels="; ".join(f"{l} ({n})" for l, n in zip(d.cell_type, d.n_cells)),
                             pipeline_subclasses="; ".join(sorted(set(d.pipeline_subclass))),
                             split_survives_pipeline=d.pipeline_subclass.nunique() > 1))
    return pd.DataFrame(rows)


def main():
    started = dt.datetime.now().astimezone().isoformat(timespec="seconds")
    c = pd.read_csv(COUNTS, sep="\t", dtype={"n": int})
    c = c[c.reference == DEPLOYED]
    arrs = rate_arrays(c)
    studies = list(arrs)
    sm, M = summarise(arrs)
    S = pair_stat(M)
    Sst = np.fmax(sm, np.transpose(sm, (0, 2, 1)))  # per study max over directions

    # F1 per type and per pair (check against the cached deployed F1)
    upairs = [(a, b) for a, b in it.combinations(TYPES, 2)]
    f1 = f1_per_group(c, [(t,) for t in TYPES] + upairs)
    cache = pd.read_csv(F1_CACHE, sep="\t")
    cache = cache[cache.setting == "deployed"].set_index("group").f1
    chk = [(g, f1[g], v) for g, v in cache.items() if g in f1]
    max_dev = max(abs(a - b) for _, a, b in chk)
    assert max_dev < 1e-3, f"F1 differs from f1_groups.tsv by {max_dev}"

    # pair table
    rng = np.random.default_rng(SEED)
    boot = np.empty((NBOOT, len(TYPES), len(TYPES)))
    for b in range(NBOOT):
        idx = {s: rng.integers(0, arr.shape[0], arr.shape[0]) for s, arr in arrs.items()}
        boot[b] = pair_stat(summarise(arrs, idx)[1])
    rows = []
    for a, b in upairs:
        i, j = TYPES.index(a), TYPES.index(b)
        per = Sst[:, i, j]
        n_st = int(np.sum(~np.isnan(per)))
        sib = LIN[a] == LIN[b]
        fa, fb = f1[a], f1[b]
        rows.append(dict(A=a, B=b, kind="sibling" if sib else "cross-lineage", lineage_A=LIN[a], lineage_B=LIN[b],
                         A_to_B=M[i, j], B_to_A=M[j, i], s=S[i, j], ci_lo=np.nanpercentile(boot[:, i, j], 2.5),
                         ci_hi=np.nanpercentile(boot[:, i, j], 97.5), studies_with_data=n_st,
                         max_study=np.nanmax(per) if n_st else np.nan, f1_A=fa, f1_B=fb, f1_merged=f1[f"{a} + {b}"]))
    pt = pd.DataFrame(rows)
    pt = pt[pt.studies_with_data >= MIN_STUDIES].copy()
    pt["noise"] = (pt.kind == "cross-lineage") | ((pt.kind == "sibling") & (pt.f1_A >= F1_MIN) &
                                                 (pt.f1_B >= F1_MIN) & (pt.s < SIB_MAX))
    noise = pt[pt.noise]

    # noise distributions per level (ordered pairs of the noise set)
    lev = []
    keyset = {(TYPES.index(a), TYPES.index(b)) for a, b in zip(noise.A, noise.B)}
    keyset |= {(j, i) for i, j in keyset}
    for grp, sel in (("all noise", None), ("cross-lineage", "cross-lineage"), ("sibling distinct", "sibling")):
        ks = [k for k in keyset if sel is None or (LIN[TYPES[k[0]]] == LIN[TYPES[k[1]]]) == (sel == "sibling")]
        samp = np.concatenate([arr[:, i, j][~np.isnan(arr[:, i, j])] for arr in arrs.values() for i, j in ks])
        stud = np.array([sm[s, i, j] for s in range(len(studies)) for i, j in ks if not np.isnan(sm[s, i, j])])
        cross = np.array([M[i, j] for i, j in ks if not np.isnan(M[i, j])])
        sub = noise if sel is None else noise[noise.kind == sel]
        for name, v in (("sample (ordered pair)", samp), ("study (ordered pair)", stud),
                        ("across studies (ordered pair)", cross), ("pair statistic s", sub.s.values)):
            lev.append(dict(noise_set=grp, level=name, n=len(v), median=np.median(v), p95=np.percentile(v, 95),
                            p99=np.percentile(v, 99), max=v.max()))
    lev = pd.DataFrame(lev)

    # threshold and its bootstrap CI (percentile of the noise pairs' bootstrap statistics)
    X = float(np.percentile(noise.s, PCT))
    ni = [(TYPES.index(a), TYPES.index(b)) for a, b in zip(noise.A, noise.B)]
    bx = np.array([np.nanpercentile([boot[r, i, j] for i, j in ni], PCT) for r in range(NBOOT)])
    X_lo, X_hi = np.percentile(bx, [2.5, 97.5])
    p95 = float(np.percentile(noise.s, 95))

    # candidates: sibling pairs outside the noise set
    cand = pt[(pt.kind == "sibling") & ~pt.noise].copy()
    cand["studies_reach_X"] = [int(np.nansum(Sst[:, TYPES.index(a), TYPES.index(b)] >= X))
                               for a, b in zip(cand.A, cand.B)]
    cand["ci_class"] = np.where(cand.ci_lo > X, "clearly above", np.where(cand.ci_hi < X, "clearly below",
                                                                       "inside (CI spans X)"))
    cand["pass_rule"] = (cand.s >= X) & (cand.studies_reach_X >= MIN_STUDIES)
    cand["named"] = [(a, b) in NAMED or (b, a) in NAMED for a, b in zip(cand.A, cand.B)]
    cand = cand.sort_values("s", ascending=False)

    # groups and DE type counts
    groups = components(list(zip(cand[cand.pass_rule].A, cand[cand.pass_rule].B)))
    de = pd.read_csv(DE, sep="\t")
    lab = dict(zip(de.benchmark_type, de.pipeline_label_v220))

    def n_de(gs):
        m = {l: l for l in de.pipeline_label_v220}
        for g in gs:
            ls = [lab[t] for t in g if t in lab]
            for l in ls:
                m[l] = ls[0]
        return len(set(m[l] for l in de.pipeline_label_v220))
    gf1 = f1_per_group(c, groups + [TODAY])
    grp = pd.DataFrame([dict(version=v, groups="; ".join(" + ".join(g) for g in gs) or "none", n_de_types=n_de(gs),
                             f1_merged="; ".join(f"{gf1[' + '.join(g)]:.3f}" for g in gs))
                        for v, gs in (("no merge", []), ("today (subclassvasc)", [TODAY]),
                                      (f"noise rule X = {X:.3f}", groups))])

    splits = reference_splits()

    thr = pd.DataFrame([dict(percentile=PCT, X=X, X_boot_lo=X_lo, X_boot_hi=X_hi, p95=p95,
                             n_noise_pairs=len(noise), n_cross=int((noise.kind == "cross-lineage").sum()),
                             n_sibling_distinct=int((noise.kind == "sibling").sum()), n_boot=NBOOT, seed=SEED,
                             f1_check_max_abs_diff=max_dev)])
    outs = {"threshold.tsv": thr, "noise_levels.tsv": lev, "pairs_all.tsv": pt, "candidates.tsv": cand,
            "groups.tsv": grp, "reference_splits.tsv": splits}
    for k, v in outs.items():
        v.round(4).to_csv(f"{HERE}/{k}", sep="\t", index=False)

    figure(noise, cand, X, X_lo, X_hi, p95)

    files = list(outs) + ["fig_noise_floor.png"]
    json.dump({"script": os.path.abspath(__file__), "script_sha256": sha(os.path.abspath(__file__)),
               "data_version": "census 2024-07-01; human; scvi_rf; ref_500; cutoff 0; deployed whole_cortex; "
                               "relabel_2026-11-20 scoring; psychENCODE v2.2.0 DE labels",
               "inputs_sha256": {p: sha(p) for p in (COUNTS, F1_CACHE, DE, TERMS, RENAME)},
               "outputs_sha256": {f"{HERE}/{o}": sha(f"{HERE}/{o}") for o in files},
               "started": started, "finished": dt.datetime.now().astimezone().isoformat(timespec="seconds")},
              open(f"{HERE}/manifest.json", "w"), indent=1)
    print(thr.T, lev, cand[["A", "B", "s", "ci_lo", "ci_hi", "studies_reach_X", "ci_class", "pass_rule"]], grp,
          sep="\n")


def figure(noise, cand, X, X_lo, X_hi, p95):
    show = cand[cand.named | (cand.s >= 0.5 * X)].sort_values("s")
    fig = plt.figure(figsize=(fs.FULL_W, fs.FULL_W * 0.95))
    gsp = fig.add_gridspec(1, 2, width_ratios=[1.35, 1], left=0.25, right=0.98, bottom=0.30, top=0.95, wspace=0.08)
    ax, bx = fig.add_subplot(gsp[0]), fig.add_subplot(gsp[1])
    rng = np.random.default_rng(0)
    y_noise = -1.6
    # noise floor: box + strip on one row at the bottom
    v = 100 * noise.s.values
    ax.boxplot([v], positions=[y_noise], vert=False, widths=0.9, showfliers=False,
               medianprops=dict(color="black"), boxprops=dict(color="#555555"), whiskerprops=dict(color="#555555"),
               capprops=dict(color="#555555"))
    cols = np.where(noise.kind == "sibling", "#2166AC", "#9E9E9E")
    ax.scatter(v, y_noise + rng.uniform(-0.35, 0.35, len(v)), s=9, c=cols, alpha=0.7, lw=0, zorder=3)
    yy = np.arange(len(show))
    colmap = {"clearly above": "#B64342", "inside (CI spans X)": "#E69F00", "clearly below": "#2166AC"}
    for k, r in enumerate(show.itertuples()):
        ax.plot([100 * r.ci_lo, 100 * r.ci_hi], [k, k], color=colmap[r.ci_class], lw=1.6)
        ax.scatter(100 * r.s, k, s=28, color=colmap[r.ci_class], zorder=4, marker="o" if r.pass_rule else "D")
    ax.axvspan(100 * X_lo, 100 * X_hi, color="#B64342", alpha=0.12, lw=0)
    ax.axvline(100 * X, color="#B64342", lw=1.2, ls="--")
    ax.text(100 * X, len(show) - 0.2, f" X = {100 * X:.1f}%", color="#B64342", va="bottom", ha="left")
    ax.set_xscale("symlog", linthresh=1)
    ax.set_xlim(-0.2, 100)
    ax.set_xticks([0, 1, 3, 10, 30, 100], ["0", "1", "3", "10", "30", "100"])
    labs = [f"{short(r.A)} – {short(r.B)}" for r in show.itertuples()]
    ax.set_yticks(list(yy) + [y_noise], labs + [f"Noise floor ({len(noise)} pairs)"])
    ax.set_ylim(y_noise - 0.9, len(show) + 0.6)
    ax.set_xlabel("Confusion, max of both directions (%)")
    # legend proxies (one legend under both panels)
    for lab_, col in colmap.items():
        ax.scatter([], [], color=col, s=28, label=lab_)
    ax.scatter([], [], color="#555555", s=28, marker="o", label="passes rule (2+ studies reach X)")
    ax.scatter([], [], color="#555555", s=28, marker="D", label="fails rule")
    ax.scatter([], [], color="#9E9E9E", s=12, label="noise: cross-lineage pair")
    ax.scatter([], [], color="#2166AC", s=12, alpha=0.7, label="noise: distinct sibling pair")
    # panel B: F1 separate vs merged
    for k, r in enumerate(show.itertuples()):
        bx.plot([r.f1_A, r.f1_B], [k, k], color="#BDBDBD", lw=1, zorder=1)
        bx.scatter([r.f1_A, r.f1_B], [k, k], s=22, facecolor="white", edgecolor="#555555", zorder=2)
        bx.scatter(r.f1_merged, k, s=34, color="black", marker="|", zorder=3, lw=2)
    bx.scatter([], [], s=22, facecolor="white", edgecolor="#555555", label="separate")
    bx.scatter([], [], s=34, color="black", marker="|", lw=2, label="merged")
    bx.set_ylim(ax.get_ylim())
    bx.set_yticks([])
    bx.spines["left"].set_visible(False)
    bx.set_xlim(0.35, 1.02)
    bx.set_xlabel("Deployed F1")
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = bx.get_legend_handles_labels()
    fig.legend(h1 + h2, l1 + ["F1 separate (each type)", "F1 merged"], loc="lower center", ncol=2,
               bbox_to_anchor=(0.55, 0.0), handletextpad=0.3, columnspacing=1.2)
    fs.letter(fig, 0.05, fig.get_size_inches()[1] - 0.05, "A")
    w = fig.get_size_inches()[0]
    fs.letter(fig, w * (0.25 + 0.73 * 1.35 / 2.35 + 0.01), fig.get_size_inches()[1] - 0.05, "B")
    fs.save(fig, f"{HERE}/fig_noise_floor.png", qa_json=f"{HERE}/fig_noise_floor_qa.json")


if __name__ == "__main__":
    main()
