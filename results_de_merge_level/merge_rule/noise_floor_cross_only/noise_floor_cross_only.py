#!/usr/bin/env python3
"""Merge threshold from a floor of assumed-distinct cross-lineage pairs only (deployed reference).

Changed from ../noise_floor/noise_floor.py (Rachel, 2026-12-10): the seven distinct sibling pairs were chosen for
low confusion (circular), so the floor is the cross-lineage pairs only. "Noise pairs" -> "assumed-distinct pairs".
Adds a percentile table (90/95/99/max) with bootstrap CIs, the top-10 assumed-distinct pairs with cell and study
counts, a sensitivity table (percentile x study requirement, and a CI-lower-bound rule), and the F1 gain of merging.

Deployed classifier: scVI RF, whole cortex reference, 500 cells per type, cutoff 0.
Reads only cached tables (no prediction files):
  ../counts_scvi_rf_500.tsv.gz  per-sample author x predicted subclass counts (build_counts.py)
  ../f1_groups.tsv              deployed F1 per type and merged pair (check of the F1 recomputed here)
  ../de_by_type.tsv             benchmark type -> v2.2.0 pipeline DE label (to count DE types)

Statistic for an unordered pair (A, B): rate A->B = share of author A cells called B, per sample; mean over samples
per study; mean across studies; s = max(A->B, B->A). Cells are never pooled.
Assumed-distinct pairs: cross-lineage pairs only. Pairs need data in >= 2 studies. Floor X_p = p-th percentile of s.
Bootstrap: resample samples with replacement within each study (B = 2000), recompute s for every pair.
Main rule: pool A and B when s > X_99 and at least two studies exceed X_99 (strict, so a zero floor does not pass every pair) (per-study max over both directions).
Candidates: all sibling pairs. F1 gain = merged F1 - max(F1_A, F1_B); flagged when < 0.02.

Run: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python -I noise_floor_cross_only.py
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
DEPLOYED = "whole_cortex"
SEED, NBOOT, PCT, MIN_STUDIES, GAIN_MIN = 1, 2000, 99, 2, 0.02
PCTS, REQS = (90, 95, 99), (1, 2, 3)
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




def ix(a, b):
    return TYPES.index(a), TYPES.index(b)


def pair_cells(c, studies, Sst, a, b):
    """descriptive counts for one pair: author cells of each type, cells confused each way, studies and samples."""
    d = c[c.author_subclass.isin([a, b])]
    nA, nB = d[d.author_subclass == a].n.sum(), d[d.author_subclass == b].n.sum()
    ab = d[(d.author_subclass == a) & (d.predicted_subclass == b)]
    ba = d[(d.author_subclass == b) & (d.predicted_subclass == a)]
    conf = pd.concat([ab, ba])
    i, j = ix(a, b)
    per = Sst[:, i, j]
    ok = ~np.isnan(per)
    top = int(np.nanargmax(per)) if ok.any() else None
    nz = per[ok & (per > 0)]
    return dict(n_cells_A=int(nA), n_cells_B=int(nB), n_cells_A_to_B=int(ab.n.sum()), n_cells_B_to_A=int(ba.n.sum()),
                n_samples_confused=conf["query"].nunique(), studies_with_data=int(ok.sum()),
                studies_nonzero=int(len(nz)), top_study=studies[top] if top is not None else "",
                top_study_s=per[top] if top is not None else np.nan,
                share_of_study_sum_top=per[top] / np.nansum(per) if top is not None and np.nansum(per) > 0 else np.nan,
                per_study_s="; ".join(f"{s}={v:.3f}" for s, v in zip(studies, per) if not np.isnan(v)))


def main():
    started = dt.datetime.now().astimezone().isoformat(timespec="seconds")
    c = pd.read_csv(COUNTS, sep="\t", dtype={"n": int})
    c = c[c.reference == DEPLOYED]
    arrs = rate_arrays(c)
    studies = list(arrs)
    sm, M = summarise(arrs)
    S = pair_stat(M)
    Sst = np.fmax(sm, np.transpose(sm, (0, 2, 1)))  # per study max over directions

    upairs = [(a, b) for a, b in it.combinations(TYPES, 2)]
    f1 = f1_per_group(c, [(t,) for t in TYPES] + upairs)
    cache = pd.read_csv(F1_CACHE, sep="\t")
    cache = cache[cache.setting == "deployed"].set_index("group").f1
    max_dev = max(abs(f1[g] - v) for g, v in cache.items() if g in f1)
    assert max_dev < 1e-3, f"F1 differs from f1_groups.tsv by {max_dev}"

    rng = np.random.default_rng(SEED)
    boot = np.empty((NBOOT, len(TYPES), len(TYPES)))
    for b in range(NBOOT):
        idx = {s: rng.integers(0, arr.shape[0], arr.shape[0]) for s, arr in arrs.items()}
        boot[b] = pair_stat(summarise(arrs, idx)[1])
    rows = []
    for a, b in upairs:
        i, j = ix(a, b)
        per = Sst[:, i, j]
        n_st = int(np.sum(~np.isnan(per)))
        fa, fb, fm = f1[a], f1[b], f1[f"{a} + {b}"]
        rows.append(dict(A=a, B=b, kind="sibling" if LIN[a] == LIN[b] else "cross-lineage", lineage_A=LIN[a],
                         lineage_B=LIN[b], A_to_B=M[i, j], B_to_A=M[j, i], s=S[i, j],
                         ci_lo=np.nanpercentile(boot[:, i, j], 2.5), ci_hi=np.nanpercentile(boot[:, i, j], 97.5),
                         studies_with_data=n_st, max_study=np.nanmax(per) if n_st else np.nan,
                         f1_A=fa, f1_B=fb, f1_merged=fm, f1_gain=fm - np.nanmax([fa, fb])))
    pt = pd.DataFrame(rows)
    pt = pt[pt.studies_with_data >= MIN_STUDIES].copy()
    pt["assumed_distinct"] = pt.kind == "cross-lineage"
    pt["f1_gain_below_0.02"] = pt.f1_gain < GAIN_MIN
    ad = pt[pt.assumed_distinct]
    ni = [ix(a, b) for a, b in zip(ad.A, ad.B)]
    bs = np.array([[boot[r, i, j] for i, j in ni] for r in range(NBOOT)])  # NBOOT x pairs

    # percentile table with bootstrap CIs; with and without the three highest pairs
    top3 = ad.nlargest(3, "s")
    keep = ~ad.index.isin(top3.index)
    prow = []
    for name, v, bv in (("all 240", ad.s.values, bs), ("without top 3", ad.s.values[keep], bs[:, keep])):
        for p in PCTS + ("max",):
            f = (lambda x, ax=None: np.nanmax(x, axis=ax)) if p == "max" else \
                (lambda x, ax=None, p=p: np.nanpercentile(x, p, axis=ax))
            lo, hi = np.percentile(f(bv, 1), [2.5, 97.5])
            prow.append(dict(floor_set=name, n_pairs=len(v), statistic=f"p{p}" if p != "max" else "max",
                             value=float(f(v)), boot_lo=lo, boot_hi=hi))
    ptab = pd.DataFrame(prow)
    X = {p: float(np.percentile(ad.s, p)) for p in PCTS}

    # ten highest assumed-distinct pairs with cell and study counts
    top10 = ad.nlargest(10, "s")[["A", "B", "A_to_B", "B_to_A", "s", "ci_lo", "ci_hi"]].reset_index(drop=True)
    top10 = pd.concat([top10, pd.DataFrame([pair_cells(c, studies, Sst, a, b)
                                            for a, b in zip(top10.A, top10.B)])], axis=1)

    # candidates: all sibling pairs
    cand = pt[pt.kind == "sibling"].copy()
    for p in PCTS:
        cand[f"studies_reach_p{p}"] = [int(np.nansum(Sst[:, i, j] > X[p])) for i, j in
                                       (ix(a, b) for a, b in zip(cand.A, cand.B))]
    cand["ci_class"] = np.where(cand.ci_lo > X[99], "clearly above", np.where(
        cand.ci_hi < X[99], "clearly below", "inside (CI spans X)"))
    cand["pass_rule"] = (cand.s > X[99]) & (cand.studies_reach_p99 >= MIN_STUDIES)
    cand["named"] = [(a, b) in NAMED or (b, a) in NAMED for a, b in zip(cand.A, cand.B)]
    cand = cand.sort_values("s", ascending=False)

    de = pd.read_csv(DE, sep="\t")
    lab = dict(zip(de.benchmark_type, de.pipeline_label_v220))

    def n_de(gs):
        m = {l: l for l in de.pipeline_label_v220}
        for g in gs:
            ls = [lab[t] for t in g if t in lab]
            for l in ls:
                m[l] = ls[0]
        return len(set(m[l] for l in de.pipeline_label_v220))

    rules = [("no merge", None, None, np.zeros(len(cand), bool)), ("today (subclassvasc)", None, None, None)]
    for p in PCTS:
        for k in REQS:
            rules.append((f"s > p{p} and >= {k} studies exceed it", X[p], k,
                          (cand.s > X[p]) & (cand[f"studies_reach_p{p}"] >= k)))
    for p in (99, 95):
        rules.append((f"CI lower bound > p{p}", X[p], None, cand.ci_lo > X[p]))
    gl = []
    for name, x, k, m in rules:
        gs = [TODAY] if m is None else components(list(zip(cand[m].A, cand[m].B)))
        gf = f1_per_group(c, gs)
        gl.append(dict(rule=name, floor=x, study_req=k, n_groups=len(gs), n_de_types=n_de(gs),
                       groups="; ".join(" + ".join(g) for g in gs) or "none",
                       f1_merged="; ".join(f"{gf[' + '.join(g)]:.3f}" for g in gs)))
    sens = pd.DataFrame(gl)

    thr = pd.DataFrame([dict(percentile=PCT, X=X[99], X_boot_lo=ptab.query("floor_set=='all 240' and statistic=='p99'")
                             .boot_lo.item(), X_boot_hi=ptab.query("floor_set=='all 240' and statistic=='p99'")
                             .boot_hi.item(), p95=X[95], p90=X[90], n_assumed_distinct=len(ad), n_boot=NBOOT,
                             seed=SEED, f1_check_max_abs_diff=max_dev)])
    outs = {"threshold.tsv": thr, "percentiles.tsv": ptab, "top10_assumed_distinct.tsv": top10,
            "pairs_all.tsv": pt, "candidates.tsv": cand, "sensitivity.tsv": sens}
    for k, v in outs.items():
        v.round(4).to_csv(f"{HERE}/{k}", sep="\t", index=False)

    figure(ad, top3, cand, X)

    files = list(outs) + ["fig_noise_floor_cross_only.png"]
    json.dump({"script": os.path.abspath(__file__), "script_sha256": sha(os.path.abspath(__file__)),
               "data_version": "census 2024-07-01; human; scvi_rf; ref_500; cutoff 0; deployed whole_cortex; "
                               "relabel_2026-11-20 scoring; psychENCODE v2.2.0 DE labels",
               "inputs_sha256": {p: sha(p) for p in (COUNTS, F1_CACHE, DE)},
               "outputs_sha256": {f"{HERE}/{o}": sha(f"{HERE}/{o}") for o in files},
               "started": started, "finished": dt.datetime.now().astimezone().isoformat(timespec="seconds")},
              open(f"{HERE}/manifest.json", "w"), indent=1)
    pd.set_option("display.width", 250, "display.max_columns", 30, "display.max_colwidth", 90)
    print(ptab, top10.drop(columns="per_study_s"), top10[["A", "B", "per_study_s"]],
          cand[["A", "B", "s", "ci_lo", "ci_hi", "studies_reach_p99", "pass_rule", "f1_gain"]],
          sens.drop(columns="f1_merged"), sep="\n")


def figure(ad, top3, cand, X):
    show = cand[cand.named | (cand.s >= 0.5 * X[99])].sort_values("s")
    fig = plt.figure(figsize=(fs.FULL_W, fs.FULL_W * 0.95))
    gsp = fig.add_gridspec(1, 2, width_ratios=[1.35, 1], left=0.25, right=0.98, bottom=0.27, top=0.95, wspace=0.08)
    ax, bx = fig.add_subplot(gsp[0]), fig.add_subplot(gsp[1])
    rng = np.random.default_rng(0)
    y0 = -1.8
    v = 100 * ad.s.values
    ax.boxplot([v], positions=[y0], vert=False, widths=0.9, showfliers=False,
               medianprops=dict(color="black"), boxprops=dict(color="#555555"), whiskerprops=dict(color="#555555"),
               capprops=dict(color="#555555"))
    jit = pd.Series(rng.uniform(-0.35, 0.35, len(v)), index=ad.index)
    ax.scatter(v, y0 + jit.values, s=9, c="#9E9E9E", alpha=0.7, lw=0, zorder=3)
    t3 = top3.sort_values("s", ascending=False)
    for k, r in enumerate(t3.itertuples(), 1):  # numbered labels above the three highest floor pairs
        ax.scatter(100 * r.s, y0 + jit[r.Index], s=14, c="black", lw=0, zorder=4)
        ax.text(100 * r.s, y0 + 0.5, str(k), ha="center", va="bottom")
    key = [f"{k} {short(r.A)}–{short(r.B)}" for k, r in enumerate(t3.itertuples(), 1)]
    ax.text(0.02, y0 - 0.65, ", ".join(key[:2]) + ",\n" + key[2], ha="left", va="top",
            transform=ax.get_yaxis_transform(), zorder=5, bbox=dict(facecolor="white", edgecolor="none", pad=1))
    colmap = {"clearly above": "#B64342", "inside (CI spans X)": "#E69F00", "clearly below": "#2166AC"}
    for k, r in enumerate(show.itertuples()):
        ax.plot([100 * r.ci_lo, 100 * r.ci_hi], [k, k], color=colmap[r.ci_class], lw=1.6)
        ax.scatter(100 * r.s, k, s=28, color=colmap[r.ci_class], zorder=4, marker="o" if r.pass_rule else "D")
    for p, ls in ((99, "--"), (95, ":")):
        ax.axvline(100 * X[p], color="#B64342", lw=1.2, ls=ls)
    for p, ha, dx in ((99, "left", 4), (95, "right", -4)):
        ax.annotate(f"p{p}\n{100 * X[p]:.1f}%", (100 * X[p], len(show) - 0.2), xytext=(dx, 0),
                    textcoords="offset points", color="#B64342", va="bottom", ha=ha)
    ax.set_xscale("symlog", linthresh=1)
    ax.set_xlim(-0.2, 100)
    ax.set_xticks([0, 1, 3, 10, 30, 100], ["0", "1", "3", "10", "30", "100"])
    labs = [f"{short(r.A)} – {short(r.B)}" for r in show.itertuples()]
    ax.set_yticks(list(range(len(show))) + [y0], labs + [f"Assumed distinct\n({len(ad)} cross-lineage)"])
    ax.set_ylim(y0 - 2.9, len(show) + 1.2)
    ax.set_xlabel("Confusion, max of both directions (%)")
    for lab_, col in colmap.items():
        ax.scatter([], [], color=col, s=28, label=lab_.replace("X", "p99"))
    ax.scatter([], [], color="#555555", s=28, marker="o", label="passes (2+ studies above p99)")
    ax.scatter([], [], color="#555555", s=28, marker="D", label="fails rule")
    for k, r in enumerate(show.itertuples()):
        low = r.f1_gain < GAIN_MIN
        bx.plot([r.f1_A, r.f1_B], [k, k], color="#BDBDBD", lw=1, zorder=1)
        bx.scatter([r.f1_A, r.f1_B], [k, k], s=22, facecolor="white", edgecolor="#555555", zorder=2)
        bx.scatter(r.f1_merged, k, s=40, color="#9E9E9E" if low else "black", marker="|", zorder=3, lw=2)
    bx.scatter([], [], s=22, facecolor="white", edgecolor="#555555", label="F1 separate (each type)")
    bx.scatter([], [], s=40, color="black", marker="|", lw=2, label="F1 merged, gain ≥ 0.02")
    bx.scatter([], [], s=40, color="#9E9E9E", marker="|", lw=2, label="F1 merged, gain < 0.02")
    bx.set_ylim(ax.get_ylim())
    bx.set_yticks([])
    bx.spines["left"].set_visible(False)
    bx.set_xlim(0.35, 1.02)
    bx.set_xlabel("Deployed F1")
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = bx.get_legend_handles_labels()
    fig.legend(h1 + h2, l1 + l2, loc="lower center", ncol=2, bbox_to_anchor=(0.55, 0.0), handletextpad=0.3,
               columnspacing=1.2)
    fs.letter(fig, 0.05, fig.get_size_inches()[1] - 0.05, "A")
    w = fig.get_size_inches()[0]
    fs.letter(fig, w * (0.25 + 0.73 * 1.35 / 2.35 + 0.01), fig.get_size_inches()[1] - 0.05, "B")
    fs.save(fig, f"{HERE}/fig_noise_floor_cross_only.png", qa_json=f"{HERE}/fig_noise_floor_cross_only_qa.json")


if __name__ == "__main__":
    main()
