#!/usr/bin/env python3
"""Noise floor with "assumed distinct = different family" (Rachel, 2026-12-10). Deployed reference only.

Changed from ../noise_floor_cross_only/noise_floor_cross_only.py and its fig_v4/fig_noise_floor_v4.py: the hand-made
lineage groups (excitatory, inhibitory, glia, vascular, immune) are gone. Each benchmark subclass type is mapped to its
row in the pipeline rename table (sc-annotation-pipeline-rachel-dev/assets/rename_cells_homo_sapiens.tsv) and takes
family_cell_type from there.
  assumed-distinct pairs (floor set): subclass pairs whose family_cell_type differs.
  candidate pairs: subclass pairs that share family_cell_type (even if class_cell_type differs).
Figure colours for panel A come from the family level of benchmark-post-hoc/manuscript_palette.tsv.

Statistic, bootstrap, F1 and DE-type count are reused unchanged by importing the earlier script (no copy):
rate A->B per sample, mean per study, mean across studies, s = max(A->B, B->A); B = 2000 resamples of samples within
study; pairs need data in >= 2 studies. Floor = p99 of s over the assumed-distinct pairs (p95 in the table only).
Rule: s > floor and >= 2 studies above the floor. Reads cached tables only (no prediction files).

Run: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python -I noise_floor_family.py
"""
import datetime as dt
import hashlib
import importlib.util
import itertools as it
import json
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
UP = os.path.dirname(HERE)
ROOT = os.path.dirname(os.path.dirname(UP))
sys.path.insert(0, ROOT)
_spec = importlib.util.spec_from_file_location("nfc", f"{UP}/noise_floor_cross_only/noise_floor_cross_only.py")
nfc = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(nfc)
import figstyle as fs  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

COUNTS, F1_CACHE, DE = nfc.COUNTS, nfc.F1_CACHE, nfc.DE
RENAME = "/space/grp/rschwartz/rschwartz/sc-annotation-pipeline-rachel-dev/assets/rename_cells_homo_sapiens.tsv"
OLD = {"percentiles": f"{UP}/noise_floor_cross_only/percentiles.tsv",
       "sensitivity": f"{UP}/noise_floor_cross_only/sensitivity.tsv",
       "candidates": f"{UP}/noise_floor_cross_only/candidates.tsv"}
TYPES = nfc.TYPES
NBOOT, SEED, MIN_STUDIES, GAIN_MIN = nfc.NBOOT, nfc.SEED, nfc.MIN_STUDIES, nfc.GAIN_MIN
# benchmark subclass label -> subclass_cell_type in the rename table
SUBCLASS = {
    "L2/3-6 IT": "L2/3-6 intratelencephalic projecting glutamatergic neuron",
    "L5 ET": "L5 extratelencephalic projecting glutamatergic cortical neuron",
    "L5/6 NP": "near-projecting glutamatergic cortical neuron",
    "L6 CT": "corticothalamic-projecting glutamatergic cortical neuron",
    "L6b": "L6b glutamatergic cortical neuron",
    "LAMP5": "lamp5 GABAergic cortical interneuron", "VIP": "VIP GABAergic interneuron",
    "SNCG": "sncg GABAergic cortical interneuron", "PAX6": "PAX6 GABAergic cortical interneuron",
    "PVALB": "pvalb GABAergic cortical interneuron", "SST": "sst GABAergic cortical interneuron",
    "Chandelier": "chandelier pvalb GABAergic cortical interneuron",
    "Astrocyte": "astrocyte", "Oligodendrocyte": "oligodendrocyte", "OPC": "oligodendrocyte precursor cell",
    "Endothelial": "endothelial cell", "Pericyte": "pericyte", "SMC": "smooth muscle cell",
    "VLMC": "vascular leptomeningeal cell", "Erythroid": "erythroid lineage cell",
    "Microglia": "microglial cell", "Macrophage": "macrophage", "Myeloid": "myeloid cell", "B Cell": "B cell",
    "T Cell": "T cell"}
# family_cell_type -> family label in manuscript_palette.tsv
FAMPAL = {"glutamatergic neuron": "Glutamatergic", "GABAergic interneuron": "GABAergic",
          "brain vascular cell": "Vascular", "immune": "Immune", "astrocyte": "Astrocyte",
          "oligodendrocyte": "Oligodendrocyte", "oligodendrocyte precursor cell": "OPC",
          "microglial cell": "Microglia"}
FAMSHORT = {"glutamatergic neuron": "Glutamatergic", "GABAergic interneuron": "GABAergic",
            "brain vascular cell": "Vascular", "immune": "Immune"}
ASK = [("L2/3-6 IT", "L6b"), ("Microglia", "T Cell")]
CHOSEN = ("Pericyte", "VLMC")  # Rachel's decision, 2026-12-10 (fig_v4): the only merge applied
SHORT = nfc.SHORT
# cell-type colours for panel B, as fig_v4: class level of the palette, fallback colours (Paul Tol) otherwise
FALLBACK = {"L5 ET": fs.color("deep layer non-IT", "class"), "L6 CT": "#EE7733", "L6b": "#33BBEE",
            "L5/6 NP": "#009988", "Endothelial": fs.color("Vascular", "class"), "Pericyte": "#EE3377",
            "VLMC": "#0077BB", "SMC": "#CCBB44", "Erythroid": "#BBBBBB", "T Cell": fs.color("Immune", "class"),
            "B Cell": "#AA3377", "Myeloid": "#66CCEE"}
FLOOR, LINE, HILITE = "#9E9E9E", "#333333", "#FFF1C2"


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def short(t):
    return SHORT.get(t, t)


def families():
    rn = pd.read_csv(RENAME, sep="\t")
    fam = rn.drop_duplicates("subclass_cell_type").set_index("subclass_cell_type")
    assert set(SUBCLASS) == set(TYPES)
    out = {}
    for t, sc in SUBCLASS.items():
        assert sc in fam.index, f"{sc} not in rename table"
        f = rn[rn.subclass_cell_type == sc].family_cell_type.unique()
        assert len(f) == 1, (t, f)
        out[t] = (sc, fam.loc[sc, "class_cell_type"], f[0])
    return out


def pctl(v, bv, p):
    lo, hi = np.percentile(np.nanpercentile(bv, p, axis=1), [2.5, 97.5])
    return float(np.percentile(v, p)), lo, hi


def main():
    started = dt.datetime.now().astimezone().isoformat(timespec="seconds")
    FAM = families()
    c = pd.read_csv(COUNTS, sep="\t", dtype={"n": int})
    c = c[c.reference == nfc.DEPLOYED]
    arrs = nfc.rate_arrays(c)
    studies = list(arrs)
    sm, M = nfc.summarise(arrs)
    S = nfc.pair_stat(M)
    Sst = np.fmax(sm, np.transpose(sm, (0, 2, 1)))
    ix = nfc.ix
    upairs = list(it.combinations(TYPES, 2))
    f1 = nfc.f1_per_group(c, [(t,) for t in TYPES] + upairs)
    cache = pd.read_csv(F1_CACHE, sep="\t")
    cache = cache[cache.setting == "deployed"].set_index("group").f1
    max_dev = max(abs(f1[g] - v) for g, v in cache.items() if g in f1)
    assert max_dev < 1e-3

    rng = np.random.default_rng(SEED)  # same seed and draw order as noise_floor_cross_only.py
    boot = np.empty((NBOOT, len(TYPES), len(TYPES)))
    for b in range(NBOOT):
        idx = {s: rng.integers(0, arr.shape[0], arr.shape[0]) for s, arr in arrs.items()}
        boot[b] = nfc.pair_stat(nfc.summarise(arrs, idx)[1])

    rows = []
    for a, b in upairs:
        i, j = ix(a, b)
        per = Sst[:, i, j]
        n_st = int(np.sum(~np.isnan(per)))
        fa, fb, fm = f1[a], f1[b], f1[f"{a} + {b}"]
        rows.append(dict(A=a, B=b, family_A=FAM[a][2], family_B=FAM[b][2], class_A=FAM[a][1], class_B=FAM[b][1],
                         subclass_A=FAM[a][0], subclass_B=FAM[b][0],
                         kind="candidate (same family)" if FAM[a][2] == FAM[b][2] else "assumed distinct",
                         A_to_B=M[i, j], B_to_A=M[j, i], s=S[i, j],
                         ci_lo=np.nanpercentile(boot[:, i, j], 2.5), ci_hi=np.nanpercentile(boot[:, i, j], 97.5),
                         studies_with_data=n_st, studies_nonzero=int(np.nansum(per > 0)),
                         max_study=np.nanmax(per) if n_st else np.nan,
                         f1_A=fa, f1_B=fb, f1_merged=fm, f1_gain=fm - np.nanmax([fa, fb])))
    pt = pd.DataFrame(rows)
    pt = pt[pt.studies_with_data >= MIN_STUDIES].copy()
    pt["assumed_distinct"] = pt.kind == "assumed distinct"
    ad = pt[pt.assumed_distinct]
    bs = np.array([boot[:, i, j] for i, j in (ix(a, b) for a, b in zip(ad.A, ad.B))]).T  # NBOOT x pairs

    # floor: p99 (and p95) with and without pairs whose confusion rests on one study
    one = (ad.studies_nonzero == 1).values
    prow = []
    for name, m in (("all assumed distinct", np.ones(len(ad), bool)),
                    ("without one-study pairs", ~one)):
        for p in (95, 99):
            v, lo, hi = pctl(ad.s.values[m], bs[:, m], p)
            prow.append(dict(floor_set=name, n_pairs=int(m.sum()), statistic=f"p{p}", value=v, boot_lo=lo,
                             boot_hi=hi))
    ptab = pd.DataFrame(prow)
    X = ptab[ptab.floor_set == "all assumed distinct"].set_index("statistic").value.to_dict()
    X99 = X["p99"]

    top5 = ad.nlargest(5, "s")[["A", "B", "family_A", "family_B", "A_to_B", "B_to_A", "s", "ci_lo", "ci_hi"]]
    top5 = pd.concat([top5.reset_index(drop=True),
                      pd.DataFrame([nfc.pair_cells(c, studies, Sst, a, b) for a, b in zip(top5.A, top5.B)])], axis=1)
    top5["above_floor"] = top5.s > X99

    cand = pt[~pt.assumed_distinct].copy()
    cand["studies_above_floor"] = [int(np.nansum(Sst[:, i, j] > X99)) for i, j in
                                   (ix(a, b) for a, b in zip(cand.A, cand.B))]
    cand["above_floor_2plus"] = (cand.s > X99) & (cand.studies_above_floor >= MIN_STUDIES)
    cand["f1_gain_below_0.02"] = cand.f1_gain < GAIN_MIN
    cand["same_class"] = cand.class_A.fillna("") == cand.class_B.fillna("")
    cand = cand.sort_values("s", ascending=False)

    # DE types (count as in noise_floor_cross_only.py)
    de = pd.read_csv(DE, sep="\t")
    lab = dict(zip(de.benchmark_type, de.pipeline_label_v220))

    def n_de(gs):
        m = {l: l for l in de.pipeline_label_v220}
        for g in gs:
            ls = [lab[t] for t in g if t in lab]
            for l in ls:
                m[l] = ls[0]
        return len(set(m[l] for l in de.pipeline_label_v220))

    passed = cand[cand.above_floor_2plus]
    groups = nfc.components(list(zip(passed.A, passed.B)))
    gf = nfc.f1_per_group(c, groups)
    rule = passed[["A", "B", "family_A", "s", "ci_lo", "ci_hi", "studies_above_floor", "f1_A", "f1_B", "f1_merged",
                   "f1_gain", "f1_gain_below_0.02"]].copy()
    summ = pd.DataFrame([dict(rule="today (subclassvasc)", n_de_types=n_de([nfc.TODAY]),
                              groups=" + ".join(nfc.TODAY)),
                         dict(rule="no merge", n_de_types=n_de([]), groups="none"),
                         dict(rule=f"family floor p99 {X99:.4f}, >= 2 studies", n_de_types=n_de(groups),
                              groups="; ".join(" + ".join(g) for g in groups),
                              f1_merged="; ".join(f"{gf[' + '.join(g)]:.3f}" for g in groups))])

    # IT-L6b and Microglia-T cell: which set, and the floor without them
    ask = []
    for a, b in ASK:
        r = pt[(pt.A == a) & (pt.B == b)]
        if r.empty:
            ask.append(dict(A=a, B=b, set="not tested (< 2 studies with data)"))
            continue
        r = r.iloc[0]
        d = dict(A=a, B=b, family_A=r.family_A, family_B=r.family_B, set=r.kind, s=r.s, ci_lo=r.ci_lo,
                 ci_hi=r.ci_hi, studies_nonzero=r.studies_nonzero)
        if r.assumed_distinct:
            m = ~((ad.A == a) & (ad.B == b)).values
            d["floor_p99_without_pair"] = float(np.percentile(ad.s.values[m], 99))
            d["rank_in_floor_set"] = int((ad.s > r.s).sum()) + 1
        else:
            d["studies_above_floor"] = int(cand[(cand.A == a) & (cand.B == b)].studies_above_floor.item())
        ask.append(d)
    ask = pd.DataFrame(ask)

    # delta vs the lineage run
    old = pd.read_csv(OLD["percentiles"], sep="\t").query("floor_set == 'all 240'").set_index("statistic").value
    oldsens = pd.read_csv(OLD["sensitivity"], sep="\t").set_index("rule")
    delta = pd.DataFrame([dict(quantity="n assumed-distinct pairs", lineage=240, family=len(ad)),
                          dict(quantity="n candidate pairs", lineage=int((pd.read_csv(OLD["candidates"], sep="\t")
                                                                          .shape[0])), family=len(cand)),
                          dict(quantity="floor p99", lineage=old["p99"], family=X99),
                          dict(quantity="floor p95", lineage=old["p95"], family=X["p95"]),
                          dict(quantity="DE types (p99, >= 2 studies)",
                               lineage=int(oldsens.loc["s > p99 and >= 2 studies exceed it", "n_de_types"]),
                               family=n_de(groups))])

    famtab = pd.DataFrame([dict(benchmark_type=t, subclass_cell_type=v[0], class_cell_type=v[1],
                                family_cell_type=v[2]) for t, v in FAM.items()])
    outs = {"type_family.tsv": famtab, "assumed_distinct_pairs.tsv": ad.drop(columns=["assumed_distinct"]),
            "floor.tsv": ptab, "top5_assumed_distinct.tsv": top5, "candidates.tsv": cand,
            "rule_pairs.tsv": rule, "de_types.tsv": summ, "it_l6b_micro_tcell.tsv": ask, "delta_vs_lineage.tsv": delta,
            "pairs_all.tsv": pt}
    for k, v in outs.items():
        v.round(4).to_csv(f"{HERE}/{k}", sep="\t", index=False)

    png, cap = figure(ad, top5, cand, X99, ptab, groups, n_de(groups))
    files = [f"{HERE}/{k}" for k in outs] + [png, cap]
    json.dump({"script": os.path.abspath(__file__), "script_sha256": sha(os.path.abspath(__file__)),
               "reused_code": {nfc.__file__: sha(nfc.__file__)},
               "data_version": "census 2024-07-01; human; scvi_rf; ref_500; cutoff 0; deployed whole_cortex; "
                               "relabel_2026-11-20 scoring; psychENCODE v2.2.0 DE labels; families from rename table",
               "inputs_sha256": {p: sha(p) for p in (COUNTS, F1_CACHE, DE, RENAME, fs.PALETTE_TSV, *OLD.values())},
               "outputs_sha256": {p: sha(p) for p in files},
               "n_boot": NBOOT, "seed": SEED, "f1_check_max_abs_diff": max_dev,
               "started": started, "finished": dt.datetime.now().astimezone().isoformat(timespec="seconds")},
              open(f"{HERE}/manifest.json", "w"), indent=1)
    pd.set_option("display.width", 250, "display.max_columns", 30, "display.max_colwidth", 120)
    print(famtab, ptab, top5.drop(columns="per_study_s"),
          cand[["A", "B", "family_A", "s", "ci_lo", "ci_hi", "studies_above_floor", "f1_A", "f1_B", "f1_merged",
                "f1_gain"]], summ, ask, delta, sep="\n\n")


def figure(ad, top5, cand, X99, ptab, groups, nde):
    out, capf = f"{HERE}/fig_noise_floor_family.png", f"{HERE}/fig_noise_floor_family.md"
    show = cand[(cand.s >= 0.5 * X99) | cand.above_floor_2plus].sort_values("s").reset_index(drop=True)
    is_chosen = (show.A == CHOSEN[0]) & (show.B == CHOSEN[1])
    kc = int(np.flatnonzero(is_chosen)[0]) if is_chosen.any() else None
    famorder = [f for f in FAMSHORT if f in set(show.family_A)]
    types = []
    for f in famorder:
        for r in show[show.family_A == f].sort_values("s", ascending=False).itertuples():
            for t, v in ((r.A, r.f1_A), (r.B, r.f1_B)):
                if pd.notna(v) and t not in types:
                    types.append(t)
    tcol = {t: (FALLBACK[t], "fallback") if t in FALLBACK else (fs.color(t, "class"), "palette") for t in types}
    for f in famorder:
        cs = [tcol[t][0] for t in types if t in set(show[show.family_A == f][["A", "B"]].values.ravel())]
        assert len(cs) == len(set(cs)), f"repeated colour within {f}"

    fig = plt.figure(figsize=(fs.FULL_W, fs.FULL_W * (0.62 + 0.04 * len(show))))
    gsp = fig.add_gridspec(1, 2, width_ratios=[1.35, 1], left=0.25, right=0.98, bottom=0.25, top=0.96, wspace=0.08)
    ax, bx = fig.add_subplot(gsp[0]), fig.add_subplot(gsp[1])
    if kc is not None:
        for a in (ax, bx):
            a.axhspan(kc - 0.45, kc + 0.45, color=HILITE, zorder=0, lw=0)
    rng = np.random.default_rng(0)
    y0 = -1.8
    v = 100 * ad.s.values
    ax.boxplot([v], positions=[y0], vert=False, widths=0.9, showfliers=False, medianprops=dict(color="black"),
               boxprops=dict(color="#555555"), whiskerprops=dict(color="#555555"), capprops=dict(color="#555555"))
    jit = pd.Series(rng.uniform(-0.35, 0.35, len(v)), index=ad.index)
    ax.scatter(v, y0 + jit.values, s=9, c=FLOOR, alpha=0.7, lw=0, zorder=3)
    # name the floor pairs at or above the noise floor (at most three), as fig_v4: highest below, second above,
    # third below and ending just left of the noise-floor line so no label crosses it
    out_pairs = top5[top5.s >= X99].head(3)
    place = [("left", "top", -0.55, None), ("left", "bottom", 0.5, None), ("right", "top", -0.55, 100 * X99)]
    for (ha, va, dy, xl), r in zip(place, out_pairs.itertuples()):
        i = ad.index[(ad.A == r.A) & (ad.B == r.B)].item()
        ax.scatter(100 * r.s, y0 + jit[i], s=14, c="black", lw=0, zorder=4)
        ax.annotate(f"{short(r.A)}–{short(r.B)}", (100 * r.s if xl is None else xl, y0 + dy),
                    xytext=(-4 if xl is not None else -2, 0), textcoords="offset points", ha=ha, va=va, zorder=5)
    for k, r in enumerate(show.itertuples()):
        col = fs.color(FAMPAL[r.family_A], "family")
        ax.plot([100 * r.ci_lo, 100 * r.ci_hi], [k, k], color=col, lw=1.6)
        ax.scatter(100 * r.s, k, s=30, color=col, zorder=4, marker="o" if r.above_floor_2plus else "D",
                   edgecolor="white", lw=0.4)
    ax.axvline(100 * X99, color=LINE, lw=1.2, ls="--", zorder=1)
    ax.annotate(f"Noise floor {100 * X99:.1f}%", (100 * X99, len(show) - 0.3), xytext=(-3, 0),
                textcoords="offset points", color=LINE, va="bottom", ha="right")
    ax.set_xscale("symlog", linthresh=1)
    ax.set_xlim(-0.2, 100)
    ax.set_xticks([0, 1, 3, 10, 30, 100], ["0", "1", "3", "10", "30", "100"])
    ax.set_yticks(list(range(len(show))) + [y0], [f"{short(r.A)} – {short(r.B)}" for r in show.itertuples()]
                  + [f"Pairs that should\nbe distinct ({len(ad)})"])
    if kc is not None:
        ax.get_yticklabels()[kc].set_fontweight("bold")
    ax.set_ylim(y0 - 1.6, len(show) + 1.2)
    ax.set_xlabel("Confusion, max of both directions (%)")

    for k, r in enumerate(show.itertuples()):
        f_ = [(t, f) for t, f in ((r.A, r.f1_A), (r.B, r.f1_B)) if pd.notna(f)]
        bx.plot([f for _, f in f_] + [r.f1_merged], [k] * (len(f_) + 1), color="#BDBDBD", lw=1, zorder=1)
        for t, f in f_:
            bx.scatter(f, k, s=26, facecolor=tcol[t][0], edgecolor="#333333", lw=0.6, zorder=2)
        bx.scatter(r.f1_merged, k, s=40, color="black", marker="|", zorder=3, lw=2)
    bx.set_ylim(ax.get_ylim())
    bx.set_yticks([])
    bx.spines["left"].set_visible(False)
    lo = min(0.4, np.floor(10 * np.nanmin(show[["f1_A", "f1_B", "f1_merged"]].values)) / 10)
    bx.set_xlim(lo - 0.05, 1.02)
    bx.set_xlabel("Deployed F1")

    h = [Line2D([], [], color=fs.color(FAMPAL[f], "family"), marker="o", ls="-", lw=1.6, ms=5) for f in famorder]
    labs = [FAMSHORT[f] + " family" for f in famorder]
    h += [Line2D([], [], color=FLOOR, marker="o", ls="", ms=4),
          Line2D([], [], color="#555555", marker="o", ls="", ms=5),
          Line2D([], [], color="#555555", marker="D", ls="", ms=5),
          Line2D([], [], color="black", marker="|", ls="", ms=8, mew=2)]
    labs += ["Pair that should be distinct", "Above the noise floor in 2 or more studies",
             "Above the noise floor in fewer than 2 studies", "F1 if merged"]
    H = fig.get_size_inches()[1]
    fig.legend(h, labs, loc="lower center", ncol=2, bbox_to_anchor=(0.5, 0.95 / H + 0.01), handletextpad=0.4,
               columnspacing=1.0)
    ht = [Line2D([], [], marker="o", ls="", ms=5.5, mfc=tcol[t][0], mec="#333333", mew=0.6) for t in types]
    fig.legend(ht, [short(t) for t in types], loc="lower center", ncol=6, bbox_to_anchor=(0.5, 0.0),
               handletextpad=0.2, columnspacing=0.8, title="F1 of each type (B), coloured by cell type")
    fs.letter(fig, 0.05, H - 0.05, "A")
    fs.letter(fig, fs.FULL_W * (0.25 + 0.73 * 1.35 / 2.35 + 0.01), H - 0.05, "B")
    fs.save(fig, out, qa_json=f"{HERE}/fig_noise_floor_family_qa.json")

    p = ptab.set_index(["floor_set", "statistic"]).value
    words = "zero one two three four five six seven eight nine ten".split()
    npass = int(show.above_floor_2plus.sum())
    outs = ", ".join(f"{short(r.A)}–{short(r.B)}" for r in out_pairs.itertuples())
    cap = f"""# fig_noise_floor_family.png

![](fig_noise_floor_family.png)

**What it is.** Panel A shows the confusion between the two types of each candidate pair (types that share a family_cell_type in the pipeline rename table; larger of the two directions, averaged per sample, then per study, then across studies; line: 95% bootstrap interval over samples; colour: family) above the {len(ad)} pairs of types from different families, which should be distinct (grey). Panel B shows deployed F1 for each type (dots coloured by cell type) and if merged (black bar). Deployed whole-cortex reference only.

**How to read it.** The dashed line is the noise floor ({100 * X99:.1f}%), the 99th percentile of confusion among pairs that should be distinct ({100 * p[('without one-study pairs', 'p99')]:.1f}% without pairs whose confusion comes from one study; p95 {100 * p[('all assumed distinct', 'p95')]:.2f}%). Black named dots are the floor pairs at or above the line ({outs or 'none'}). Circles are pairs above the floor in two or more studies, diamonds in fewer. The x axis of A is linear below 1% and logarithmic above; the shaded bold row is the merge applied so far.

**What it shows.** {words[npass].capitalize() if npass <= 10 else npass} candidate pairs were above the noise floor in two or more studies; pooling them would give {nde} DE types (today 18): {"; ".join(" + ".join(short(t) for t in g) for g in groups) or "none"}.

Source: `noise_floor_family.py`; tables in this folder. Colours: `benchmark-post-hoc/manuscript_palette.tsv` (family level in A; class level in B, with fallback colours listed in the script for {", ".join(short(t) for t in types if tcol[t][1] == "fallback")}).
"""
    open(capf, "w").write(cap)
    return out, capf


if __name__ == "__main__":
    main()
