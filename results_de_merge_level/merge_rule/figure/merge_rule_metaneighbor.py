#!/usr/bin/env python3
"""MetaNeighbor one-vs-best AUROC, classifier confusion with the runner-up type, and classifier F1 per cell type;
human (top row, A-C) and mouse (bottom row, D-F).
Rachel, 2026-12-11: "can u make a figure"; then "incorporate the f1 into these figures, and confusion as the other
type"; then (via manuscript-server) larger text and markers.

Panel 1: ../metaneighbor_ovb/ovb_types.tsv (written by summarize_ovb.py; MetaNeighbor is not rerun), column
  mean_auroc_vs_top_runnerup; open = queries only, filled = queries plus references. Study-pair dots dropped.
Panel 2: deployed classifier (scVI RF, whole_cortex reference, 500 cells per type, cutoff 0) confusion with the
  runner-up (with-reference runner-up, queries-only one where there is none): share of the type's author cells
  called the runner-up (circle, family colour; the reverse direction was dropped 2026-12-11).
  Rate per sample, mean per study, mean across studies (never pooled). Line: 95% t interval across study means
  (types in >= 3 studies). Human: merge_rule.confusion + merge_rule.study_avg; mouse: merge_rule_mouse.rate_arrays
  + summarise.
Panel 3: deployed F1 of the type, merge_rule.f1_table + summarize_f1 (human) and merge_rule_mouse.f1_per_group
  (mouse). Rows without author cells in the benchmark (coarse * labels, types absent from the queries) are blank.
Counts: ../counts_scvi_rf_500.tsv.gz and ../../merge_rule_mouse/counts_mouse_scvi_rf_500.tsv.gz, reference ==
  whole_cortex. No prediction files are read.
Writes merge_rule_metaneighbor.png, .md and _manifest.json beside this script (overwritten on each run).
Rachel, 2026-12-11 tidy: padded x axes so no marker sits on a spine, triangles removed, "one study" names the
  study holding the label (read from the header of the with-reference one-vs-best AUROC csv).
Rachel, 2026-12-11 (mn_harmonize_refs): with-reference AUROCs now use reference cells mapped to our taxonomy;
  rows are restricted to taxonomy labels (label column of metaneighbor-analysis ref_label_map_<organism>.tsv, one
  per rename-table subclass_cell_type), so coarse author labels and unmapped reference labels (Meis2) are gone;
  mouse CT and NP are shown under the human names L6 CT and L5/6 NP (same subclass_cell_type). Panel 3 adds a
  black tick at the F1 of the type merged with its runner-up (merge_rule.f1_table + summarize_f1, deployed;
  mouse merge_rule_mouse.f1_per_group), blank when either type has no author cells.
Run: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python -I merge_rule_metaneighbor.py
"""
import datetime as dt
import hashlib
import importlib.util
import json
import os
import sys
import warnings

import numpy as np
import pandas as pd
from scipy import stats

FIG = os.path.dirname(os.path.abspath(__file__))
MR = os.path.dirname(FIG)
ROOT = os.path.dirname(os.path.dirname(MR))
MRM = os.path.join(ROOT, "results_de_merge_level/merge_rule_mouse")
sys.path.insert(0, ROOT)
import figstyle as fs  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import matplotlib.transforms as mtransforms  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


mr = load("merge_rule", os.path.join(MR, "merge_rule.py"))
mrm = load("merge_rule_mouse", os.path.join(MRM, "merge_rule_mouse.py"))

OVB = os.path.join(MR, "metaneighbor_ovb")
TYPES, EVENTS = f"{OVB}/ovb_types.tsv", f"{OVB}/ovb_events.tsv"
COUNTS = {"human": mr.COUNTS, "mouse": mrm.COUNTS}
DEP = "whole_cortex"
OUT, CAP, MAN = (f"{FIG}/merge_rule_metaneighbor{s}" for s in (".png", ".md", "_manifest.json"))
XLO, XHI = 0.3, 1.0  # data range (asserted)
AX1, AX2, AX3 = (0.25, 1.05), (-0.4, 150), (-0.05, 1.05)  # padded x limits so markers at 0 or 1 clear the spines
AUROC_CSV = ("/space/grp/rschwartz/rschwartz/cell-type-heterogeneity/metaneighbor-analysis/human/main/results/"
             "harmonized_cell_type_with_ref_one_vs_best/output/metaneighbor_aurocs_one_vs_best.csv")
STUDY_SHORT = {"REF_Single-nucleus_transcriptome_data_from_the_dlPFC": "dlPFC reference"}
MNA = "/space/grp/rschwartz/rschwartz/cell-type-heterogeneity/metaneighbor-analysis"
TAXMAP = {"human": f"{MNA}/human/main/meta/ref_label_map_human.tsv", "mouse": f"{MNA}/mouse/meta/ref_label_map_mouse.tsv"}
TAXA = {o: set(pd.read_csv(p, sep="\t").label) for o, p in TAXMAP.items()}
SAME_AS_HUMAN = {"CT": "L6 CT", "NP": "L5/6 NP"}  # mouse benchmark names of the same subclass_cell_type


def disp(label):
    return fs.display(SAME_AS_HUMAN.get(label, label))
FAMPAL = {"glutamatergic neuron": "Glutamatergic", "GABAergic interneuron": "GABAergic",
          "brain vascular cell": "Vascular", "immune": "Immune", "central nervous system macrophage": "CNS macrophage",
          "microglial cell": "Microglia", "astrocyte": "Astrocyte", "oligodendrocyte": "Oligodendrocyte",
          "oligodendrocyte precursor cell": "OPC", "neural stem cell": "Neural stem cell", "neuron": "Neuron"}
FAMFALLBACK = {"Neuron": "#DDDDDD"}  # mouse coarse "Neuron": no family colour in the palette
DARK, LINE = "#333333", "#9E9E9E"
MS = 90  # marker area (pt^2)
T, A, L = 12, 14, 16  # text, axis titles and family names, panel letters (pt at the saved size, Rachel 2026-12-11)
plt.rcParams.update({"font.size": T, "xtick.labelsize": T, "ytick.labelsize": T, "axes.labelsize": A,
                     "legend.fontsize": T})
# layout in inches at the saved size
SC = 1.3
W = 7.25 * SC
PITCH = 0.27
X1, W1 = 1.62 * SC, 1.22 * SC          # panel 1
X2, W2 = 4.27 * SC, 1.35 * SC          # panel 2
X3, W3 = 5.95 * SC, 1.05 * SC          # panel 3


def fcol(f):
    return FAMFALLBACK.get(f) or fs.color(f, "family")


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


def rows_for(types, org):
    t = types[(types.organism == org) & types.type.isin(TAXA[org])]  # taxonomy labels only
    q = t[t.variant == org].set_index("type")
    r = t[t.variant == f"{org}_with_ref"].set_index("type")
    out = []
    for a in sorted(set(q.index) | set(r.index)):
        fam = (r.family if a in r.index else q.family)[a]
        coarse = bool((r.coarse if a in r.index else q.coarse)[a])
        out.append(dict(type=a, family=fam, pal=FAMPAL[fam], coarse=coarse,
                        q=q.mean_auroc_vs_top_runnerup.get(a, np.nan), r=r.mean_auroc_vs_top_runnerup.get(a, np.nan),
                        ru_q=q.top_runnerup.get(a, np.nan), ru_r=r.top_runnerup.get(a, np.nan)))
    d = pd.DataFrame(out)
    famorder = [f for f in FAMPAL.values() if f in set(d.pal)]
    d["fo"] = d.pal.map({f: i for i, f in enumerate(famorder)})
    d["rs"] = d.r.fillna(d.q).fillna(9)  # untested rows last in their family
    d = d.sort_values(["fo", "rs", "type"]).reset_index(drop=True)
    d["y"] = np.arange(len(d))[::-1].astype(float)  # first row on top
    d["ru"] = d.ru_r.fillna(d.ru_q)  # runner-up used in panels 1-2
    return d, famorder


def single_study(types):
    """type -> study for the untestable one-study types, read from the AUROC csv header only."""
    one = set(types[types.note.fillna("").str.startswith("one study")].type)
    with open(AUROC_CSV) as f:
        cols = [c.strip().strip('"') for c in f.readline().rstrip("\n").split(",")]
    out = {}
    for c in cols:
        if "|" in c:
            st, t = c.rsplit("|", 1)
            if t in one:
                out.setdefault(t, set()).add(st)
    assert all(len(v) == 1 for v in out.values()), out
    return {t: v.pop() for t, v in out.items()}


def ci(v):
    v = np.asarray([x for x in v if np.isfinite(x)])
    if len(v) < 3:
        return np.nan, np.nan
    h = stats.t.ppf(0.975, len(v) - 1) * v.std(ddof=1) / np.sqrt(len(v))
    return max(0.0, v.mean() - h), min(1.0, v.mean() + h)


def classifier_human(d):
    c = pd.read_csv(COUNTS["human"], sep="\t", dtype={"n": int})
    c = c[c.reference == DEP]
    mr.LINEAGE = {"all": list(mr.TYPES)}  # every ordered pair, not only siblings (runner-ups cross lineages)
    r = mr.confusion(c, set(), None)
    s, st = mr.study_avg(r, "rate", ["A", "B"])
    rate = s.set_index(["A", "B"]).rate
    per = st.groupby(["A", "B"]).rate.apply(list)
    f1 = mr.summarize_f1(mr.f1_table(c, set(), [(t,) for t in mr.TYPES]))
    f1 = f1[f1.setting == "deployed"].set_index("group").f1
    # match the cached tables of the other merge_rule figures
    cp = pd.read_csv(f"{MR}/confusion_pairs.tsv", sep="\t").query("setting == 'deployed'").set_index(["A", "B"]).rate
    common = cp.index.intersection(rate.index)
    assert np.allclose(cp[common], rate[common].round(4), atol=1e-4), "confusion differs from confusion_pairs.tsv"
    fg = pd.read_csv(f"{MR}/f1_groups.tsv", sep="\t").query("setting == 'deployed'").set_index("group").f1
    assert np.allclose(fg[f1.index.intersection(fg.index)], f1[f1.index.intersection(fg.index)].round(4), atol=1e-4)
    assert round(f1["Pericyte"], 2) == 0.47 and round(f1["VLMC"], 2) == 0.92
    assert abs(rate[("Pericyte", "VLMC")] - 0.533) < 0.005
    authors = set(c.loc[c.n > 0, "author_subclass"])

    def merged(a, b):
        if not {a, b} <= authors:
            return np.nan
        m = mr.summarize_f1(mr.f1_table(c, set(), [(a, b)]))
        return float(m.loc[m.setting == "deployed", "f1"].iloc[0])
    assert round(merged("Pericyte", "VLMC"), 2) == 0.98, merged("Pericyte", "VLMC")
    return {k: v for k, v in rate.items()}, {k: list(v) for k, v in per.items()}, f1.to_dict(), set(mr.TYPES), merged


def classifier_mouse(d):
    c = pd.read_csv(COUNTS["mouse"], sep="\t", dtype={"n": int})
    c = c[c.reference == DEP]
    arrs = mrm.rate_arrays(c)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        sm, M = mrm.summarise(arrs)
    T = mrm.TYPES
    rate = {(a, b): M[i, j] for i, a in enumerate(T) for j, b in enumerate(T) if np.isfinite(M[i, j])}
    per = {(a, b): list(sm[:, i, j][np.isfinite(sm[:, i, j])]) for (a, b) in rate
           for i, j in [(T.index(a), T.index(b))]}
    f1 = {k: v for k, v in mrm.f1_per_group(c, [(t,) for t in T]).items() if np.isfinite(v)}
    authors = set(c.loc[c.n > 0, "author_subclass"])

    def merged(a, b):
        return mrm.f1_per_group(c, [(a, b)])[f"{a} + {b}"] if {a, b} <= authors else np.nan
    return rate, per, f1, set(T), merged


def add_classifier(d, rate, per, f1, known, merged):
    fw, rv, lo, hi, ns, fv, mv = [], [], [], [], [], [], []
    for r in d.itertuples():
        ok = not r.coarse and r.type in known
        k, kr = (r.type, r.ru), (r.ru, r.type)
        x = rate.get(k, np.nan) if ok and r.ru in known else np.nan
        fw.append(x)
        rv.append(rate.get(kr, np.nan) if ok and r.ru in known else np.nan)
        a, b = ci(per.get(k, [])) if np.isfinite(x) else (np.nan, np.nan)
        lo.append(a), hi.append(b), ns.append(len(per.get(k, [])) if np.isfinite(x) else 0)
        fv.append(f1.get(r.type, np.nan) if ok else np.nan)
        mv.append(merged(r.type, r.ru) if ok and r.ru in known else np.nan)
    return d.assign(conf=fw, conf_rev=rv, conf_lo=lo, conf_hi=hi, conf_studies=ns, f1=fv, f1_merged=mv)


def sidebar(fig, ax, d, famorder):
    fig.canvas.draw()
    rend = fig.canvas.get_renderer()
    x_tick = min(t.get_window_extent(rend).x0 for t in ax.get_yticklabels())
    inv = ax.transAxes.inverted()
    xs1 = inv.transform((x_tick - 0.04 * fig.dpi, 0))[0]
    xs0 = inv.transform((x_tick - 0.12 * fig.dpi, 0))[0]
    tr = mtransforms.blended_transform_factory(ax.transAxes, ax.transData)
    for f in famorder:
        ys = d.y[d.pal == f]
        ax.add_patch(Rectangle((xs0, ys.min() - 0.42), xs1 - xs0, ys.max() - ys.min() + 0.84, transform=tr,
                               color=fcol(f), lw=0, clip_on=False))
        if len(ys) >= 4:  # smaller families are not named (caption)
            ax.text(xs0 - 0.012, (ys.min() + ys.max()) / 2, f, transform=tr, ha="right", va="center",
                    rotation=90, color=DARK, fontsize=A)


def draw_row(fig, axs, d, famorder, src):
    a1, a2, a3 = axs
    ylim = (-0.7, len(d) - 0.3)
    tr1 = mtransforms.blended_transform_factory(a1.transAxes, a1.transData)
    # panel 1: MetaNeighbor
    a1.set_xlim(*AX1)
    a1.axvline(0.5, color=DARK, ls="--", lw=0.8, zorder=0)
    for r in d.itertuples():
        if pd.isna(r.q) and pd.isna(r.r):
            lab = f"one study ({STUDY_SHORT[src[r.type]]})" if r.type in src else "one study"
            a1.text(0.28, r.y, lab, color=LINE, va="center", ha="left", fontsize=T, zorder=5,
                    bbox=dict(facecolor="white", edgecolor="none", pad=1))
            continue
        xs = [x for x in (r.q, r.r) if pd.notna(x)]
        a1.plot([min(xs), max(xs)], [r.y, r.y], color=LINE, lw=0.8, zorder=2)
        if pd.notna(r.q):
            a1.scatter(r.q, r.y, s=MS, facecolor="white", edgecolor=DARK, lw=1.0, zorder=3)
        if pd.notna(r.r):
            a1.scatter(r.r, r.y, s=MS, color=DARK, zorder=4)
        a1.text(1.04, r.y, f"vs {disp(r.ru)}", transform=tr1, va="center", ha="left", color="#555555",
                fontsize=T)
    a1.set_xticks([0.3, 0.5, 0.7, 1.0], ["0.3", "0.5", "0.7", "1.0"])
    a1.set_xlabel("MetaNeighbor AUROC\nvs runner-up")
    a1.set_yticks(d.y)
    a1.set_yticklabels([disp(t) for t in d.type])
    a1.tick_params(axis="y", length=0)
    # panel 2: confusion with the runner-up
    a2.set_xscale("symlog", linthresh=1)
    a2.set_xlim(*AX2)
    for r in d.itertuples():
        if pd.isna(r.conf):
            continue
        c = fcol(r.pal)
        if pd.notna(r.conf_lo):
            a2.plot([100 * r.conf_lo, 100 * r.conf_hi], [r.y, r.y], color=c, lw=1.6, zorder=2,
                    solid_capstyle="butt")
        a2.scatter(100 * r.conf, r.y, s=MS, color=c, edgecolor=DARK, lw=0.5, zorder=3, clip_on=False)
    a2.set_xticks([0, 1, 10, 100], ["0", "1", "10", "100"])
    a2.xaxis.set_minor_locator(plt.NullLocator())
    a2.set_xlabel("Called the other\ntype (% of cells)")
    # panel 3: F1
    a3.set_xlim(*AX3)
    for r in d.itertuples():
        if pd.notna(r.f1):
            a3.scatter(r.f1, r.y, s=MS, color=fcol(r.pal), edgecolor=DARK, lw=0.5, zorder=3, clip_on=False)
        if pd.notna(r.f1_merged):
            a3.scatter(r.f1_merged, r.y, s=MS * 1.6, marker="|", color="black", lw=2.2, zorder=4, clip_on=False)
    a3.set_xticks([0, 0.5, 1.0], ["0", "0.5", "1"])
    a3.set_xlabel("Deployed F1")
    for a in (a2, a3):
        a.set_yticks(d.y)
        a.set_yticklabels([])
        a.tick_params(axis="y", length=0)
        a.grid(axis="y", color="#EEEEEE", lw=0.6, zorder=0)
        a.set_axisbelow(True)
    for a in axs:
        a.set_ylim(*ylim)
    sidebar(fig, a1, d, famorder)


def main():
    started = dt.datetime.now().astimezone().isoformat(timespec="seconds")
    types = pd.read_csv(TYPES, sep="\t")
    src = single_study(types[types.organism == "human"])
    data = {o: rows_for(types, o) for o in ("human", "mouse")}
    cls = {"human": classifier_human, "mouse": classifier_mouse}
    cls_merged = {}
    for o in data:
        d, fo = data[o]
        res = cls[o](d)
        cls_merged[o] = res[-1]
        data[o] = (add_classifier(d, *res), fo)
        assert d[["q", "r"]].stack().between(XLO, XHI).all(), f"{o}: mean outside x range"

    top, gap, bottom_axis, legend_h = 0.6, 0.7, 0.95, 0.85
    hts = {o: PITCH * (len(d) + 0.4) for o, (d, _) in data.items()}
    H = top + hts["human"] + bottom_axis + gap + hts["mouse"] + bottom_axis + legend_h
    fig = plt.figure(figsize=(W, H))
    y_top = H - top
    letters = iter("ABCDEF")
    for o in ("human", "mouse"):
        d, fo = data[o]
        h = hts[o]
        y0 = y_top - h
        axs = [fig.add_axes([x / W, y0 / H, w / W, h / H]) for x, w in ((X1, W1), (X2, W2), (X3, W3))]
        draw_row(fig, axs, d, fo, src if o == "human" else {})
        yl = (y_top + 0.5) / H
        fig.text(0.02 / W, yl, o.capitalize(), fontsize=A, va="top", fontweight="bold")
        for x in (X1, X2, X3):
            fig.text((x - 0.3) / W, yl, next(letters), fontsize=L, fontweight="bold", va="top")
        axs[0].text(0.5, len(d) - 0.3, "chance", ha="center", va="bottom", color=DARK, fontsize=T,
                    transform=mtransforms.blended_transform_factory(axs[0].transData, axs[0].transData))
        y_top = y0 - bottom_axis - gap
    hd = [Line2D([], [], marker="o", ls="", ms=9.5, mfc="white", mec=DARK, mew=1.0),
          Line2D([], [], marker="o", ls="", ms=9.5, color=DARK),
          Line2D([], [], marker="o", ls="-", lw=1.6, ms=9.5, color="#8A8A8A", mec=DARK, mew=0.5),
          Line2D([], [], marker="|", ls="", ms=12, mew=2.2, color="black")]
    fig.legend(hd, ["AUROC, queries only (A, D)", "AUROC, queries and references (A, D)",
                    "Type's cells called runner-up, 95% CI (B, E)", "F1 if merged with runner-up (C, F)"],
               loc="lower center", ncol=2, frameon=False, fontsize=T, bbox_to_anchor=(0.5, 0.0), handletextpad=0.4,
               columnspacing=1.0)
    qa = fs.save(fig, OUT, dpi=300)

    # caption numbers
    hs, mm = data["human"][0], data["mouse"][0]
    big = lambda d: d.dropna(subset=["conf"]).sort_values("conf", ascending=False)  # noqa: E731
    hb, mb = big(hs), big(mm)
    p = lambda r: f"{disp(r.type)} called {disp(r.ru)} {100 * r.conf:.0f}%"  # noqa: E731
    ff = lambda d: d.dropna(subset=["f1"])  # noqa: E731
    lo = lambda d: ff(d).loc[ff(d).f1.idxmin()]  # noqa: E731
    one = list(hs[hs.q.isna() & hs.r.isna()].type) + list(mm[mm.q.isna() & mm.r.isna()].type)
    assert set(one) == set(src), (one, src)
    stud = sorted(set(src.values()))
    assert len(stud) == 1, stud
    stud_name = stud[0].removeprefix("REF_").replace("_", " ")
    mpv = cls_merged["human"]("Pericyte", "VLMC")
    cap = f"""# MetaNeighbor AUROC, classifier confusion and F1 per cell type

![](merge_rule_metaneighbor.png)

The figure shows, for each harmonized cell type in human (A-C, {len(hs)} types) and mouse (D-F, {len(mm)} types), the mean MetaNeighborUS one-vs-best AUROC against the type it was most often confused with (runner-up, named at right of A and D; with references, or queries only where no with-reference runner-up exists), the share of the type's author cells that the deployed classifier (scVI RF, whole-cortex reference, 500 cells per type, cutoff 0) called that runner-up, and the type's deployed F1, with rows grouped by family_cell_type (sidebar; families of fewer than four rows are not named) and sorted by the AUROC with references within each family. In A and D, open circles use queries only, filled circles add Census references and 0.5 (dashed) means the two types could not be told apart ("one study ({STUDY_SHORT[stud[0]]})": {', '.join(one[:-1])} and {one[-1]} occur only in the reference "{stud_name}", so they are untestable); in B and E, circles (family colour) give the share of the type's cells called the runner-up (each rate per sample, then mean per study, then mean across studies; line: 95% t interval across study means for types in at least three studies; symmetric log axis); in C and F, the black tick gives the F1 of the type merged with its runner-up into one label (same per-sample, per-study averaging; samples with author cells of either type), blank when either type has no author cells; rows with no author cells in the benchmark, or whose runner-up is a coarse author label (mouse Neural progenitor vs Neuron), are blank in B, C, E and F (reasons per type: `../metaneighbor_ovb/f1_gaps.tsv`). Rows are taxonomy labels only (one per rename-table subclass_cell_type); reference cells were mapped to that taxonomy before MetaNeighbor and unmapped reference cells (mouse Meis2 and L4 RSP-ACA, human SMART-seq "glutamatergic neuron") were dropped; mouse CT and NP appear as L6 CT and L5/6 NP. The largest confusion with the runner-up was {p(hb.iloc[0])}, {p(hb.iloc[1])} and {p(hb.iloc[2])} in human ({len(hb)} types with a value) and {p(mb.iloc[0])} and {p(mb.iloc[1])} in mouse ({len(mb)} types), and the lowest F1 was {lo(hs).f1:.2f} ({disp(lo(hs).type)}) in human and {lo(mm).f1:.2f} ({disp(lo(mm).type)}) in mouse. Merged with VLMC, human Pericyte F1 would be {mpv:.2f}.

Source: `merge_rule_metaneighbor.py`; AUROC from `../metaneighbor_ovb/ovb_types.tsv` (column `mean_auroc_vs_top_runnerup`); confusion and F1 from `../counts_scvi_rf_500.tsv.gz` and `../../merge_rule_mouse/counts_mouse_scvi_rf_500.tsv.gz` (reference whole_cortex) with the functions of `../merge_rule.py` and `../../merge_rule_mouse/merge_rule_mouse.py`; human values match `../confusion_pairs.tsv` and `../f1_groups.tsv` (deployed). Values per row: `merge_rule_metaneighbor_manifest.json`. Colours: `benchmark-post-hoc/manuscript_palette.tsv` (family level; mouse Neuron grey).
"""
    open(CAP, "w").write(cap)
    ins = [TYPES, AUROC_CSV, TAXMAP["human"], TAXMAP["mouse"], COUNTS["human"], COUNTS["mouse"], f"{MR}/confusion_pairs.tsv", f"{MR}/f1_groups.tsv",
           os.path.join(MR, "merge_rule.py"), os.path.join(MRM, "merge_rule_mouse.py"), fs.PALETTE_TSV]
    cols = ["type", "coarse", "pal", "ru", "q", "r", "conf", "conf_lo", "conf_hi", "conf_studies", "conf_rev", "f1",
            "f1_merged"]
    json.dump(dict(started=started, created=dt.datetime.now().astimezone().isoformat(timespec="seconds"),
                   data_version="metaneighbor_ovb rebuilt 2026-12-11 with taxonomy-mapped references (mn_harmonize_refs); "
                                "census 2024-07-01; scvi_rf; ref_500; cutoff 0; deployed whole_cortex",
                   inputs={p: sha(p) for p in ins},
                   inputs_mtime={p: dt.datetime.fromtimestamp(os.path.getmtime(p)).astimezone().isoformat()
                                 for p in ins},
                   outputs={OUT: sha(OUT), CAP: sha(CAP)}, script_sha256=sha(os.path.abspath(__file__)), qa=qa,
                   values={o: json.loads(data[o][0][cols].round(4).to_json(orient="records")) for o in data}),
              open(MAN, "w"), indent=1)
    print(cap)


if __name__ == "__main__":
    main()
