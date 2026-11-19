#!/usr/bin/env python3
"""sc-manuscript Figure S5: hippocampal calls in non-hippocampal mouse tissue (mouse benchmark rerun).

Scope as in Supplementary Note 7: all mouse studies except GSE185454 and GSE247339.1 (hippocampal formation) and
GSE214244.1 (entorhinal cortex, adjacent to the hippocampal formation); 100 reference cells per type; cutoff 0;
author_unlabeled cells dropped.

Rows: study x author cell type, whole_cortex reference (s5_calls.tsv, from s5_calls.py).
A: per-sample percent of cells called a hippocampal subclass, by method (samples with >= 3 cells of the type).
B: hippocampal calls split by predicted subclass (percent of the row's hippocampal calls), one
   column per method.
C: median top probability of hippocampal calls (filled) vs other cells of the row (open), per method (open
   only where the method made no hippocampal call).
The earlier panels (author-group percents over references, QC comparisons, per-sample excitatory percents) are no
longer drawn; their numbers stay in fig_s5_values.tsv (panels "groups", "qc", "samples") because Note 7 quotes them.

Also recomputes, without plotting, the reference-size, cutoff-0.5 and F1 numbers that Note 7 quotes
(leakage_probs.tsv, leakage_vs_f1.tsv; GSE124952 and GSE181021.2).

Text >= 10 pt, axis titles >= 12 pt, panel letters 14 pt; check_layout() checks the rendered figure and
blocks export on failure. Writes fig_s5_leakage.png, fig_s5_values.tsv (every number the text quotes),
fig_s5_layout_qa.json and manifest_fig_s5.json.
"""
import hashlib
import json
import os
import sys
from datetime import datetime, timezone

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.lines as mlines
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats as sst

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
with mpl.rc_context():  # colours only; this script keeps its own rcParams
    from figstyle import PALETTE, PALETTE_TSV
OUT_MS = "/space/grp/rschwartz/rschwartz/sc-manuscript/assets/images/three_classifier/mouse_hippocampal_leakage.png"
EXCLUDE = {"GSE185454", "GSE247339.1", "GSE214244.1"}
SCOPE = "Note 7 as computed (no GSE214244.1)"
WC = "whole_cortex"
CTX = "Cortical glutamatergic"
REFS = {
    "whole_cortex": ("Whole cortex", "o"),
    "Single-cell_RNA-seq_for_all_cortical__hippocampal_regions_10x": ("Isocortex-HPF 10x", "s"),
    "Single-cell_RNA-seq_for_all_cortical__hippocampal_regions_SMART-Seq_v4": ("Isocortex-HPF Smart-seq", "^"),
}
# colours from the shared manuscript palette (benchmark-post-hoc/manuscript_palette.tsv)
METHODS = {"scvi_knn": ("scVI kNN", PALETTE["classifier"]["scVI kNN"]),
           "scvi_rf": ("scVI random forest", PALETTE["classifier"]["scVI RF"]),
           "seurat": ("Seurat", PALETTE["classifier"]["Seurat"])}
SHORT_M = {"scvi_knn": "kNN", "scvi_rf": "RF", "seurat": "Seurat"}
GROUP_A = {"Cortical glutamatergic": "Excitatory", "GABAergic": "Inhibitory", "Neuron": "Neuron (unspecified)",
           "Endothelial": "Vascular", "Vascular": "Vascular", "Astrocyte": "Glia", "OPC": "Glia",
           "Oligodendrocyte": "Glia", "Microglia": "Glia", "Macrophage": "Glia", "Neural stem cell": "Neural stem cell"}
ORDER_A = ["Excitatory", "Inhibitory", "Neuron (unspecified)", "Vascular", "Glia", "Neural stem cell"]
GROUP_B = {"excitatory": "Excitatory", "inhibitory": "Inhibitory", "neuron (unspecified)": "Neuron",
           "non-neuronal": "Non-neuronal"}
METRICS = {"total_counts": "Total counts", "n_genes_by_counts": "Genes", "pct_counts_mito": "Mito %",
           "pct_counts_ribo": "Ribo %", "pct_counts_hb": "Hemoglobin %", "pct_counts_in_top_20_genes": "Top-20 genes %",
           "doublet_score": "Doublet score", "top_prob": "Top probability"}
BOX = {"pct_counts_hb": ("Hemoglobin (%)", "symlog"), "total_counts": ("Total counts", "log"),
       "top_prob": ("Top probability", "linear")}
MIN_CALLS = 10
MIN_SAMPLE_CELLS = 3
# hippocampal subclasses: shades of the hippocampal glutamatergic hue group
HIPPO = {k: PALETTE["subclass"][k] for k in ("CA1-ProS", "CA2-IG-FC", "CA3", "DG", "SUB-ProS")}
EDGE = "0.35"  # thin outline so the lightest shades separate from white
ROW_ORDER = ["Cortical glutamatergic", "GABAergic", "Neuron", "Neural stem cell", "Astrocyte", "OPC",
             "Oligodendrocyte", "Microglia", "Macrophage", "Endothelial", "Vascular"]
ROW_LABEL = {"Cortical glutamatergic": "Excitatory", "GABAergic": "Inhibitory", "Neuron": "Neuron (unspec.)",
             "Oligodendrocyte": "Oligodendro.", "Neural stem cell": "Neural progenitor"}
TXT, AX, LET = 10, 12, 14
MM = 1 / 25.4
mpl.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans", "sans-serif"],
    "font.size": TXT, "axes.labelsize": AX, "xtick.labelsize": TXT, "ytick.labelsize": TXT,
    "legend.fontsize": TXT, "axes.titlesize": TXT, "axes.linewidth": 0.8, "xtick.major.width": 0.8,
    "ytick.major.width": 0.8, "xtick.major.size": 3, "ytick.major.size": 3, "axes.spines.right": False,
    "axes.spines.top": False, "legend.frameon": False,
})


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def check_layout(fig, data_axes):
    """Text sizes (>= 10 pt, axis titles >= 12 pt), text inside the page, no overlapping text."""
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    fb = fig.bbox
    titles = {id(a.xaxis.label) for a in data_axes} | {id(a.yaxis.label) for a in data_axes}
    skip = set()
    for a in fig.axes:
        for axis, (lo, hi) in ((a.xaxis, a.get_xlim()), (a.yaxis, a.get_ylim())):
            lo, hi = min(lo, hi), max(lo, hi)
            for tk in axis.get_major_ticks() + axis.get_minor_ticks():
                if not a.axison or not (lo - 1e-9 <= tk.get_loc() <= hi + 1e-9):
                    skip.update({id(tk.label1), id(tk.label2)})
    fails, texts = [], []
    for t in fig.findobj(mpl.text.Text):
        if id(t) in skip or not t.get_visible() or not t.get_text().strip():
            continue
        floor = AX if id(t) in titles else TXT
        if t.get_fontsize() < floor - 1e-6:
            fails.append(f"text {t.get_text()!r} is {t.get_fontsize()} pt (< {floor})")
        bb = t.get_window_extent(r)
        if bb.x0 < fb.x0 - 1 or bb.x1 > fb.x1 + 1 or bb.y0 < fb.y0 - 1 or bb.y1 > fb.y1 + 1:
            fails.append(f"text {t.get_text()!r} extends beyond the page")
        texts.append((t.get_text(), bb))
    for i in range(len(texts)):
        for j in range(i + 1, len(texts)):
            a_, b_ = texts[i][1], texts[j][1]
            ov = max(0, min(a_.x1, b_.x1) - max(a_.x0, b_.x0)) * max(0, min(a_.y1, b_.y1) - max(a_.y0, b_.y0))
            if ov > 0.05 * min(a_.width * a_.height, b_.width * b_.height):
                fails.append(f"text {texts[i][0]!r} overlaps {texts[j][0]!r}")
    return {"n_text": len(texts), "failures": fails}


def fmt_ratio(v):
    if not np.isfinite(v):
        return ""
    return f"{v:.0f}" if v >= 100 else f"{v:.2f}"


def parse_args():
    import argparse
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ref_size", default="100", help="reference cells per type of the A-C inputs; default 100")
    ap.add_argument("--out_dir", default=HERE,
                    help="folder holding the ref-specific inputs (note7_recheck_*, qc_all_*, s5_calls.tsv) and receiving "
                         "the outputs; default this script's folder. leakage_probs.tsv and leakage_vs_f1.tsv (all "
                         "subsamples) are always read from this script's folder. The sc-manuscript copy is written "
                         "only with the defaults (out_dir = this folder, ref_size 100).")
    return ap.parse_args()


def main():
    args = parse_args()
    OUT = os.path.abspath(args.out_dir)
    os.makedirs(OUT, exist_ok=True)
    write_ms = OUT == HERE and str(args.ref_size) == "100"
    paths = {k: f"{OUT}/{k}" for k in ("note7_recheck_by_label_ref.tsv", "note7_recheck_groups.tsv",
                                       "note7_recheck_summary.tsv", "qc_all_continuous.tsv", "qc_all_flags.tsv",
                                       "qc_all_samples.tsv", "qc_all_cells.tsv", "s5_calls.tsv")}
    paths.update({k: f"{HERE}/{k}" for k in ("leakage_probs.tsv", "leakage_vs_f1.tsv")})
    vals = []

    def val(panel, key, value, **kw):
        vals.append({"panel": panel, "key": key, "value": value, **kw})

    # ---------- A ----------
    br = pd.read_csv(paths["note7_recheck_by_label_ref.tsv"], sep="\t")
    br = br[(br.scope == SCOPE) & ~br.study.isin(EXCLUDE)].copy()
    unmapped = set(br.subclass) - set(GROUP_A)
    assert not unmapped, unmapped
    br["grp"] = br.subclass.map(GROUP_A)
    a = br.groupby(["grp", "method", "reference"])[["n_predictions", "n_hippocampal"]].sum().reset_index()
    a["pct"] = 100 * a.n_hippocampal / a.n_predictions
    ncell = a.groupby("grp").n_predictions.agg(["min", "max"])
    assert (ncell["min"] == ncell["max"]).all(), "unequal denominators across method x reference"
    ncell = ncell["min"]
    # agreement with note7_recheck_groups.tsv (group totals over methods and references)
    gr = pd.read_csv(paths["note7_recheck_groups.tsv"], sep="\t")
    gr = gr[(gr.scope == SCOPE) & (gr.run == "new (full resolution)")].set_index("author_group")
    tot = br.assign(g4=br.subclass.map(lambda s: {"Cortical glutamatergic": "excitatory", "GABAergic": "inhibitory",
                                                  "Neuron": "neuron (unspecified)"}.get(s, "non-neuronal")))
    tot = tot.groupby("g4")[["n_predictions", "n_hippocampal"]].sum()
    assert (tot.n_hippocampal == gr.loc[tot.index, "n_hippocampal"]).all()
    assert (tot.n_predictions == gr.loc[tot.index, "n_predictions"]).all()
    for _, r in a.iterrows():
        val("groups", "pct_hippocampal", r.pct, group=r.grp, method=r.method, reference=REFS[r.reference][0],
            n=r.n_predictions, n_hippocampal=r.n_hippocampal)
    for g in ORDER_A:
        d = a[a.grp == g]
        val("groups", "n_cells", ncell[g], group=g)
        val("groups", "n_hippocampal_all", d.n_hippocampal.sum(), group=g, n=d.n_predictions.sum())
        for m in METHODS:
            dm = d[d.method == m]
            val("groups", "pct_range_over_references", f"{dm.pct.min():.1f}-{dm.pct.max():.1f}", group=g, method=m)
    sm = pd.read_csv(paths["note7_recheck_summary.tsv"], sep="\t")
    sm = sm[(sm.scope == SCOPE) & (sm.run == "new (full resolution)")]
    for _, r in sm.iterrows():
        val("groups", "summary_pct", r.pct_hippocampal, method=r.method, reference=REFS.get(r.reference, (r.reference,))[0],
            n=r.n_predictions, n_hippocampal=r.n_hippocampal)

    # ---------- B ----------
    qc = pd.read_csv(paths["qc_all_continuous.tsv"], sep="\t")
    qc = qc[~qc.study.isin(EXCLUDE)]
    keep = qc[(qc.metric == "total_counts") & (qc.n_hippocampal >= MIN_CALLS)][["study", "group", "method", "n_hippocampal", "n_other"]]
    gorder = list(GROUP_B)
    keep = keep.assign(go=keep.group.map(gorder.index), mo=keep.method.map(list(METHODS).index))
    keep = keep.sort_values(["go", "study", "mo"]).reset_index(drop=True)
    qcb = qc.merge(keep[["study", "group", "method"]], on=["study", "group", "method"])
    rb = qcb.pivot_table(index=["study", "group", "method"], columns="metric", values="rank_biserial", dropna=False)
    ratio = qcb.pivot_table(index=["study", "group", "method"], columns="metric", values="ratio_of_medians", dropna=False)
    idx = list(keep[["study", "group", "method"]].itertuples(index=False, name=None))
    rb = rb.reindex(index=idx, columns=list(METRICS))
    ratio = ratio.reindex(index=idx, columns=list(METRICS))
    fl = pd.read_csv(paths["qc_all_flags.tsv"], sep="\t")
    fl = fl[fl.flag == "non_outlier"].set_index(["study", "group", "method"]).reindex(idx)
    for i, k in enumerate(idx):
        val("qc", "n_hippocampal_cells", keep.loc[i, "n_hippocampal"], study=k[0], group=k[1], method=k[2],
            n_other=keep.loc[i, "n_other"])
        val("qc", "pct_pass_qc_hippocampal", fl.loc[k, "pct_hippocampal"], study=k[0], group=k[1], method=k[2])
        val("qc", "pct_pass_qc_other", fl.loc[k, "pct_other"], study=k[0], group=k[1], method=k[2])
        for mt in METRICS:
            val("qc", f"rank_biserial:{mt}", rb.loc[k, mt], study=k[0], group=k[1], method=k[2])
            val("qc", f"ratio_of_medians:{mt}", ratio.loc[k, mt], study=k[0], group=k[1], method=k[2])

    # ---------- C ----------
    sp = pd.read_csv(paths["qc_all_samples.tsv"], sep="\t")
    sp = sp[(sp.group == "excitatory") & ~sp.study.isin(EXCLUDE)].copy()
    sp["pct"] = 100 * sp.frac_hippocampal
    studies_c = sorted(sp.study.unique())
    for (s, m), d in sp.groupby(["study", "method"]):
        val("samples", "pct_per_sample_range", f"{d.pct.min():.1f}-{d.pct.max():.1f}", study=s, method=m, n=len(d),
            n_samples_zero=int((d.n_hippocampal == 0).sum()), cells_per_sample=f"{d.n.min()}-{d.n.max()}")

    # ---------- text-only numbers (reference size, cutoff 0.5, F1) ----------
    lp = pd.read_csv(paths["leakage_probs.tsv"], sep="\t")
    lp = lp[(lp.truth_family == CTX) & lp.study.isin(["GSE124952", "GSE181021.2"])]
    pooled = lp.groupby(["method", "reference", "subsample_ref", "cutoff"])[["hippocampal", "n"]].sum().reset_index()
    pooled["pct"] = 100 * pooled.hippocampal / pooled.n
    for _, r in pooled.iterrows():
        val("text", "pct_excitatory_hippocampal_pooled", r.pct, method=r.method,
            reference=REFS.get(r.reference, (r.reference,))[0], subsample=r.subsample_ref, cutoff=r.cutoff, n=r.n)
    lf = pd.read_csv(paths["leakage_vs_f1.tsv"], sep="\t")
    lf = lf[(lf.truth_family == CTX) & lf.study.isin(["GSE124952", "GSE181021.2"]) & (lf.cutoff == 0)].dropna(subset=["f1"])
    r_, p_ = sst.pearsonr(lf.leak, lf.f1)
    val("text", "pearson_r_leak_vs_cortical_f1", r_, n=len(lf), p=p_, f1_range=f"{lf.f1.min():.3f}-{lf.f1.max():.3f}")

    # ================= figure =================
    calls = pd.read_csv(paths["s5_calls.tsv"], sep="\t")
    rows = calls.drop_duplicates(["study", "author_subclass"])[["study", "author_subclass"]]
    rows = rows.assign(o=rows.author_subclass.map(lambda s: ROW_ORDER.index(s) if s in ROW_ORDER else len(ROW_ORDER)))
    rows = list(rows.sort_values(["study", "o", "author_subclass"])[["study", "author_subclass"]].itertuples(index=False, name=None))
    nr = len(rows)
    one = calls[calls.method == "seurat"]
    ncells = one.groupby(["study", "author_subclass"]).size()
    pooled = calls.groupby(["study", "author_subclass", "method"]).agg(n=("hippocampal", "size"), h=("hippocampal", "sum"))
    comp = calls[calls.hippocampal].groupby(["study", "author_subclass", "method", "predicted_subclass"]).size()
    ps = calls.groupby(["study", "author_subclass", "method", "sample_id"]).agg(n=("hippocampal", "size"), h=("hippocampal", "sum")).reset_index()
    ps = ps[ps.n >= MIN_SAMPLE_CELLS]
    ps["pct"] = 100 * ps.h / ps.n
    tp = calls.groupby(["study", "author_subclass", "method", "hippocampal"]).top_prob.agg(["median", "size"])
    for s, g in rows:
        for m in METHODS:
            n, h = pooled.loc[(s, g, m)]
            val("A", "pct_hippocampal_pooled", 100 * h / n, study=s, group=g, method=m, n=n, n_hippocampal=h)
            d = ps[(ps.study == s) & (ps.author_subclass == g) & (ps.method == m)]
            if len(d):
                val("A", "pct_per_sample_range", f"{d.pct.min():.1f}-{d.pct.max():.1f}", study=s, group=g, method=m,
                    n_samples=len(d))
            for sub in HIPPO:
                k = comp.get((s, g, m, sub), 0)
                if k:
                    val("B", "pct_called_subclass", 100 * k / n, study=s, group=g, method=m, subclass=sub, n=n, n_called=k)
            for hh in (True, False):
                if (s, g, m, hh) in tp.index:
                    val("C", "median_top_prob", tp.loc[(s, g, m, hh), "median"], study=s, group=g, method=m,
                        called="hippocampal" if hh else "other", n=tp.loc[(s, g, m, hh), "size"])
    pd.DataFrame(vals).to_csv(f"{OUT}/fig_s5_values.tsv", sep="\t", index=False)

    th = 0.27                                   # row height (in)
    top_pad, bot = 1.15, 0.85
    W, H = 183 * MM, (nr * th + top_pad + bot)
    fig = plt.figure(figsize=(W, H))
    fx, fy = (lambda v: v / W), (lambda v: v / H)
    yb, bh = bot, nr * th
    xa, wa = 2.1, 1.35
    xb, wb, gb = xa + wa + 0.3, 0.55, 0.18
    xc = xb + 3 * wb + 2 * gb + 0.3
    wc = W - xc - 0.1
    seps = [i for i in range(1, nr) if rows[i][0] != rows[i - 1][0]]

    def frame(ax):
        ax.set_ylim(nr - 0.5, -0.5)
        ax.set_yticks([])
        ax.spines["left"].set_visible(False)
        for i in range(nr):
            if i % 2 == 0:
                ax.axhspan(i - 0.5, i + 0.5, color="0.95", lw=0, zorder=0)
        for i in seps:
            ax.axhline(i - 0.5, color="0.1", lw=1.0)

    # ---- row labels ----
    lab_y = lambda i: yb + bh - (i + 0.5) * th
    starts = [0] + seps + [nr]
    for a_, b_ in zip(starts[:-1], starts[1:]):
        yy = yb + bh - (a_ + b_) / 2 * th
        fig.text(fx(0.05), fy(yy), rows[a_][0],
                 rotation=90 if b_ - a_ >= 3 else 0, va="center", ha="left", fontsize=TXT)
    single = {rows[a_][0] for a_, b_ in zip(starts[:-1], starts[1:]) if b_ - a_ == 1}
    for i, (s, g) in enumerate(rows):
        lab = g[:4] + "." if s in single else ROW_LABEL.get(g, g)
        fig.text(fx(xa - 0.06), fy(lab_y(i)), f"{lab} ({ncells[(s, g)]})", va="center", ha="right",
                 fontsize=TXT)
    for i in seps:
        yy = fy(yb + bh - i * th)
        fig.add_artist(mlines.Line2D([fx(0.02), fx(xa)], [yy, yy], color="0.1", lw=1.0, transform=fig.transFigure))

    # ---- A: per-sample % ----
    ax_a = fig.add_axes([fx(xa), fy(yb), fx(wa), fy(bh)])
    frame(ax_a)
    rng = np.random.default_rng(1)
    off = {"scvi_knn": -0.25, "scvi_rf": 0.0, "seurat": 0.25}
    for i, (s, g) in enumerate(rows):
        for m, (_, col) in METHODS.items():
            d = ps[(ps.study == s) & (ps.author_subclass == g) & (ps.method == m)]
            ax_a.scatter(d.pct, i + off[m] + rng.uniform(-0.06, 0.06, len(d)), s=12, facecolors=col,
                         edgecolors="0.15", linewidths=0.3, zorder=3, alpha=0.85)
    ax_a.set_xlim(-3, 103)
    ax_a.set_xticks([0, 50, 100])
    ax_a.set_xlabel("Called hippocampal\nper sample (%)")

    # ---- B: pooled % by predicted subclass, one column per method ----
    axes_b = []
    for j, (m, (lab, col)) in enumerate(METHODS.items()):
        ax = fig.add_axes([fx(xb + j * (wb + gb)), fy(yb), fx(wb), fy(bh)])
        frame(ax)
        for i, (s, g) in enumerate(rows):
            h = pooled.loc[(s, g, m), "h"]
            left = 0
            for sub, sc in HIPPO.items():
                v = 100 * comp.get((s, g, m, sub), 0) / h if h else 0
                if v:
                    ax.barh(i, v, left=left, height=0.7, color=sc, edgecolor=EDGE, lw=0.4, zorder=3)
                    left += v
        ax.set_xlim(0, 100)
        ax.set_xticks([0, 100], ["0", "100"])
        ax.get_xticklabels()[0].set_ha("left"); ax.get_xticklabels()[1].set_ha("right")
        ax.set_title(SHORT_M[m], fontsize=TXT, color=col, fontweight="bold", pad=3)
        axes_b.append(ax)
    fig.text(fx(xb + 1.5 * wb + gb), fy(yb - 0.3), "Hippocampal calls\nby type (%)", ha="center", va="top",
             fontsize=AX)

    # ---- C: median top probability, hippocampal calls vs other cells ----
    ax_c = fig.add_axes([fx(xc), fy(yb), fx(wc), fy(bh)])
    frame(ax_c)
    for i, (s, g) in enumerate(rows):
        for m, (_, col) in METHODS.items():
            y = i + off[m]
            yo = tp.loc[(s, g, m, False), "median"]
            ax_c.scatter([yo], [y], s=22, facecolors="white", edgecolors=col, linewidths=1.2, zorder=3)
            if (s, g, m, True) in tp.index:
                yh = tp.loc[(s, g, m, True), "median"]
                ax_c.plot([yh, yo], [y, y], color=col, lw=1.2, zorder=2)
                ax_c.scatter([yh], [y], s=22, facecolors=col, edgecolors="0.15", linewidths=0.4, zorder=4)
    ax_c.set_xlim(0, 1.06)
    ax_c.set_xticks([0, 0.5, 1], ["0", "0.5", "1"])
    ax_c.set_xlabel("Median top\nprobability")

    # ---- legends and panel letters ----
    from matplotlib.patches import Patch
    ly = yb + bh + 0.4
    lg = fig.add_axes([fx(0.05), fy(ly + 0.3), fx(W - 0.1), fy(0.3)])
    lg.axis("off")
    hm = [mlines.Line2D([], [], ls="", marker="o", ms=7, color=c, mec="0.15", mew=0.4, label=l) for l, c in METHODS.values()]
    hs = [Patch(facecolor=c, edgecolor=EDGE, lw=0.5, label=s) for s, c in HIPPO.items() if s in set(comp.index.get_level_values(3))]
    hc = [mlines.Line2D([], [], ls="", marker="o", ms=7, color="0.4", label="Hippocampal calls"),
          mlines.Line2D([], [], ls="", marker="o", ms=7, mfc="white", mec="0.4", mew=1.2, label="Other cells")]
    lg.legend(handles=hm + hc, loc="center left", ncol=5, borderaxespad=0, handletextpad=0.2, columnspacing=0.9)
    lg2 = fig.add_axes([fx(0.05), fy(ly), fx(W - 0.1), fy(0.3)])
    lg2.axis("off")
    lg2.legend(handles=hs, loc="center left", ncol=5, borderaxespad=0, handletextpad=0.3, columnspacing=1.0,
               title="Hippocampal type called (B):", alignment="left")
    for x_, t in ((xa - 0.3, "A"), (xb - 0.2, "B"), (xc - 0.2, "C")):
        fig.text(fx(x_), fy(yb + bh + 0.08), t, fontsize=LET, fontweight="bold", va="bottom")

    qa = check_layout(fig, [ax_a, ax_c] + axes_b)
    json.dump(qa, open(f"{OUT}/fig_s5_layout_qa.json", "w"), indent=1)
    if qa["failures"]:
        print("\n".join(qa["failures"]), file=sys.stderr)
        fig.savefig(f"{OUT}/fig_s5_leakage_FAILED.png", dpi=300, facecolor="white")
        sys.exit(1)
    out = f"{OUT}/fig_s5_leakage.png"
    fig.savefig(out, dpi=300, facecolor="white")
    if write_ms and os.path.isdir(os.path.dirname(OUT_MS)):
        fig.savefig(OUT_MS, dpi=300, facecolor="white")
    json.dump({"created": datetime.now(timezone.utc).isoformat(), "script": os.path.abspath(__file__),
               "data_version": f"annotation-benchmark-mm-probs-2026-10-28 (predict main 7f62bc6; ref_{args.ref_size}, cutoff 0; "
                               "split hierarchy for truth)",
               "scope": "mouse studies except " + ", ".join(sorted(EXCLUDE)),
               "inputs_sha256": {p: sha(p) for p in [*paths.values(), PALETTE_TSV]},
               "outputs_sha256": {f: sha(f"{OUT}/{f}") for f in ("fig_s5_leakage.png", "fig_s5_values.tsv")}
               | ({OUT_MS: sha(OUT_MS)} if write_ms and os.path.exists(OUT_MS) else {})},
              open(f"{OUT}/manifest_fig_s5.json", "w"), indent=1)
    print(f"wrote {out}" + (f" and {OUT_MS}" if write_ms else " (sc-manuscript copy not written)") + f"; rows={nr}")


if __name__ == "__main__":
    main()
