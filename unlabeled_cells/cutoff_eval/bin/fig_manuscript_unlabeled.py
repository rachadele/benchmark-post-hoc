#!/usr/bin/env python
"""sc-manuscript Figure S4: does a confidence threshold catch author-unlabeled cells, in human and mouse?

Redraws from result tables already in this repo (no pipeline runs), for each organism in results/<organism>/:
  confidence_distribution/confidence_roc.tsv, confidence_distribution.tsv  (unlabeled vs labeled cells called unknown, pooled AUC)
  cutoff_tradeoff/cutoff_tradeoff.tsv                                     (labeled-cell subclass macro F1 by threshold)
  unlabeled_fraction_vs_f1/unlabeled_fraction_vs_f1{,_correlation}.tsv    (per-sample F1 vs fraction author-unlabeled)
  auc_vs_qc/auc_vs_qc.tsv, auc_vs_qc_correlation.tsv                      (QC comparison, --qc auc: per-study AUC vs UMI shift)
  unknown_by_qc_bin/unknown_by_qc_bin{,_summary}.tsv                      (QC comparison, --qc bins: unknown rate within UMI bins)
  mask-annotation-overlap qc_labeled_vs_unlabeled_by_study.tsv            (QC comparison, --qc dots: signed QC shift per study)
Mouse: census-map-fixes_with_unlabeled_test runs rescored under the split glutamatergic family. Human: the
human_unlabeled_ratio_native run restricted to the paper's query studies (human_unlabeled_paper_studies).
--qc picks the QC comparison: auc (2 x 2 layout, A-D), dots (option 1), bins (option 2), both (option 3); the options put
A-C in the top row and the QC panels below. Colours from benchmark-post-hoc/manuscript_palette.tsv; style and layout QA
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2] / "lib"))
import paths  # noqa: E402  path roots: config/paths.env
from benchmark-post-hoc/figstyle.py. Writes --png, <outdir>/layout_qa<suffix>.json, note_numbers<suffix>.tsv (every number
the supplementary note quotes) and manifest<suffix>.json, with suffix "" for --qc auc and "_<qc>" otherwise.
"""
import argparse, datetime, hashlib, json, os, subprocess, sys
import numpy as np, pandas as pd

BPH = f"{paths.WORKSPACE}/benchmark-post-hoc"
sys.path.insert(0, BPH)
import figstyle as fs  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ap = argparse.ArgumentParser()
ap.add_argument("--outdir", default=f"{ROOT}/results/manuscript_figure")
ap.add_argument("--qc", choices=["auc", "dots", "bins", "both", "v2"], default="auc")
ap.add_argument("--png", default=None, help="default <outdir>/fig_unlabeled_cutoff<suffix>.png")
args = ap.parse_args()
os.makedirs(args.outdir, exist_ok=True)
SUF = "" if args.qc == "auc" else f"_{args.qc}"
PNG = args.png or f"{args.outdir}/fig_unlabeled_cutoff{SUF}.png"

ORGS = {"mus_musculus": "Mouse", "homo_sapiens": "Human"}
LS = {"mus_musculus": "-", "homo_sapiens": "--"}
SHAPE = {"mus_musculus": "o", "homo_sapiens": "D"}
FILES = {"roc": "confidence_distribution/confidence_roc.tsv", "conf": "confidence_distribution/confidence_distribution.tsv",
         "trade": "cutoff_tradeoff/cutoff_tradeoff.tsv", "qc": "auc_vs_qc/auc_vs_qc.tsv", "corr": "auc_vs_qc/auc_vs_qc_correlation.tsv",
         "frac": "unlabeled_fraction_vs_f1/unlabeled_fraction_vs_f1.tsv", "fcorr": "unlabeled_fraction_vs_f1/unlabeled_fraction_vs_f1_correlation.tsv",
         "bins": "unknown_by_qc_bin/unknown_by_qc_bin.tsv", "bsum": "unknown_by_qc_bin/unknown_by_qc_bin_summary.tsv"}
INPUTS = {f"{o}/{k}": f"{ROOT}/results/{o}/{v}" for o in ORGS for k, v in FILES.items()}
for o in ORGS:
    INPUTS[f"{o}/qcstudy"] = f"{paths.REPO_STR}/qc_mask_overlap/results/{o}/qc_labeled_vs_unlabeled/qc_labeled_vs_unlabeled_by_study.tsv"
INPUTS["palette"], INPUTS["figstyle"] = fs.PALETTE_TSV, f"{BPH}/figstyle.py"
D = {o: {k: pd.read_csv(INPUTS[f"{o}/{k}"], sep="\t") for k in list(FILES) + ["qcstudy"]} for o in ORGS}
if args.qc == "v2":  # per-cell QC of the native-ratio queries (bin/qc_distribution.py)
    for o in ORGS:
        INPUTS[f"{o}/qccell"] = f"{ROOT}/results/{o}/qc_distribution/qc_per_cell.tsv.gz"
        D[o]["qccell"] = pd.read_csv(INPUTS[f"{o}/qccell"], sep="\t", usecols=["study", "author_unlabeled", "total_counts", "n_genes", "pct_mito"])

METHODS = ["scvi_rf", "scvi_knn", "seurat"]
COL, NAME = fs.METHOD_COLORS, fs.METHOD_NAMES
MARKS = {0.25: "o", 0.5: "s", 0.75: "^"}
TMAX = 0.75  # the benchmark's threshold range

# The ROC reads per-cell confidence, the F1 curve the cutoff 0 run re-scored at each cutoff. Their unknown fractions should agree.
agree = {}
for o in ORGS:
    roc, trade = D[o]["roc"], D[o]["trade"]
    for m in METHODS:
        for c in MARKS:
            a = roc[(roc.method == m) & np.isclose(roc.cutoff, c)].iloc[0]
            b = trade[(trade.method == m) & np.isclose(trade.cutoff, c)].iloc[0]
            agree[f"{o}/{m}/{c}"] = max(abs(a.frac_labeled_unknown - b.frac_labeled_unknown), abs(a.frac_unlabeled_unknown - b.frac_unlabeled_unknown))
assert max(agree.values()) < 0.01, agree


def roc_panel(ax):
    for o in ORGS:
        for m in METHODS:
            r = D[o]["roc"][D[o]["roc"].method == m]
            ax.plot(r.frac_labeled_unknown, r.frac_unlabeled_unknown, color=COL[m], lw=1.6, ls=LS[o])
            for c, mk in MARKS.items():
                t = r[np.isclose(r.cutoff, c)].iloc[0]
                ax.scatter(t.frac_labeled_unknown, t.frac_unlabeled_unknown, marker=mk, s=26, color=COL[m], edgecolor="black", lw=0.5, zorder=3, clip_on=False)
    ax.plot([0, 1], [0, 1], ls=":", color="#888888", lw=1)
    ax.set(xlim=(0, 1), ylim=(0, 1), xticks=[0, 0.5, 1], yticks=[0, 0.5, 1])
    ax.set_xlabel("Labeled cells\ncalled unknown"); ax.set_ylabel("Unlabeled cells\ncalled unknown")


def f1_panel(ax):
    for o in ORGS:
        for m in METHODS:
            d = D[o]["trade"][(D[o]["trade"].method == m) & (D[o]["trade"].cutoff <= TMAX + 1e-9)]
            ax.plot(d.cutoff, d.mean_macro_f1, color=COL[m], lw=1.6, ls=LS[o])
            for c, mk in MARKS.items():
                t = d[np.isclose(d.cutoff, c)].iloc[0]
                ax.scatter(t.cutoff, t.mean_macro_f1, marker=mk, s=26, color=COL[m], edgecolor="black", lw=0.5, zorder=3, clip_on=False)
    ax.set(xlim=(0, TMAX), ylim=(0.2, 1), xticks=[0, 0.25, 0.5, 0.75], yticks=[0.2, 0.6, 1])
    ax.set_xlabel("Threshold"); ax.set_ylabel("Labeled-cell\nmacro F1")


def frac_panel(ax):
    for o in ORGS:
        for m in METHODS:
            f = D[o]["frac"][D[o]["frac"].method == m]
            ax.scatter(f.frac_unlabeled, f.mean_macro_f1, s=12, marker=SHAPE[o], color=COL[m], alpha=0.6, edgecolor="none", zorder=2)
            k = D[o]["fcorr"].set_index("method").loc[m]
            xs = np.linspace(f.frac_unlabeled.min(), f.frac_unlabeled.max(), 50)
            ys = k.ols_intercept + k.ols_slope * xs
            ax.plot(xs[ys <= 1], ys[ys <= 1], color=COL[m], lw=1.4, ls=LS[o], zorder=3)  # F1 cannot exceed 1
    ax.set(xlim=(0, 1), ylim=(0.5, 1.04), xticks=[0, 0.5, 1], yticks=[0.5, 0.75, 1])
    ax.set_xlabel("Fraction of sample\nunlabeled"); ax.set_ylabel("Labeled-cell macro F1\n(threshold 0)")


def auc_qc_panel(ax):
    for o in ORGS:
        qc = D[o]["qc"]
        for m in METHODS:
            q = qc[qc.method == m]
            ax.scatter(q.umi_abs_log2, q.auc_unlabeled_lower, s=24, marker=SHAPE[o], color=COL[m], edgecolor="white", lw=0.5, zorder=3)
            if len(q) > 2:
                b1, b0 = np.polyfit(q.umi_abs_log2, q.auc_unlabeled_lower, 1)
                xs = np.array([0, q.umi_abs_log2.max()])
                ax.plot(xs, b0 + b1 * xs, color=COL[m], lw=1.1, ls=LS[o])
    ax.axhline(0.5, ls=":", color="#888888", lw=1)
    ax.set(ylim=(0.45, 1), yticks=[0.5, 0.75, 1], xlim=(0, 3.7), xticks=[0, 1, 2, 3])
    ax.set_xlabel("UMI shift, unlabeled vs. labeled (|log2|)"); ax.set_ylabel("AUC per study")


def study_table():
    """One row per study with unlabeled cells: signed QC shifts (unlabeled vs labeled medians) and AUC per classifier."""
    rows = []
    for o in ("homo_sapiens", "mus_musculus"):
        q = D[o]["qcstudy"].set_index("study")
        conf = D[o]["conf"]
        for s in sorted(conf.loc[conf.study != "all", "study"].unique()):
            r = {"organism": o, "study": s, "umi_log2": np.log2(q.loc[s, "umi_median_unlabeled"] / q.loc[s, "umi_median_labeled"]),
                 "genes_log2": np.log2(q.loc[s, "genes_median_unlabeled"] / q.loc[s, "genes_median_labeled"]),
                 "mito_diff": q.loc[s, "pct_mito_median_unlabeled"] - q.loc[s, "pct_mito_median_labeled"]}
            for m in METHODS:
                r[f"auc_{m}"] = conf[(conf.study == s) & (conf.method == m)].auc_unlabeled_lower.iloc[0]
            rows.append(r)
    return pd.DataFrame(rows)


def dots_block(fig, sub):
    """Option 1: per-study dot plot, signed QC shifts (left, three columns) and AUC per classifier (right)."""
    t = study_table()
    g = sub.subgridspec(1, 4, wspace=0.12, width_ratios=[1, 1, 1, 1.5])
    axes = [fig.add_subplot(g[0, i]) for i in range(4)]
    y = np.arange(len(t))[::-1]
    for ax, col, lab, lim in zip(axes[:3], ("umi_log2", "genes_log2", "mito_diff"),
                                 ("UMI\n(log2 ratio)", "Genes\n(log2 ratio)", "% mito\n(difference)"), (None, None, None)):
        v = t[col].values
        T = max(1, np.floor(np.abs(v).max()))
        ax.axvline(0, color="#888888", lw=1)
        ax.hlines(y, 0, v, color="#999999", lw=1)
        ax.scatter(v, y, s=30, color=np.where(v > 0.05 * T, "#B2182B", np.where(v < -0.05 * T, "#2166AC", "#BBBBBB")), zorder=3, edgecolor="black", lw=0.4)
        L = max(T, np.abs(v).max()) * 1.15
        ax.set_xlim(-L, L); ax.set_xticks([-T, 0, T])
        ax.set_xlabel(lab); ax.set_ylim(-0.6, len(t) - 0.4)
    ax = axes[3]
    ax.axvline(0.5, ls=":", color="#888888", lw=1)
    for m in METHODS:
        ax.scatter(t[f"auc_{m}"], y, s=30, color=COL[m], edgecolor="black", lw=0.4, zorder=3)
    ax.set(xlim=(0.45, 1), xticks=[0.5, 0.75, 1]); ax.set_xlabel("AUC"); ax.set_ylim(-0.6, len(t) - 0.4)
    axes[0].set_yticks(y); axes[0].set_yticklabels([f"{'Hs' if o == 'homo_sapiens' else 'Mm'} {s}" for o, s in zip(t.organism, t.study)])
    for ax in axes[1:]:
        ax.set_yticks(y); ax.tick_params(labelleft=False)
    n_h = (t.organism == "homo_sapiens").sum()
    for ax in axes:
        ax.axhline(len(t) - n_h - 0.5, color="#cccccc", lw=0.8)
    return axes, t


def bins_block(fig, sub):
    """Option 2: fraction called unknown at threshold 0.5 within study-wise UMI deciles, labeled vs unlabeled, per organism."""
    g = sub.subgridspec(1, 2, wspace=0.25)
    axes = [fig.add_subplot(g[0, i]) for i in range(2)]
    for ax, o in zip(axes, ("homo_sapiens", "mus_musculus")):
        b = D[o]["bins"]; b = b[b.qc_measure == "umi"]
        for m in METHODS:
            for grp, ls in (("author_unlabeled", "-"), ("labeled", ":")):
                d = b[(b.method == m) & (b.group == grp)].sort_values("bin")
                ax.plot(d.bin, d.frac_unknown, color=COL[m], lw=1.6, ls=ls, marker="o" if grp == "author_unlabeled" else None, ms=3)
        ax.set(xlim=(1, 10), xticks=[1, 5, 10], ylim=(0, 1), yticks=[0, 0.5, 1])
        ax.set_title(ORGS[o], fontsize=fs.TXT)
        ax.set_xlabel("UMI decile within study")
    axes[0].set_ylabel("Called unknown\nat threshold 0.5")
    axes[1].tick_params(labelleft=False)
    return axes


def roc_panel_v2(ax):
    """Caught vs lost curves; only threshold 0.5 marked."""
    for o in ORGS:
        for m in METHODS:
            r = D[o]["roc"][D[o]["roc"].method == m]
            ax.plot(r.frac_labeled_unknown, r.frac_unlabeled_unknown, color=COL[m], lw=1.6, ls=LS[o])
            t = r[np.isclose(r.cutoff, 0.5)].iloc[0]
            ax.scatter(t.frac_labeled_unknown, t.frac_unlabeled_unknown, marker="s", s=30, color=COL[m], edgecolor="black", lw=0.5, zorder=3, clip_on=False)
    ax.plot([0, 1], [0, 1], ls=":", color="#888888", lw=1)
    ax.set(xlim=(0, 1), ylim=(0, 1), xticks=[0, 0.5, 1], yticks=[0, 0.5, 1])
    ax.set_xlabel("Labeled cells\ncalled unknown"); ax.set_ylabel("Unlabeled cells\ncalled unknown")


DF1_T = 0.5


def auc_df1_table():
    """Per study and classifier: AUC (confidence_distribution.tsv) and the change in labeled-cell subclass macro F1 from
    threshold 0 to each scored threshold (mean over queries of the rebuilt_metrics.tsv named in cutoff_tradeoff/manifest.json).
    Studies without unlabeled cells have no AUC and drop out."""
    out = []
    for o in ORGS:
        r = json.load(open(f"{ROOT}/results/{o}/cutoff_tradeoff/manifest.json"))["data_version"]["rebuilt_dir"]
        INPUTS[f"{o}/rebuilt_metrics"] = f"{r}/rebuilt_metrics.tsv"
        m = pd.read_csv(INPUTS[f"{o}/rebuilt_metrics"], sep="\t", usecols=["method", "study", "key", "cutoff", "macro_f1"])
        f = m[m.key == "subclass"].groupby(["method", "study", "cutoff"]).macro_f1.mean().unstack("cutoff")
        a = D[o]["conf"][D[o]["conf"].study != "all"].set_index(["method", "study"]).auc_unlabeled_lower
        d = f.sub(f[0.0], axis=0).stack().rename("delta_f1").reset_index().merge(a.reset_index(), on=["method", "study"], how="inner")
        out.append(d.assign(organism=o))
    t = pd.concat(out, ignore_index=True)
    t.to_csv(f"{args.outdir}/auc_vs_delta_f1.tsv", sep="\t", index=False)
    return t


def auc_df1_panel(ax, t):
    """AUC per study against the change in labeled-cell F1 from threshold 0 to DF1_T; OLS line per classifier (both organisms)."""
    d = t[np.isclose(t.cutoff, DF1_T)]
    for o in ORGS:
        for m in METHODS:
            e = d[(d.organism == o) & (d.method == m)]
            ax.scatter(e.auc_unlabeled_lower, e.delta_f1, s=30, marker=SHAPE[o], color=COL[m], edgecolor="black", lw=0.4, zorder=3)
    for m in METHODS:
        e = d[d.method == m]
        b1, b0 = np.polyfit(e.auc_unlabeled_lower, e.delta_f1, 1)
        xs = np.array([e.auc_unlabeled_lower.min(), e.auc_unlabeled_lower.max()])
        ax.plot(xs, b0 + b1 * xs, color=COL[m], lw=1.3, zorder=2)
    ax.axhline(0, ls=":", color="#888888", lw=1)
    ax.set(xlim=(0.45, 1), xticks=[0.5, 0.75, 1], ylim=(-0.35, 0.02), yticks=[-0.3, -0.2, -0.1, 0])
    ax.set_xlabel("AUC per study"); ax.set_ylabel(f"Change in labeled-cell\nmacro F1, 0 to {DF1_T}")


def frac_study_panel(ax):
    """Study means (sample fraction unlabeled, labeled-cell F1 at threshold 0) per classifier, and one OLS line per
    organism fitted to the sample-level points of all classifiers."""
    fits = {}
    for o in ORGS:
        f = D[o]["frac"].dropna(subset=["mean_macro_f1"])
        sm = f.groupby(["method", "study"])[["frac_unlabeled", "mean_macro_f1"]].mean().reset_index()
        n_unl = f.drop_duplicates("query").groupby("study").n_unlabeled.sum()
        for m in METHODS:
            d = sm[sm.method == m]
            none = d.study.map(n_unl).eq(0).values  # a study with no unlabeled nuclei (Ling-2024): open marker
            ax.scatter(d.frac_unlabeled[~none], d.mean_macro_f1[~none], s=30, marker=SHAPE[o], color=COL[m], edgecolor="black", lw=0.4, zorder=3)
            ax.scatter(d.frac_unlabeled[none], d.mean_macro_f1[none], s=30, marker=SHAPE[o], facecolor="white", edgecolor=COL[m], lw=1.2, zorder=3, clip_on=False)
        b1, b0 = np.polyfit(f.frac_unlabeled, f.mean_macro_f1, 1)
        xs = np.linspace(f.frac_unlabeled.min(), f.frac_unlabeled.max(), 50); ys = b0 + b1 * xs
        ax.plot(xs[ys <= 1], ys[ys <= 1], color="#333333", lw=1.4, ls=LS[o], zorder=2)  # F1 cannot exceed 1
        fits[o] = (b1, b0)
    ax.set(xlim=(0, 1), ylim=(0.5, 1.03), xticks=[0, 0.5, 1], yticks=[0.5, 0.75, 1])
    ax.set_xlabel("Fraction of sample\nunlabeled"); ax.set_ylabel("Labeled-cell macro F1\n(threshold 0)")
    return fits


QC_PER_STUDY = 2000
GRP = {"labeled": ("#FFFFFF", "Labeled"), "author_unlabeled": ("#999999", "Unlabeled")}


def count_block(sub):
    """Labeled and unlabeled nuclei per study (all cells of the native-ratio queries), stacked, one axis per organism."""
    t = {o: D[o]["frac"].drop_duplicates("query").groupby("study")[["n_cells", "n_unlabeled"]].sum() for o in ("homo_sapiens", "mus_musculus")}
    g = sub.subgridspec(1, 2, wspace=0.55)
    axes = []
    for i, o in enumerate(("homo_sapiens", "mus_musculus")):
        ax = fig.add_subplot(g[0, i]); axes.append(ax)
        d = t[o].sort_index(ascending=False)
        lab, unl = (d.n_cells - d.n_unlabeled) / 1e3, d.n_unlabeled / 1e3
        y = np.arange(len(d))
        ax.barh(y, lab, color=GRP["labeled"][0], edgecolor="black", lw=0.6, height=0.7)
        ax.barh(y, unl, left=lab, color=GRP["author_unlabeled"][0], edgecolor="black", lw=0.6, height=0.7)
        ax.set_yticks(y); ax.set_yticklabels(d.index); ax.set_ylim(-0.6, len(d) - 0.4)
        ax.set_title(ORGS[o], fontsize=fs.TXT, pad=2)
        ax.xaxis.set_major_locator(plt.MaxNLocator(3))
        ax.set_xlabel("Nuclei (thousands)")
    return axes


def qc_box_block(sub):
    """Per-cell UMI, detected genes and % mito of labeled vs unlabeled cells per organism. Each study weighs equally:
    QC_PER_STUDY cells are drawn per study and group (seed 0; all cells when fewer). Boxes: quartiles and median;
    whiskers: 10th and 90th percentiles; no outliers drawn."""
    g = sub.subgridspec(1, 3, wspace=0.45)
    axes = [fig.add_subplot(g[0, i]) for i in range(3)]
    for ax, (col, lab, logy) in zip(axes, (("total_counts", "UMI per cell", True), ("n_genes", "Genes per cell", True),
                                          ("pct_mito", "% mitochondrial", False))):
        pos, data, colors = [], [], []
        for i, o in enumerate(("homo_sapiens", "mus_musculus")):
            q = pd.concat(d.sample(min(len(d), QC_PER_STUDY), random_state=0) for _, d in D[o]["qccell"].groupby(["study", "author_unlabeled"]))
            for j, grp in enumerate(("labeled", "author_unlabeled")):
                v = q.loc[q.author_unlabeled == (grp == "author_unlabeled"), col].dropna().values
                data.append(v[v > 0] if logy else v); pos.append(i * 2.6 + j); colors.append(GRP[grp][0])
        bp = ax.boxplot(data, positions=pos, widths=0.75, whis=(10, 90), showfliers=False, patch_artist=True,
                        medianprops={"color": "black", "lw": 1.4}, boxprops={"lw": 0.8}, whiskerprops={"lw": 0.8}, capprops={"lw": 0.8})
        for b, c in zip(bp["boxes"], colors):
            b.set_facecolor(c)
        if logy:
            ax.set_yscale("log")
        ax.set_xticks([0.5, 3.1]); ax.set_xticklabels(["Human", "Mouse"]); ax.set_xlim(-0.7, 4.3)
        ax.set_ylabel(lab)
    return axes


# Layout in mm from the top of the page: (top, bottom) of each row.
ROWS = {"auc": [(31, 75), (99, 135)], "dots": [(31, 71), (95, 155)], "bins": [(31, 71), (103, 137)],
        "both": [(31, 71), (95, 155), (187, 221)], "v2": [(31, 71), (95, 130), (155, 192)]}[args.qc]
fig_h = ROWS[-1][1] + 19
fig = plt.figure(figsize=(fs.FULL_W, fig_h * fs.MM))
W, H = fig.get_size_inches()


def row(i, n, left, right, wspace, **kw):
    t, b = ROWS[i]
    g = fig.add_gridspec(1, n, left=left, right=right, top=1 - t / fig_h, bottom=1 - b / fig_h, wspace=wspace, **kw)
    return g


def label(ax, s, x_mm):
    fs.letter(fig, x_mm * fs.MM, ax.get_position().y1 * H + 0.22, s)


if args.qc == "auc":
    g = [row(0, 2, 0.13, 0.96, 0.55), row(1, 2, 0.13, 0.96, 0.55)]
    axA, axB, axC, axD = (fig.add_subplot(g[i][0, j]) for i in range(2) for j in range(2))
    roc_panel(axA); f1_panel(axB); auc_qc_panel(axC); frac_panel(axD)
    for ax, s_ in ((axA, "A"), (axC, "C")):
        label(ax, s_, 1)
    for ax, s_ in ((axB, "B"), (axD, "D")):
        label(ax, s_, ax.get_position().x0 * W / fs.MM - 30)
elif args.qc == "v2":
    g = row(0, 3, 0.115, 0.965, 0.75)
    axA, axB, axC = (fig.add_subplot(g[0, i]) for i in range(3))
    adt = auc_df1_table()
    roc_panel_v2(axA); f1_panel(axB); auc_df1_panel(axC, adt)
    label(axA, "A", 1)
    for ax, s_ in ((axB, "B"), (axC, "C")):
        label(ax, s_, ax.get_position().x0 * W / fs.MM - 30)
    bax = count_block(row(1, 1, 0.17, 0.965, 0)[0])
    label(bax[0], "D", 1)
    qax = qc_box_block(row(2, 1, 0.115, 0.965, 0)[0])
    label(qax[0], "E", 1)
else:
    g = row(0, 3, 0.115, 0.965, 0.75)
    axA, axB, axC = (fig.add_subplot(g[0, i]) for i in range(3))
    roc_panel(axA); f1_panel(axB); frac_panel(axC)
    label(axA, "A", 1)
    for ax, s_ in ((axB, "B"), (axC, "C")):
        label(ax, s_, ax.get_position().x0 * W / fs.MM - 30)
    r = 1
    if args.qc in ("dots", "both"):
        dax, dtab = dots_block(fig, row(r, 1, 0.30, 0.965, 0)[0])
        label(dax[0], "D", 1); r += 1
    if args.qc in ("bins", "both"):
        bax = bins_block(fig, row(r, 1, 0.16, 0.80, 0)[0])
        label(bax[0], "E" if args.qc == "both" else "D", 1)

auc = {o: D[o]["conf"][D[o]["conf"].study == "all"].set_index("method").auc_unlabeled_lower for o in ORGS}
h = [Line2D([], [], color=COL[m], lw=2, label=f"{NAME[m]} (AUC {auc['homo_sapiens'][m]:.2f} human, {auc['mus_musculus'][m]:.2f} mouse)") for m in METHODS]
h2 = [Line2D([], [], color="#555555", lw=1.6, ls=LS[o], marker=SHAPE[o], ms=5, label=ORGS[o]) for o in ("homo_sapiens", "mus_musculus")]
h2 += [Line2D([], [], marker=mk, ls="", color="#777777", markeredgecolor="black", markeredgewidth=0.5, ms=6, label=f"Threshold {c}") for c, mk in MARKS.items()]
if args.qc == "v2":
    from matplotlib.patches import Patch
    h2 += [Patch(facecolor=GRP[k][0], edgecolor="black", lw=0.8, label=f"{GRP[k][1]} (D, E)") for k in GRP]
if args.qc in ("bins", "both"):
    h2 += [Line2D([], [], color="#555555", lw=1.6, ls="-", marker="o", ms=3, label="Unlabeled (E)" if args.qc == "both" else "Unlabeled (D)"),
           Line2D([], [], color="#555555", lw=1.6, ls=":", label="Labeled (E)" if args.qc == "both" else "Labeled (D)")]
fig.legend(handles=h, loc="upper left", ncol=1, bbox_to_anchor=(0.0, 1.0), handletextpad=0.4, labelspacing=0.25)
fig.legend(handles=h2, loc="upper right", ncol=2, bbox_to_anchor=(1.0, 1.0), handletextpad=0.4, labelspacing=0.25, columnspacing=1.0)

qa = fs.save(fig, PNG, qa_json=f"{args.outdir}/layout_qa{SUF}.json")

# Every number the supplementary note quotes, from the same tables.
rows = []
for o in ORGS:
    conf, trade, corr, qc, frac, fcorr, bsum = (D[o][k] for k in ("conf", "trade", "corr", "qc", "frac", "fcorr", "bsum"))
    for m in METHODS:
        rows.append((o, m, "pooled_auc", auc[o][m]))
        ps = conf[(conf.method == m) & (conf.study != "all")].auc_unlabeled_lower
        rows += [(o, m, "study_auc_min", ps.min()), (o, m, "study_auc_max", ps.max())]
        for c in (0.0, 0.25, 0.5, 0.75):
            t = trade[(trade.method == m) & np.isclose(trade.cutoff, c)].iloc[0]
            rows += [(o, m, f"macro_f1_t{c}", t.mean_macro_f1), (o, m, f"frac_labeled_unknown_t{c}", t.frac_labeled_unknown),
                     (o, m, f"frac_unlabeled_unknown_t{c}", t.frac_unlabeled_unknown)]
        for q in ("umi_abs_log2", "genes_abs_log2", "mito_abs_diff"):
            k = corr[(corr.method == m) & (corr.qc_measure == q)].iloc[0]
            rows += [(o, m, f"pearson_r_{q}", k.pearson_r), (o, m, f"pearson_p_{q}", k.pearson_p_value),
                     (o, m, f"spearman_rho_{q}", k.spearman_rho), (o, m, f"spearman_p_{q}", k.p_value)]
        k = fcorr.set_index("method").loc[m]
        rows += [(o, m, "frac_f1_spearman_rho", k.spearman_rho), (o, m, "frac_f1_spearman_p", k.p_value),
                 (o, m, "frac_f1_n_samples", k.n_samples), (o, m, "frac_f1_ols_slope", k.ols_slope)]
        for meas in ("umi", "pct_mito"):
            k = bsum[(bsum.method == m) & (bsum.qc_measure == meas)].iloc[0]
            rows += [(o, m, f"bin_{meas}_overall_gap_t0.5", k.overall_gap), (o, m, f"bin_{meas}_mean_within_gap_t0.5", k.mean_within_bin_gap),
                     (o, m, f"bin_{meas}_min_within_gap_t0.5", k.min_within_bin_gap), (o, m, f"bin_{meas}_max_within_gap_t0.5", k.max_within_bin_gap)]
    t0 = trade[np.isclose(trade.cutoff, 0)]
    s = frac.drop_duplicates("query")
    rows += [(o, "all", "n_queries", int(t0.queries.iloc[0])), (o, "all", "n_labeled_cells", int(t0.n_labeled.iloc[0])),
             (o, "all", "n_unlabeled_cells", int(t0.n_unlabeled.iloc[0])), (o, "all", "n_studies_with_unlabeled", int(qc.study.nunique())),
             (o, "all", "n_studies", int(frac.study.nunique())), (o, "all", "n_samples", len(s)),
             (o, "all", "frac_unlabeled_min", s.frac_unlabeled.min()), (o, "all", "frac_unlabeled_max", s.frac_unlabeled.max())]
st = study_table()
for r in st.itertuples():
    rows += [(r.organism, "all", f"umi_log2_{r.study}", r.umi_log2), (r.organism, "all", f"genes_log2_{r.study}", r.genes_log2),
             (r.organism, "all", f"mito_diff_{r.study}", r.mito_diff)]
pd.DataFrame(rows, columns=["organism", "method", "quantity", "value"]).to_csv(f"{args.outdir}/note_numbers{SUF}.tsv", sep="\t", index=False)


def sha(p):
    with open(p, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


git = lambda *a: subprocess.run(["git", "-C", ROOT, *a], capture_output=True, text=True).stdout.strip()
up = {o: json.load(open(f"{ROOT}/results/{o}/cutoff_tradeoff/manifest.json"))["data_version"] for o in ORGS}
json.dump({"timestamp": datetime.datetime.now().isoformat(timespec="seconds"), "git_commit": git("rev-parse", "HEAD"),
           "script_uncommitted_changes": bool(git("status", "--porcelain", "--", os.path.abspath(__file__))),
           "qc_option": args.qc, "output": os.path.abspath(PNG),
           "data_version": {o: {"upstream_rebuilt_dir": up[o]["rebuilt_dir"], "upstream_eval_commit": up[o]["eval_commit"]} for o in ORGS}
                           | {"taxonomy": "annotation-benchmark main (split mouse glutamatergic family)"},
           "roc_vs_tradeoff_max_absdiff": max(agree.values()),
           "inputs": {p: sha(p) for p in INPUTS.values()}, "output_sha256": sha(PNG), "layout_qa": qa},
          open(f"{args.outdir}/manifest{SUF}.json", "w"), indent=1)
print(json.dumps(qa))
