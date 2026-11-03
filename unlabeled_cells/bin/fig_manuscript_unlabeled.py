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
from benchmark-post-hoc/figstyle.py. Writes --png, <outdir>/layout_qa<suffix>.json, note_numbers<suffix>.tsv (every number
the supplementary note quotes) and manifest<suffix>.json, with suffix "" for --qc auc and "_<qc>" otherwise.
"""
import argparse, datetime, hashlib, json, os, subprocess, sys
import numpy as np, pandas as pd

BPH = "/space/grp/rschwartz/rschwartz/benchmark-post-hoc"
sys.path.insert(0, BPH)
import figstyle as fs  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ap = argparse.ArgumentParser()
ap.add_argument("--outdir", default=f"{ROOT}/results/manuscript_figure")
ap.add_argument("--qc", choices=["auc", "dots", "bins", "both"], default="auc")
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
    INPUTS[f"{o}/qcstudy"] = f"/space/grp/rschwartz/rschwartz/mask-annotation-overlap/results/{o}/qc_labeled_vs_unlabeled/qc_labeled_vs_unlabeled_by_study.tsv"
INPUTS["palette"], INPUTS["figstyle"] = fs.PALETTE_TSV, f"{BPH}/figstyle.py"
D = {o: {k: pd.read_csv(INPUTS[f"{o}/{k}"], sep="\t") for k in list(FILES) + ["qcstudy"]} for o in ORGS}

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
            xs = np.array([f.frac_unlabeled.min(), f.frac_unlabeled.max()])
            ax.plot(xs, k.ols_intercept + k.ols_slope * xs, color=COL[m], lw=1.4, ls=LS[o], zorder=3)
    ax.set(xlim=(0, 1), ylim=(0, 1), xticks=[0, 0.5, 1], yticks=[0, 0.5, 1])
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
                                 ("UMI\n(log2 ratio)", "Genes\n(log2 ratio)", "% mito\n(difference)"), (3.4, 2.4, None)):
        v = t[col].values
        ax.axvline(0, color="#888888", lw=1)
        ax.hlines(y, 0, v, color="#999999", lw=1)
        ax.scatter(v, y, s=30, color=np.where(v > 0, "#B2182B", "#2166AC"), zorder=3, edgecolor="black", lw=0.4)
        L = lim or max(0.5, np.ceil(np.abs(v).max() * 2) / 2)
        ax.set_xlim(-L, L); ax.set_xticks([-np.floor(L), 0, np.floor(L)] if np.floor(L) > 0 else [-L / 2, 0, L / 2])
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


fig_h = {"auc": 150, "dots": 175, "bins": 150, "both": 225}[args.qc]
fig = plt.figure(figsize=(fs.FULL_W, fig_h * fs.MM))
W, H = fig.get_size_inches()
panels = []
if args.qc == "auc":
    gs = fig.add_gridspec(2, 2, left=0.11, right=0.98, bottom=0.085, top=0.80, wspace=0.42, hspace=0.62)
    axA, axB, axC, axD = (fig.add_subplot(gs[i, j]) for i in range(2) for j in range(2))
    roc_panel(axA); f1_panel(axB); auc_qc_panel(axC); frac_panel(axD)
    panels = [(axA, "A"), (axB, "B"), (axC, "C"), (axD, "D")]
    top = 0.80
else:
    nrow = 3 if args.qc == "both" else 2
    hr = {"dots": [1, 1.25], "bins": [1, 0.9], "both": [1, 1.25, 0.9]}[args.qc]
    top = {"dots": 0.81, "bins": 0.79, "both": 0.86}[args.qc]
    gs = fig.add_gridspec(nrow, 1, left=0.04, right=0.98, bottom={"dots": 0.07, "bins": 0.09, "both": 0.055}[args.qc], top=top,
                          hspace={"dots": 0.75, "bins": 0.7, "both": 0.62}[args.qc], height_ratios=hr)
    g0 = gs[0].subgridspec(1, 3, wspace=0.62)
    axA, axB, axC = (fig.add_subplot(g0[0, i]) for i in range(3))
    for ax in (axA, axB, axC):
        p = ax.get_position(); ax.set_position([p.x0 + 0.07, p.y0, p.width - 0.012, p.height])
    roc_panel(axA); f1_panel(axB); frac_panel(axC)
    panels = [(axA, "A"), (axB, "B"), (axC, "C")]
    row = 1
    if args.qc in ("dots", "both"):
        dax, dtab = dots_block(fig, gs[row])
        for ax in dax:
            p = ax.get_position(); ax.set_position([0.23 + (p.x0 - 0.04) * 0.75 / 0.94, p.y0, p.width * 0.75 / 0.94, p.height])
        panels.append((dax[0], "D")); row += 1
    if args.qc in ("bins", "both"):
        bax = bins_block(fig, gs[row])
        for ax in bax:
            p = ax.get_position(); ax.set_position([0.13 + (p.x0 - 0.04) * 0.84 / 0.94, p.y0, p.width * 0.84 / 0.94, p.height])
        panels.append((bax[0], "E" if args.qc == "both" else "D"))
for ax, s in panels:
    pos = ax.get_position()
    x = 0.005 * W if (args.qc != "auc" and s in "DE") else pos.x0 * W - 0.68
    fs.letter(fig, x, pos.y1 * H + 0.25, s)

auc = {o: D[o]["conf"][D[o]["conf"].study == "all"].set_index("method").auc_unlabeled_lower for o in ORGS}
h = [Line2D([], [], color=COL[m], lw=2, label=f"{NAME[m]} (AUC {auc['homo_sapiens'][m]:.2f} human, {auc['mus_musculus'][m]:.2f} mouse)") for m in METHODS]
h2 = [Line2D([], [], color="#555555", lw=1.6, ls=LS[o], marker=SHAPE[o], ms=5, label=ORGS[o]) for o in ("homo_sapiens", "mus_musculus")]
h2 += [Line2D([], [], marker=mk, ls="", color="#777777", markeredgecolor="black", markeredgewidth=0.5, ms=6, label=f"Threshold {c}") for c, mk in MARKS.items()]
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
