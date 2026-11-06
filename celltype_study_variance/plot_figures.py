#!/usr/bin/env python3
"""sc-manuscript Figure 3 and Figure S3: per-cell-type subclass F1 across studies and settings.

Figure 3 (fig3.png), human block over mouse block, panels in reading order:
  A / C  heatmap of mean F1 over studies, rows = cell types (grouped by family), columns =
         classifier x threshold (0 to 0.75); beside it the spread of each cell type: SD among
         studies (median over the 24 classifier x threshold columns as a point, range as a bar)
         and SD across the 24 columns of the heatmap row (open square)
         and the total number of author cells of the type over all samples (bar, log scale)
  B / D  fraction of cells labelled unknown, same rows and columns, mean over studies
Figure S3 (figS3.png):
  A / D  share of F1 variance per cell type from study, classifier, reference, reference size,
         threshold and their interactions, with the total SD
  B / E  share of the type's cells from each study (palette study colours, studies sorted)
  C / F  fraction labelled unknown, as in Figure 3B / D
  G      study-level subclass F1 of each cell type (all classifiers pooled, threshold 0) against its median share of a
         sample's labelled cells (log scale), human and mouse, with an OLS line on log10 share and Spearman rho; the two lowest-F1 types labelled
         (f1_vs_prevalence/celltype_f1_predictors.tsv, spearman.tsv; variant "all", types "all_types")

Inputs
  study_config_f1.tsv.gz         prep.py: mean subclass F1 over each study's samples per
                                 cell type x study x classifier x reference x size x threshold
  unknown_by_celltype_counts.tsv.gz  extract_unknown.py: cells and unknown cells per
                                 prediction file x author subclass x threshold
  f1_vs_support/f1_vs_support_points.tsv.gz, f1_vs_support_spearman.tsv  (panel E)
  census maps (families), manuscript_palette.tsv, figstyle.py
Averaging: a study's F1 (or unknown fraction) for a cell type x classifier x threshold is the
mean over its samples, references and reference sizes; cells show the mean over studies.
Rows: family in palette order, then mean F1 at threshold 0 over the three classifiers.
Variance decomposition: per cell type found in >= 2 studies, OLS of the study x configuration
F1 on main effects of the five factors; share = type II sum of squares / total sum of squares;
the residual holds all interactions.

Run: PYTHONNOUSERSITE=1 /home/rschwartz/anaconda3/envs/scanpyenv/bin/python plot_figures.py fig3|figS3
Writes <fig>.png, <fig>_layout_qa.json, manifest_<fig>.json and the tables
celltype_heatmap.tsv, sd_summary.tsv, unknown_by_celltype.tsv, variance_decomposition.tsv here.
"""
import argparse
import datetime as dt
import json
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
BPH = os.path.dirname(HERE)
ESN = "/space/grp/rschwartz/rschwartz/evaluation_summary.nf"
sys.path.insert(0, f"{ESN}/bin/standalone")
from plot_celltype_cutoff_heatmap import family_map, row_order, sha256, SHORT  # noqa: E402
sys.path.insert(0, BPH)
import figstyle as fs  # noqa: E402  (sets rcParams after the import above)
SHORT = {**SHORT, **fs.DISPLAY_NAMES}  # display-only renames (Neural stem cell -> Neural progenitor)

import matplotlib as mpl  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import statsmodels.formula.api as smf  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402
from statsmodels.stats.anova import anova_lm  # noqa: E402

F1_IN = os.path.join(HERE, "study_config_f1.tsv.gz")
UNK_IN = os.path.join(HERE, "unknown_by_celltype_counts.tsv.gz")
FVS = os.path.join(BPH, "f1_vs_support")
PTS_IN, RHO_IN = f"{FVS}/f1_vs_support_points.tsv.gz", f"{FVS}/f1_vs_support_spearman.tsv"
PREV_IN, PREV_RHO_IN = f"{BPH}/f1_vs_prevalence/celltype_f1_predictors.tsv", f"{BPH}/f1_vs_prevalence/spearman.tsv"
MAPS = {"Human": f"{ESN}/2024-07-01/homo_sapiens_three_classifier_cmc_only/census_map_human.HEAD_852f62e5.tsv",
        "Mouse": f"{ESN}/assets/census_map_mouse_author.tsv"}
METHODS = ["scvi_rf", "scvi_knn", "seurat"]
CUTS = [0.0, 0.05, 0.1, 0.15, 0.2, 0.25, 0.5, 0.75]
FACTORS = ["study", "method", "reference", "subsample_ref", "cutoff"]
# Paul Tol "vibrant" (colour-blind safe); grey for the interaction residual.
COMP = {"study": ("Study", "#EE7733"), "method": ("Classifier", "#0077BB"),
        "reference": ("Reference", "#009988"), "subsample_ref": ("Reference size", "#EE3377"),
        "cutoff": ("Threshold", "#33BBEE"), "resid": ("Interactions", "#BBBBBB")}
SETTING_SD_COL = "#D55E00"
ROW = 4.2                       # mm per cell-type row
HW, HG = 10.5, 1.0              # heatmap block width and gap per classifier (mm)
HEAT_W = 3 * HW + 2 * HG
HEAD = 13.0                     # organism title + classifier header above the rows
FOOT = 15.0                     # ticks + axis title below the rows
W = 183.0


# ---------------------------------------------------------------- data
def load():
    d = pd.read_csv(F1_IN, sep="\t")
    u = pd.read_csv(UNK_IN, sep="\t")
    pal = pd.read_csv(fs.PALETTE_TSV, sep="\t")
    fam_pal = pal[pal.level == "family"]
    fam_col = dict(zip(fam_pal.label, fam_pal.hex)) | {"Other": "#D9D9D9"}
    fam_order = list(fam_pal.label) + ["Other"]
    blocks = {}
    for org in ("Human", "Mouse"):
        x = d[d.organism == org].copy()
        x["family"] = x.label.map(family_map(MAPS[org])).fillna("Other")
        st = x.groupby(["family", "label", "study", "method", "cutoff"]).f1.mean().reset_index()
        heat = st.groupby(["family", "label", "method", "cutoff"]).f1.mean().reset_index()
        labs, fams = row_order(heat.rename(columns={"f1": "mean_f1"}), fam_order)
        hm = heat.pivot_table(index="label", columns=["method", "cutoff"], values="f1")
        hm = hm.reindex(index=labs, columns=pd.MultiIndex.from_product([METHODS, CUTS]))
        # unknown fraction: per file x label, then mean per study, then mean over studies
        y = u[(u.organism == org) & (u.n_cells > 0)].copy()
        y["study"] = y.study.str.split().str[0]
        for c in CUTS:
            y[c] = y[f"u{c:g}"] / y.n_cells
        yl = y.melt(id_vars=["study", "label", "method"], value_vars=CUTS, var_name="cutoff", value_name="frac")
        us = yl.groupby(["label", "study", "method", "cutoff"]).frac.mean().reset_index()
        um = us.groupby(["label", "method", "cutoff"]).frac.mean().unstack(["method", "cutoff"])
        um = um.reindex(index=labs, columns=pd.MultiIndex.from_product([METHODS, CUTS]))
        miss = [l for l in labs if um.loc[l].isna().all()]
        if miss:
            sys.exit(f"{org}: no unknown-fraction counts for {miss}")
        # total author cells of each type over all samples (each sample x label counted once)
        uq = u[u.organism == org].drop_duplicates(["query", "label"]).copy()
        uq["study"] = uq.study.str.split().str[0]
        cells = uq.groupby("label").n_cells.sum().reindex(labs)
        by_study = uq.groupby(["label", "study"]).n_cells.sum().unstack(fill_value=0).reindex(labs)
        blocks[org] = dict(d=x, st=st, hm=hm, um=um, us=us, labs=labs, fams=fams, cells=cells, by_study=by_study,
                           studies=sorted(x.study.unique()))
    return blocks, fam_col, fam_order


def spread(b, org):
    rows = []
    bsd = b["st"].groupby(["label", "method", "cutoff"]).f1.std()
    for l in b["labs"]:
        v = bsd.loc[l].dropna() if l in bsd.index.get_level_values(0) else pd.Series(dtype=float)
        rows.append(dict(organism=org, label=l, n_studies=int(b["st"][b["st"].label == l].study.nunique()),
                         study_sd_median=v.median() if len(v) else np.nan,
                         study_sd_min=v.min() if len(v) else np.nan,
                         study_sd_max=v.max() if len(v) else np.nan,
                         setting_sd=float(np.nanstd(b["hm"].loc[l].values, ddof=1))))
    return pd.DataFrame(rows)


def decompose(b, org):
    rows = []
    for l in b["labs"]:
        x = b["d"][b["d"].label == l]
        n_st = x.study.nunique()
        terms = [f for f in FACTORS if x[f].nunique() > 1]
        sst = float(((x.f1 - x.f1.mean()) ** 2).sum())
        rec = dict(organism=org, label=l, n_studies=n_st, n_cells=len(x),
                   total_sd=float(x.f1.std()), estimable=bool(n_st > 1 and sst > 0))
        if rec["estimable"]:
            m = smf.ols("f1 ~ " + " + ".join(f"C({t})" for t in terms), data=x).fit()
            aov = anova_lm(m, typ=2)
            for t in FACTORS:
                rec[t] = float(aov.loc[f"C({t})", "sum_sq"]) / sst if t in terms else 0.0
            rec["resid"] = float(aov.loc["Residual", "sum_sq"]) / sst
            rec["unassigned"] = 1 - sum(rec[k] for k in FACTORS + ["resid"])
        rows.append(rec)
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- layout helpers
class Page:
    """Axes and text placed in mm from the top-left corner."""
    def __init__(self, w, h):
        self.W, self.H = w, h
        self.fig = plt.figure(figsize=(w * fs.MM, h * fs.MM))

    def ax(self, x, y, w, h):
        return self.fig.add_axes([x / self.W, 1 - (y + h) / self.H, w / self.W, h / self.H])

    def text(self, x, y, s, **kw):
        kw.setdefault("fontsize", fs.TXT)
        return self.fig.text(x / self.W, 1 - y / self.H, s, **kw)

    def letter(self, x, y, s):
        self.text(x, y, s, fontsize=fs.LET, fontweight="bold", va="top", ha="left")

    def swatch(self, x, yc, color):
        a = self.ax(x, yc - 1.6, 3.2, 3.2)
        a.add_patch(Rectangle((0, 0), 1, 1, color=color, lw=0)); a.set_axis_off()


def label_width(blocks):
    fig = plt.figure()
    r = fig.canvas.get_renderer()
    w = 0
    for b in blocks.values():
        for l in b["labs"]:
            t = fig.text(0, 0, SHORT.get(l, l), fontsize=fs.TXT)
            w = max(w, t.get_window_extent(r).width / fig.dpi * 25.4)
    plt.close(fig)
    return w + 1


def label_column(pg, b, xr, y0, fam_col):
    for i, (l, f) in enumerate(zip(b["labs"], b["fams"])):
        pg.text(xr, y0 + (i + 0.5) * ROW, SHORT.get(l, l), ha="right", va="center")
        a = pg.ax(xr + 0.8, y0 + i * ROW, 2.5, ROW)
        a.add_patch(Rectangle((0, 0), 1, 1, color=fam_col[f], lw=0)); a.set_axis_off()


def fam_breaks(b):
    return [i for i in range(1, len(b["fams"])) if b["fams"][i] != b["fams"][i - 1]]


def rows_axis(ax, b, line="#BBBBBB"):
    for k in fam_breaks(b):
        ax.axhline(k - 0.5, color=line, lw=0.6 if line != "white" else 1.2)
    ax.set_ylim(len(b["labs"]) - 0.5, -0.5); ax.set_yticks([])
    ax.spines["left"].set_visible(False)


def heat(pg, b, mat, x, y0, cmap, norm, xlabel):
    """Three classifier blocks of a cell type x threshold matrix; returns the axes."""
    axes = []
    for j, m in enumerate(METHODS):
        xj = x + j * (HW + HG)
        ax = pg.ax(xj, y0, HW, len(b["labs"]) * ROW)
        ax.imshow(mat[m].values, cmap=cmap, norm=norm, aspect="auto", interpolation="none")
        for k in fam_breaks(b):
            ax.axhline(k - 0.5, color="white", lw=1.2)
        ax.set_yticks([])
        ax.set_xticks([-0.5, len(CUTS) - 0.5])
        if j == 0:  # tick labels on the first classifier block only; the others share the scale
            ax.set_xticklabels(["0", f"{CUTS[-1]:g}"])
            tl = ax.get_xticklabels(); tl[0].set_ha("left"); tl[1].set_ha("right")
        else:
            ax.set_xticklabels([])
        ax.tick_params(axis="x", length=0, pad=2)
        for s in ax.spines.values():
            s.set_visible(False)
        hd = pg.ax(xj, y0 - 2.4, HW, 1.4)
        hd.add_patch(Rectangle((0, 0), 1, 1, color=fs.METHOD_COLORS[m], lw=0)); hd.set_axis_off()
        pg.text(xj + HW / 2, y0 - 3.2, fs.METHOD_NAMES[m].replace("scVI ", "scVI\n"),
                ha="center", va="bottom", linespacing=0.95)
        axes.append(ax)
    pg.text(x + HEAT_W / 2, y0 + len(b["labs"]) * ROW + 10, xlabel, ha="center", va="center",
            fontsize=fs.AX)
    return axes


def colorbar(pg, x, y, w, cmap, norm, title):
    pg.text(x, y, title, fontweight="bold", va="center")
    cax = pg.ax(x, y + 2.8, w, 2.6)
    cb = pg.fig.colorbar(mpl.cm.ScalarMappable(norm, cmap), cax=cax, orientation="horizontal",
                         ticks=[0, 0.5, 1])
    cb.ax.set_xticklabels(["0", "0.5", "1"]); cb.outline.set_linewidth(0.5)
    return y + 14


def family_legend(pg, x, y, blocks, fam_col, fam_order, step=4.4):
    used = set(blocks["Human"]["fams"]) | set(blocks["Mouse"]["fams"])
    pg.text(x, y, "Family", fontweight="bold", va="center")
    seen, k = set(), 0
    for f in fam_order:
        if f in used and fam_col[f] not in seen:
            seen.add(fam_col[f]); k += 1
            pg.swatch(x, y + step * k, fam_col[f])
            pg.text(x + 4.4, y + step * k, SHORT.get(f, f), va="center")
    return y + step * (k + 1)


def block_height(b):
    return HEAD + len(b["labs"]) * ROW + FOOT


UNK_CMAP, UNK_NORM = mpl.colormaps["Greys"], mpl.colors.Normalize(0, 1)
F1_CMAP, F1_NORM = mpl.colormaps["viridis"], mpl.colors.Normalize(0, 1)


# ---------------------------------------------------------------- Figure 3
def panel_e(pg, x, y, w, h, compact=False):
    """F1 against cells of the type per sample (from f1_vs_support), Figure S3E."""
    edges = np.array([1, 2, 4, 8, 16, 32, 64, 101])
    pts = pd.read_csv(PTS_IN, sep="\t")
    pts = pts[pts.method == "scvi_rf"]
    rho = pd.read_csv(RHO_IN, sep="\t")
    rho = rho[(rho.subsample_ref.astype(str) == "500") & (rho.predictor == "support")
              & (rho.method == "scvi_rf")].set_index("organism").rho
    c = fs.color("scVI RF", "classifier")
    ax = pg.ax(x, y, w, h)
    for k, (org, oname, ls) in enumerate([("homo_sapiens", "Human", "-"), ("mus_musculus", "Mouse", "--")]):
        g = pts[pts.organism == org]
        bi = np.digitize(g.support, edges) - 1
        r = np.array([(np.sqrt(edges[i] * (edges[i + 1] - 1)) * 1.05 ** (2 * k - 1), g.f1_score[bi == i].median(),
                       g.f1_score[bi == i].quantile(.25), g.f1_score[bi == i].quantile(.75))
                      for i in range(len(edges) - 1) if (bi == i).sum() >= 10])
        ax.fill_between(r[:, 0], r[:, 2], r[:, 3], color=c, alpha=0.15 if k == 0 else 0.3, lw=0)
        ax.plot(r[:, 0], r[:, 1], ls, marker="o", color=c, ms=3.5, lw=1.4,
                label=f"{oname} (ρ = {rho[org]:.2f})".replace("-", "−"))
    ax.set_xscale("log"); ax.set_xlim(0.8, 140)
    ax.set_xticks([1, 10, 100]); ax.set_xticklabels(["1", "10", "100"]); ax.minorticks_off()
    ax.set_ylim(0, 1.02); ax.set_yticks([0, 0.5, 1]); ax.set_yticklabels(["0", "0.5", "1"])
    ax.set_xlabel("Cells of the type\nin the sample")
    ax.set_ylabel("Subclass F1")
    if compact:  # narrow column: one-line axis titles, legend under the axes from the column's left edge
        ax.set_xlabel("Cells per\nsample", linespacing=0.95); ax.set_ylabel("F1")
        for t, org in zip(ax.get_legend_handles_labels()[0], ("Human", "Mouse")):
            t.set_label(t.get_label().replace(" (", " ").replace(")", ""))
        ax.legend(loc="upper left", bbox_to_anchor=(-7 / w, -0.85), title="scVI RF", alignment="left",
                  handlelength=1.7, handletextpad=0.3, borderaxespad=0, frameon=False)
    else:
        ax.legend(loc="upper left", bbox_to_anchor=(-0.42, -0.42), title="scVI RF", alignment="left",
                  handlelength=1.8)
    return ax, {"rho": {k: float(v) for k, v in rho.items()}}


G_MARKERS = ["o", "s", "^", "D", "v", "P", "X", "p"]


def type_styles(b, fam_col):
    """One (colour, marker) per cell type: the Figure 3 family hue, shaded dark to light within
    the family, with a different marker for each type of the family. Keyed by label, in row order."""
    out = {}
    for f in dict.fromkeys(b["fams"]):
        labs = [l for l, g in zip(b["labs"], b["fams"]) if g == f]
        base = np.array(mpl.colors.to_rgb(fam_col[f]))
        for i, l in enumerate(labs):
            t = 0.0 if len(labs) == 1 else -0.35 + 0.8 * i / (len(labs) - 1)  # <0 toward black, >0 toward white
            c = base * (1 + t) if t < 0 else base + (1 - base) * t
            out[l] = (mpl.colors.to_hex(np.clip(c, 0, 1)), G_MARKERS[i % len(G_MARKERS)])
    return out


def panel_g(pg, x, y, w, h, org, oname, show_y, b, fam_col, ly, LS=4.2):
    """Study-level F1 of each cell type against its median per-sample share, one organism, with a
    per-type colour/marker legend below (Figure S3G)."""
    d = pd.read_csv(PREV_IN, sep="\t")
    d = d[(d.organism == org) & (d.variant == "all")]
    r = pd.read_csv(PREV_RHO_IN, sep="\t")
    r = r[(r.organism == org) & (r.variant == "all") & (r.types == "all_types") & (r.predictor == "median_share")].iloc[0]
    ax = pg.ax(x, y, w, h)
    lx = np.log10(d.median_share.values)
    b1, b0 = np.polyfit(lx, d.f1.values, 1)
    n = len(lx); res = d.f1.values - (b0 + b1 * lx)
    se = np.sqrt((res ** 2).sum() / (n - 2))
    gx = np.linspace(lx.min(), lx.max(), 50)
    from scipy import stats
    band = stats.t.ppf(0.975, n - 2) * se * np.sqrt(1 / n + (gx - lx.mean()) ** 2 / ((lx - lx.mean()) ** 2).sum())
    ax.fill_between(10 ** gx, b0 + b1 * gx - band, b0 + b1 * gx + band, color="#888888", alpha=0.2, lw=0)
    ax.plot(10 ** gx, b0 + b1 * gx, "-", color="#444444", lw=1.2)
    sty = type_styles(b, fam_col)
    for q in d.itertuples():
        c, m = sty[q.label]
        ax.scatter(q.median_share, q.f1, s=34, color=c, marker=m, edgecolor="#333333", lw=0.4, zorder=3)
    ax.set_xscale("log"); ax.set_xlim(0.006, 1)
    ax.set_xticks([0.01, 0.1, 1]); ax.set_xticklabels(["0.01", "0.1", "1"]); ax.minorticks_off()
    ax.set_ylim(0, 1.02); ax.set_yticks([0, 0.5, 1])
    ax.set_yticklabels(["0", "0.5", "1"] if show_y else [])
    ax.set_xlabel("Median share of sample (log)")
    if show_y:
        ax.set_ylabel("Subclass F1")
    ax.set_title(f"{oname} (ρ = {r.rho:.2f}, {int(r.n_types)} types)", fontsize=fs.AX, fontweight="bold")
    # legend: two columns in Figure 3 row order
    labs = [l for l in b["labs"] if l in set(d.label)]
    nr = int(np.ceil(len(labs) / 2))
    la = pg.ax(x, ly - LS / 2, w, nr * LS)
    la.set_xlim(0, w); la.set_ylim(nr * LS, 0); la.set_axis_off()
    for i, l in enumerate(labs):
        cx, cy = (i // nr) * w / 2, (i % nr) * LS + LS / 2
        c, m = sty[l]
        la.scatter(cx + 1.8, cy, s=34, color=c, marker=m, edgecolor="#333333", lw=0.4, clip_on=False)
        pg.text(x + cx + 4.4, ly + (i % nr) * LS, SHORT.get(l, l), va="center")
    return ax, {"rho": float(r.rho), "p": float(r.p), "n_types": int(r.n_types)}, ly + nr * LS


def fig3(blocks, fam_col, fam_order):
    global HEAD
    HEAD = 18.0  # room for the organism title above the two-line classifier headers
    lw = label_width(blocks)
    xl = 1 + lw
    hx = xl + 4.5
    SW = 11.0
    sx = hx + HEAT_W + 4
    nx = sx + SW + 3.5
    NW = 10.0
    ux = nx + NW + 6.5
    right = ux + HEAT_W + 4.5
    hh, hm_ = block_height(blocks["Human"]), block_height(blocks["Mouse"])
    H = hh + hm_ + 2
    pg = Page(W, H)
    title_axes, sds, ys = [], [], {"Human": 0, "Mouse": hh + 2}
    for org, letters in (("Human", "AB"), ("Mouse", "CD")):
        b, y = blocks[org], ys[org]
        y0 = y + HEAD
        pg.text(6, y + 1.2, f"{org}, {len(b['studies'])} studies", va="top",
                fontweight="bold", fontsize=fs.AX)
        pg.letter(0, y + 0.5, letters[0])
        label_column(pg, b, xl, y0, fam_col)
        heat(pg, b, b["hm"], hx, y0, F1_CMAP, F1_NORM, "Threshold")
        s = spread(b, org); sds.append(s); s = s.set_index("label")
        ax = pg.ax(sx, y0, SW, len(b["labs"]) * ROW)
        for i, l in enumerate(b["labs"]):
            r = s.loc[l]
            if not np.isnan(r.study_sd_median):
                ax.plot([r.study_sd_min, r.study_sd_max], [i, i], color="black", lw=1.0)
                ax.scatter(r.study_sd_median, i, s=11, color="black", zorder=3)
            ax.scatter(r.setting_sd, i, s=13, marker="s", facecolor="white", edgecolor=SETTING_SD_COL,
                       lw=1.0, zorder=4)
        rows_axis(ax, b)
        ax.set_xlim(0, 0.5); ax.set_xticks([0, 0.4]); ax.set_xticklabels(["0", "0.4"])
        ax.set_xlabel("SD of F1", labelpad=2)
        pg.text(sx + SW / 2, y0 - 3.2, "Spread", ha="center", va="bottom")
        s["total_cells"] = b["cells"]; sds[-1] = s.reset_index()
        axn = pg.ax(nx, y0, NW, len(b["labs"]) * ROW)
        axn.barh(range(len(b["labs"])), b["cells"].values, height=0.7, color="#888888", lw=0)
        rows_axis(axn, b)
        axn.set_xscale("log"); axn.set_xlim(1, 1e5); axn.minorticks_off()
        axn.set_xticks([10, 1e4]); axn.set_xticklabels(["10", "10⁴"])
        pg.text(nx + NW / 2, y0 - 3.2, "Cells", ha="center", va="bottom")
        title_axes.append(ax)
        pg.letter(ux - 6, y + 0.5, letters[1])
        heat(pg, b, b["um"], ux, y0, UNK_CMAP, UNK_NORM, "Threshold")
    rx = right
    y = 3
    y = colorbar(pg, rx, y, W - rx - 3, F1_CMAP, F1_NORM, "Mean F1")
    y = colorbar(pg, rx, y, W - rx - 3, UNK_CMAP, UNK_NORM, "Fraction unknown")
    pg.text(rx, y, "Spread (SD of F1)", fontweight="bold", va="center")
    a = pg.ax(rx, y + 2.6, 6, 3.6); a.set_axis_off(); a.set_xlim(0, 1); a.set_ylim(0, 1)
    a.plot([0.05, 0.95], [0.5, 0.5], color="black", lw=1.0); a.scatter([0.5], [0.5], s=11, color="black")
    pg.text(rx + 7.5, y + 4.4, "among studies", va="center")
    a = pg.ax(rx, y + 7.0, 6, 3.6); a.set_axis_off(); a.set_xlim(0, 1); a.set_ylim(0, 1)
    a.scatter([0.5], [0.5], s=13, marker="s", facecolor="white", edgecolor=SETTING_SD_COL, lw=1.0)
    pg.text(rx + 7.5, y + 8.8, "among settings", va="center")
    family_legend(pg, rx, y + 16, blocks, fam_col, fam_order)
    return pg.fig, title_axes, {"sd_summary": pd.concat(sds)}, {}


# ---------------------------------------------------------------- Figure S3
def figS3(blocks, fam_col, fam_order):
    lw = label_width(blocks)
    xl = 1 + lw
    bx = xl + 4.5
    BW = 27.0
    cx = bx + BW + 13          # cells by study
    CW = 20.0
    ux = cx + CW + 7.5
    right = ux + HEAT_W + 4
    LS = 4.0                   # legend line spacing (mm)
    pal = pd.read_csv(fs.PALETTE_TSV, sep="\t")
    st_hex = list(pal[pal.level == "study"].hex)
    hh, hm_ = block_height(blocks["Human"]), block_height(blocks["Mouse"])
    GH = 118.0                 # bottom row: panel G (scatter, then a per-type legend)
    H = hh + hm_ + 2 + GH
    pg = Page(W, H)
    title_axes, decs, ys, stc = [], [], {"Human": 0, "Mouse": hh + 2}, {}
    for org, letters in (("Human", "ABC"), ("Mouse", "DEF")):
        b, y = blocks[org], ys[org]
        y0 = y + HEAD
        n = len(b["labs"])
        pg.text(6, y + 1.2, f"{org}, {len(b['studies'])} studies", va="top", fontweight="bold",
                fontsize=fs.AX)
        pg.letter(0, y + 0.5, letters[0])
        label_column(pg, b, xl, y0, fam_col)
        dec = decompose(b, org); decs.append(dec); dd = dec.set_index("label")
        ax = pg.ax(bx, y0, BW, n * ROW)
        for i, l in enumerate(b["labs"]):
            rr = dd.loc[l]
            if not rr.estimable:
                ax.text(0.02, i, "1 study", va="center", fontsize=fs.TXT, color="#555555")
            else:
                left = 0.0
                for k in FACTORS + ["resid"]:
                    v = max(rr[k], 0)
                    ax.barh(i, v, left=left, height=0.8, color=COMP[k][1], lw=0)
                    left += v
            ax.text(1.04, i, f"{rr.total_sd:.2f}", va="center", fontsize=fs.TXT,
                    transform=ax.get_yaxis_transform())
        pg.text(bx + BW * 1.04, y0 - 0.6, "Total\nSD", fontweight="bold", va="bottom", linespacing=0.95)
        rows_axis(ax, b, line="white")
        ax.set_xlim(0, 1); ax.set_xticks([0, 0.5, 1]); ax.set_xticklabels(["0", "0.5", "1"])
        ax.set_xlabel("Variance share", labelpad=2)
        title_axes.append(ax)
        # share of the type's cells from each study
        pg.letter(cx - 5, y + 0.5, letters[1])
        sc = {st: st_hex[k % len(st_hex)] for k, st in enumerate(b["studies"])}
        stc[org] = sc
        bs = b["by_study"].reindex(columns=b["studies"], fill_value=0)
        frac = bs.div(bs.sum(axis=1), axis=0)
        axc = pg.ax(cx, y0, CW, n * ROW)
        left = np.zeros(n)
        for st in b["studies"]:
            v = frac[st].values
            axc.barh(range(n), v, left=left, height=0.8, color=sc[st], lw=0.3, edgecolor="white")
            left += v
        rows_axis(axc, b, line="white")
        axc.set_xlim(0, 1); axc.set_xticks([0, 1]); axc.set_xticklabels(["0", "1"])
        axc.set_xlabel("Cell share", labelpad=2)
        pg.text(cx + CW / 2, y0 - 0.6, "Study", fontweight="bold", ha="center", va="bottom")
        title_axes.append(axc)
        pg.letter(ux - 5, y + 0.5, letters[2])
        heat(pg, b, b["um"], ux, y0, UNK_CMAP, UNK_NORM, "Threshold")
    rx = right
    # human block legends
    y = 3
    pg.text(rx, y, "Source of variance", fontweight="bold", va="center")
    for k, key in enumerate(FACTORS + ["resid"]):
        pg.swatch(rx, y + LS * (k + 1), COMP[key][1])
        pg.text(rx + 4.4, y + LS * (k + 1), COMP[key][0], va="center")
    y += LS * 7 + 2
    y = colorbar(pg, rx, y, W - rx - 3, UNK_CMAP, UNK_NORM, "Fraction unknown")
    y = family_legend(pg, rx, y, blocks, fam_col, fam_order, step=LS)
    y = study_legend(pg, rx, y + 1, "Human study", stc["Human"], LS)
    # mouse block: F1 vs cells, then mouse studies
    ym = ys["Mouse"]
    study_legend(pg, rx, ym + 3, "Mouse study", stc["Mouse"], LS)
    # bottom row: F1 against cells per sample, human and mouse, three classifiers
    yg = hh + hm_ + 2
    pg.letter(0, yg + 0.5, "G")
    extra = {"rho": {}}
    gw = (W - 22 - 8) / 2
    for k, (org, oname) in enumerate([("homo_sapiens", "Human"), ("mus_musculus", "Mouse")]):
        axg, rh, _ = panel_g(pg, 16 + k * (gw + 8), yg + 8, gw, 36, org, oname, show_y=(k == 0),
                             b=blocks[oname], fam_col=fam_col, ly=yg + 8 + 36 + 17)
        title_axes.append(axg); extra["rho"][oname] = rh
    return pg.fig, title_axes, {"variance_decomposition": pd.concat(decs)}, extra


def study_legend(pg, x, y, title, sc, step):
    pg.text(x, y, title, fontweight="bold", va="center")
    for k, (st, c) in enumerate(sc.items()):
        pg.swatch(x, y + step * (k + 1), c)
        pg.text(x + 4.4, y + step * (k + 1), st, va="center")
    return y + step * (len(sc) + 1)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("figure", choices=["fig3", "figS3"])
    a = ap.parse_args()
    blocks, fam_col, fam_order = load()
    fn = fig3 if a.figure == "fig3" else figS3
    fig, title_axes, tables, extra = fn(blocks, fam_col, fam_order)
    outs = {}
    for name, t in tables.items():
        p = os.path.join(HERE, f"{name}.tsv")
        t.to_csv(p, sep="\t", index=False, float_format="%.4f"); outs[p] = None
    rows = []
    for org, b in blocks.items():
        for kind, m in (("f1", b["hm"]), ("unknown_fraction", b["um"])):
            z = m.rename_axis(columns=["method", "cutoff"]).rename_axis(index="label").stack([0, 1], future_stack=True).rename("value").reset_index()
            z.insert(0, "organism", org); z.insert(1, "quantity", kind); rows.append(z)
    for name, t in (("celltype_heatmap", pd.concat(rows)),):
        p = os.path.join(HERE, f"{name}.tsv")
        t.to_csv(p, sep="\t", index=False, float_format="%.4f"); outs[p] = None
    png = os.path.join(HERE, f"{a.figure}.png")
    qa = fs.save(fig, png, qa_json=os.path.join(HERE, f"{a.figure}_layout_qa.json"), title_axes=title_axes)
    outs[png] = None
    outs = {p: sha256(p) for p in outs}
    ins = [F1_IN, UNK_IN, *MAPS.values(), fs.PALETTE_TSV, os.path.join(BPH, "figstyle.py")]
    if a.figure == "figS3":
        ins += [PREV_IN, PREV_RHO_IN]
    prep = json.load(open(os.path.join(HERE, "prep_manifest.json")))
    unk = json.load(open(os.path.join(HERE, "unknown_extract_manifest.json")))
    commit = subprocess.run(["git", "-C", HERE, "rev-parse", "--short=12", "HEAD"],
                            capture_output=True, text=True).stdout.strip()
    json.dump({"script": "celltype_study_variance/plot_figures.py", "figure": a.figure,
               "git_commit": commit, "data_version": "census 2024-07-01",
               "runs": "homo_sapiens_three_classifier_cmc_only, mus_musculus_split_taxonomy",
               "run_at": dt.datetime.now().astimezone().isoformat(timespec="seconds"),
               "label_results": prep["inputs"], "unknown_counts_source": unk["inputs"],
               "inputs": {p: sha256(p) for p in ins}, "outputs": outs,
               "size_mm": [qa["width_mm"], qa["height_mm"]], **extra},
              open(os.path.join(HERE, f"manifest_{a.figure}.json"), "w"), indent=1)
    print(png, qa["width_mm"], "x", qa["height_mm"], "mm")


if __name__ == "__main__":
    main()
