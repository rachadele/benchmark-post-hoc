#!/usr/bin/env python3
"""2026-12-13 (Rachel: "you can relax the study rule", task fig_relax_studies): the highlight no longer needs the
pair above the floor in 2 or more studies. A row is highlighted when its mean confusion s is above the floor and merging
lowers no member's F1 (a member without F1, i.e. without author labels, cannot be checked and counts as not lowered).

Fixed path (manuscript-server for Rachel, 2026-12-11: one figure path per figure, overwritten on every redraw;
git keeps the history).

2026-12-11 (Rachel: "also f1 first, second, merged"): the F1 first, F1 second and F1 merged text columns right of
B are no longer drawn or captioned; gridspec 5 -> 4 columns, width 1.85 -> 1.55 FULL_W.

2026-12-11 (Rachel: "i dont want those columns ... anymore, its getting too messy"): the Studies, Samples and Cells
columns are no longer drawn or captioned; figure narrowed so no gap remains on the right (right=0.95, width 2.2 -> 1.85 FULL_W). The support
values are still written to merge_rule_human_support.tsv.

2026-12-11 (Rachel: "we don't need all the stuff about greater or less than two studies ... just write the support
across queries and total cell count on the side"): one circle marker for every pair in A (no diamonds, no 2-study
legend entries); three text columns at the far right give each pair's support under the deployed whole_cortex
reference: Studies and Samples with author cells of either type, Cells = author cells of both types summed
(../counts_scvi_rf_500.tsv.gz filtered to reference == whole_cortex). Values in merge_rule_human_support.tsv.
Same day (manuscript-server for Rachel): F1 values of panel B as numbers. Inline labels collide where the dots and
the merged bar sit within 0.01, so they are three text columns right of B (first type, second type, merged).

Copied from ../noise_floor_family/v8/merge_rule_human.py.

v8 (Rachel, 2026-12-11: "remake the figure and order by F1"): copied from ../v7. Inside each family block the
rows are sorted by the lower of the two types' deployed F1, ascending from the top (worst-classified pair on top),
ties broken by the merged-label F1; family blocks, sidebar, legend and panel D unchanged.

v7 (Rachel, 2026-12-10, unattended task, with changes relayed by manuscript-server): copied from ../v6.

Panel D is now agreement with the PUBLISHED PsychENCODE DE tables (Emani et al., source_data/DEGs; Schizophrenia,
Bipolar, ASD, Aging), read from ../../merged_de/published_agreement.tsv (published_agreement.py; statistic and gene
matching as Figure S10, compare_de_results.py). Dots: each type's own pooled 10-cohort DE against its author types'
published tables; black bar: the merged pooled DE (summed pseudobulks, merged_de.py) against an equal-weight Stouffer
combination of all members' published Wald z (a derived reference). Both use the contrasts where every member has a
published table; rows where a member has none get no bar, rows where no member has one are blank.
The four-way vascular row of v6 is removed (its numbers stay in the tables). Panel C is unchanged (matched cohort
pairs); panel_c_values.tsv adds the all-pairs values from ../../de_reproducibility/reproducibility_by_type.tsv.

v5: panel C, DE reproducibility between cohort pairs. v4: family names beside the sidebar. v3: sidebar by family.
Reads cached tables only. Run: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python -I merge_rule_human.py
"""
import datetime as dt
import hashlib
import importlib.util
import json
import os

import matplotlib.transforms as mtransforms
import numpy as np
from matplotlib.patches import Patch, Rectangle
import pandas as pd

V8 = os.path.dirname(os.path.abspath(__file__))  # merge_rule/figure: outputs
MR = os.path.dirname(V8)  # merge_rule
HERE = os.path.join(MR, "noise_floor_family")  # cached tables
DR = os.path.join(MR, "de_reproducibility")
PE = "/space/grp/rschwartz/rschwartz/psychENCODE-reanalysis"
PUBT = os.path.join(MR, "merged_de", "published_agreement.tsv")
REPRO_ALL = os.path.join(DR, "reproducibility_by_type.tsv")
COUNTS = os.path.join(MR, "counts_scvi_rf_500.tsv.gz")
DEPLOYED = "whole_cortex"

_spec = importlib.util.spec_from_file_location("nff", f"{HERE}/noise_floor_family.py")
nff = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(nff)
fs, plt, Line2D = nff.fs, nff.plt, nff.Line2D
FAMPAL, FAMSHORT, FALLBACK, FLOOR, LINE, short = nff.FAMPAL, nff.FAMSHORT, nff.FALLBACK, nff.FLOOR, nff.LINE, nff.short

# 2026-12-13 (Rachel: "doesn't look any bigger?"): the figure was 14 in wide, so 12 pt text was small on screen.
# Now 10 in wide (3000 px at 300 dpi), ~0.4 in per row, text 14/16/18 pt, larger markers (task fig_confusion_bigger2).
T, A, L = 14, 16, 18  # text; axis titles, family names, legend; panel letters (pt at the saved size, dpi 300)
S_DOT, S_BAR, LW_BAR, S_FLOOR, LW_CI = 160, 350, 3.5, 50, 2.5  # scatter sizes (pt^2) and line widths
# Rows the rule merges (pooled confusion s above the floor, no study minimum since 2026-12-13, and merged F1 >=
# every member's F1) get a light grey band across all panels and a bold label.
HL = "#E4E4E4"
HL_LAB = "Merged by the rule (above the noise floor, no F1 lost)"
fs.TXT, fs.AX, fs.LET = T, A, L  # check_layout floors and panel letter size
plt.rcParams.update({"font.size": T, "xtick.labelsize": T, "ytick.labelsize": T, "axes.labelsize": A,
                     "legend.fontsize": A, "legend.title_fontsize": A, "axes.linewidth": 1.0})


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def support(counts, show):
    """Per pair, under the deployed reference only (the count table holds 11 references): studies and samples with
    author cells of either type, and the summed author cells of both types."""
    c = counts[counts.reference == DEPLOYED]
    rows = []
    for r in show.itertuples():
        m = c[c.author_subclass.isin([r.A, r.B])]
        rows.append(dict(A=r.A, B=r.B, studies=m.study.nunique(), samples=m["query"].nunique(), cells=int(m.n.sum())))
    sp = pd.DataFrame(rows)
    assert (sp.studies.values == show.studies_with_data.values).all(), "studies differ from candidates.tsv"
    return sp


def label_blocks(fig, ax, tr, blocks, x_strip=0.012, w_strip=0.018):
    """As v4/v5: write each family name beside its sidebar block; assert no overlap with tick labels or clipping."""
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    ticks = [t.get_window_extent(r) for t in ax.get_yticklabels() if t.get_text()]
    fbox = fig.bbox
    placed = []
    for name, lo, hi in blocks:
        ylo, yhi = tr.transform((0, lo - 0.42))[1], tr.transform((0, hi + 0.42))[1]
        t = fig.text(x_strip + w_strip + 0.006, (lo + hi) / 2, name, transform=tr, rotation=90, ha="left",
                     va="center", color="#333333", fontsize=A)
        bb = t.get_window_extent(r)
        if bb.height > (yhi - ylo) or any(bb.overlaps(k) for k in ticks):
            t.remove()
            t = fig.text(x_strip, lo - 0.5, name, transform=tr, ha="left", va="top", color="#333333", fontsize=A)
            bb = t.get_window_extent(r)
        assert not any(bb.overlaps(k) for k in ticks), f"family label {name} overlaps a tick label"
        assert not any(bb.overlaps(p) for p in placed), f"family label {name} overlaps another family label"
        assert bb.x0 >= fbox.x0 and bb.x1 <= fbox.x1 and bb.y0 >= fbox.y0 and bb.y1 <= fbox.y1, f"{name} clipped"
        placed.append(bb)
    return placed


def figure(ad, top5, cand, X99, ptab, groups, nde, mvm, f1g, pubt, counts):
    out, capf = f"{V8}/merge_rule_human.png", f"{V8}/merge_rule_human.md"
    show = cand[(cand.s >= 0.5 * X99) | cand.above_floor_2plus].copy()
    famorder = [f for f in FAMSHORT if f in set(show.family_A)]
    f1d = f1g[f1g.setting == "deployed"].set_index("group").f1
    # row 0 is at the bottom: first family on top; inside a family, lowest member F1 on top (merged F1 breaks ties)
    show["f1_lower"] = show[["f1_A", "f1_B"]].min(axis=1)
    show = pd.concat([show[show.family_A == f].sort_values(["f1_lower", "f1_merged"], ascending=False)
                      for f in famorder[::-1]]).reset_index(drop=True)
    show["four"] = False
    show["merged_by_rule"] = (show.s > X99) & (show.f1_merged >= show[["f1_A", "f1_B"]].max(axis=1))
    sp = support(counts, show)
    pairs = show[~show.four]
    types = []
    for f in famorder:
        for r in pairs[pairs.family_A == f].iloc[::-1].itertuples():  # top to bottom, as drawn
            for t, v in ((r.A, r.f1_A), (r.B, r.f1_B)):
                if pd.notna(v) and t not in types:
                    types.append(t)
    tcol = {t: (FALLBACK[t], "fallback") if t in FALLBACK else (fs.color(t, "class"), "palette") for t in types}
    for f in famorder:
        cs = [tcol[t][0] for t in types if t in set(pairs[pairs.family_A == f][["A", "B"]].values.ravel())]
        assert len(cs) == len(set(cs)), f"repeated colour within {f}"

    def members(r):
        return [r.A, r.B]

    def rowlabel(r):
        return f"{short(r.A)} – {short(r.B)}"

    W, ROW, BOT, TOP, LEFT, RIGHT = 10.0, 0.4, 3.5, 0.4, 2.3, 0.62  # inches
    y0 = -1.8
    units = (len(show) + 1.0) - (y0 - 2.1)
    H = BOT + TOP + ROW * units
    fig = plt.figure(figsize=(W, H))
    gsp = fig.add_gridspec(1, 4, width_ratios=[1.3, 1, 1.05, 1.05], left=LEFT / W, right=1 - RIGHT / W, bottom=BOT / H,
                           top=1 - TOP / H, wspace=0.42)
    ax, bx, cx, dx = (fig.add_subplot(gsp[i]) for i in range(4))
    rng = np.random.default_rng(0)
    v = 100 * ad.s.values
    ax.boxplot([v], positions=[y0], vert=False, widths=0.9, showfliers=False, medianprops=dict(color="black"),
               boxprops=dict(color="#555555"), whiskerprops=dict(color="#555555"), capprops=dict(color="#555555"))
    jit = pd.Series(rng.uniform(-0.35, 0.35, len(v)), index=ad.index)
    ax.scatter(v, y0 + jit.values, s=S_FLOOR, c=FLOOR, alpha=0.55, lw=0, zorder=3)
    out_pairs = top5[top5.s >= X99].head(3)
    place = [("left", "top", -0.55, None), ("left", "bottom", 0.5, None), ("left", "top", -1.3, 100 * X99)]  # third label below the second, right of the line
    for (ha, va, dy, xl), r in zip(place, out_pairs.itertuples()):
        i = ad.index[(ad.A == r.A) & (ad.B == r.B)].item()
        ax.scatter(100 * r.s, y0 + jit[i], s=80, c="black", lw=0, zorder=4)
        ax.annotate(f"{short(r.A)}–{short(r.B)}", (100 * r.s if xl is None else xl, y0 + dy),
                    xytext=(4 if xl is not None else -2, 0), textcoords="offset points", ha=ha, va=va, zorder=5)
    for k, r in enumerate(show.itertuples()):
        if r.four:  # no confusion value for the four-way row
            continue
        col = fs.color(FAMPAL[r.family_A], "family")
        ax.plot([100 * r.ci_lo, 100 * r.ci_hi], [k, k], color=col, lw=LW_CI)
        ax.scatter(100 * r.s, k, s=S_DOT, color=col, zorder=4, marker="o", edgecolor="white", lw=1.0)
    tr = mtransforms.blended_transform_factory(fig.transFigure, ax.transData)
    for f in famorder:
        ks = show.index[show.family_A == f]
        fig.add_artist(Rectangle((0.012, ks.min() - 0.42), 0.014, ks.max() - ks.min() + 0.84, transform=tr,
                                 color=fs.color(FAMPAL[f], "family"), lw=0, clip_on=False))
    ax.axvline(100 * X99, color=LINE, lw=1.5, ls="--", zorder=1)
    ax.annotate(f"Noise floor {100 * X99:.1f}%", (100 * X99, len(show) - 0.3), xytext=(5, 0),
                textcoords="offset points", color=LINE, va="bottom", ha="left")
    for k in show.index[show.merged_by_rule]:  # band behind the whole row, from the labels to the right edge
        fig.add_artist(Rectangle((0.068, k - 0.5), 0.927, 1.0, transform=tr, color=HL, lw=0, zorder=-1))
    ax.set_xscale("symlog", linthresh=1)
    ax.set_xlim(-0.8, 150)
    ax.set_xticks([0, 1, 10, 100], ["0", "1", "10", "100"])
    ax.set_yticks(list(range(len(show))) + [y0], [rowlabel(r) for r in show.itertuples()]
                  + [f"Pairs that should\nbe distinct ({len(ad)})"])
    ax.set_ylim(y0 - 2.1, len(show) + 1.0)
    for t, hl in zip(ax.get_yticklabels(), list(show.merged_by_rule) + [False]):
        t.set_fontweight("bold" if hl else "normal")
    ax.set_xlabel("Confusion, larger\ndirection (%)")

    def dots(axis, k, vals, merged):
        """grey line through the dots and the merged value; one dot per type; black bar if merged is not NaN"""
        xs = [x for _, x in vals if pd.notna(x)] + ([merged] if pd.notna(merged) else [])
        if not xs:
            return
        axis.plot([min(xs), max(xs)], [k, k], color="#BDBDBD", lw=1.5, zorder=1)
        for t, x in vals:
            if pd.notna(x):
                axis.scatter(x, k, s=S_DOT, facecolor=tcol[t][0], edgecolor="#333333", lw=1.0, zorder=2)
        if pd.notna(merged):
            axis.scatter(merged, k, s=S_BAR, color="black", marker="|", zorder=3, lw=LW_BAR)

    for k, r in enumerate(show.itertuples()):
        vals = [(r.A, r.f1_A), (r.B, r.f1_B)]
        dots(bx, k, vals, r.f1_merged)
    lo = min(0.4, np.floor(10 * np.nanmin(pairs[["f1_A", "f1_B", "f1_merged"]].values)) / 10)
    bx.set_xlim(lo - 0.05, 1.04)
    bx.set_xlabel("Deployed F1")

    # C: DE reproducibility (mean Spearman rho of moderated t between cohort pairs), matched cohort pairs
    mvi = mvm.set_index("merge")
    crow = []
    for k, r in enumerate(show.itertuples()):
        mem = [short(t) for t in members(r)]
        key = next((m for m in mvi.index if set(mvi.loc[m, "members"].split(" + ")) == set(mem)
                                              and not m.startswith("Vascular")), None)
        assert key is not None, f"no reproducibility row for {mem}"
        d = mvi.loc[key]
        n = int(d.n_matched_pairs)
        vs = [d[f"rho_{m}"] if n else np.nan for m in mem]
        vm = d.rho_merged if n else np.nan
        crow.append((" + ".join(mem), key, n, *(vs + [np.nan] * (4 - len(vs))), vm))
        if not n:
            continue
        dots(cx, k, list(zip(members(r), vs)), vm)
        cx.annotate(f"{n}", (1.0, k), xycoords=("axes fraction", "data"), xytext=(2, 0),
                    textcoords="offset points", va="center", ha="left", color="#555555")
    cv = np.array([x for c in crow for x in c[3:]], dtype=float)
    cx.set_xlim(max(0, np.floor(20 * np.nanmin(cv)) / 20 - 0.03), np.ceil(20 * np.nanmax(cv)) / 20 + 0.02)
    cx.set_xlabel("Reproducibility\nof DE (ρ)")
    cx.xaxis.label.set_x(0.38)  # nudged left of centre so it clears the D axis title
    cx.annotate("Cohort\npairs", (1.0, len(show) - 0.3), xycoords=("axes fraction", "data"), xytext=(2, 0),
                textcoords="offset points", va="bottom", ha="left", color="#555555")

    # D: agreement with the published DE tables (dots: each type; bar: merged DE vs combined published z)
    pt = {frozenset((q.member_1, q.member_2)): q for q in pubt.itertuples() if pd.isna(q.member_3)}
    drow = []
    for k, r in enumerate(show.itertuples()):
        q = pt[frozenset((short(r.A), short(r.B)))]
        order = [q.member_1, q.member_2]
        vals = [(t, getattr(q, f"sep_{order.index(short(t)) + 1}")) for t in (r.A, r.B)]
        vm = q.merged_vs_combined
        nc = int(q.n_contrasts) if pd.notna(q.n_contrasts) else max(int(q.n_contrasts_1), int(q.n_contrasts_2))
        drow.append((rowlabel(r), vals[0][1], vals[1][1], vm, nc, q.published_contrasts_all_members
                     if isinstance(q.published_contrasts_all_members, str) else ""))
        if all(pd.isna(x) for _, x in vals):
            continue
        dots(dx, k, vals, vm)
        dx.annotate(f"{nc}", (1.0, k), xycoords=("axes fraction", "data"), xytext=(2, 0),
                    textcoords="offset points", va="center", ha="left", color="#555555")
    dv = np.array([x for c in drow for x in c[1:4]], dtype=float)
    dx.set_xlim(max(0, np.floor(10 * np.nanmin(dv)) / 10 - 0.03), np.ceil(10 * np.nanmax(dv)) / 10 + 0.02)
    dx.set_xlabel("Agreement with\npublished DE (pooled)")
    dx.xaxis.label.set_x(0.53)
    dx.annotate("Con-\ntrasts", (1.0, len(show) - 0.3), xycoords=("axes fraction", "data"), xytext=(2, 0),
                textcoords="offset points", va="bottom", ha="left", color="#555555")

    for a in (ax, bx, cx, dx):
        a.patch.set_visible(False)  # so the row bands and right-hand labels are not covered
    for a in (bx, cx, dx):
        a.set_ylim(ax.get_ylim())
        a.set_yticks([])
        a.spines["left"].set_visible(False)

    h = [Line2D([], [], color=FLOOR, marker="o", ls="", ms=S_FLOOR ** 0.5),
         Line2D([], [], color="#555555", marker="o", ls="", ms=S_DOT ** 0.5),
         Line2D([], [], color="black", marker="|", ls="", ms=S_BAR ** 0.5, mew=LW_BAR)]
    labs = ["Pair that should be distinct", "Candidate pair (colour: family)", "If merged (B, C, D)"]
    fig.legend([Patch(facecolor=HL, edgecolor="none")], [HL_LAB], loc="lower center", bbox_to_anchor=(0.5, 2.1 / H),
               borderaxespad=0, frameon=False, handletextpad=0.4)
    fig.legend(h, labs, loc="lower center", ncol=2, bbox_to_anchor=(0.5, 1.4 / H), handletextpad=0.3,
               columnspacing=1.0, borderaxespad=0, frameon=False)
    ht = [Line2D([], [], marker="o", ls="", ms=S_DOT ** 0.5, mfc=tcol[t][0], mec="#333333", mew=1.0) for t in types]
    fig.legend(ht, [short(t) for t in types], loc="lower center", ncol=6, bbox_to_anchor=(0.5, 0.03 / H),
               handletextpad=0.1, columnspacing=0.6, borderaxespad=0, frameon=False,
               title="Each type (B, C, D), coloured by cell type")
    label_blocks(fig, ax, tr, [(FAMSHORT[f], show.index[show.family_A == f].min(),
                                show.index[show.family_A == f].max()) for f in famorder], w_strip=0.014)
    rr = fig.canvas.get_renderer()
    strip_x1 = fig.transFigure.transform((0.012 + 0.014, 0))[0]
    for t in ax.get_yticklabels():
        assert t.get_window_extent(rr).x0 > strip_x1 + 2, f"tick label {t.get_text()!r} overlaps the sidebar"
    fs.letter(fig, 0.05, H - 0.05, "A")
    for a, L in ((bx, "B"), (cx, "C"), (dx, "D")):
        fs.letter(fig, W * (a.get_position().x0 + 0.005), H - 0.05, L)
    fig.canvas.draw()
    rr = fig.canvas.get_renderer()
    stexts = [t for t in fig.texts if t.get_transform() is tr and t.get_rotation() == 0
              and t.get_position()[1] >= 0]
    sboxes = [t.get_window_extent(rr) for t in stexts]
    dright = [t.get_window_extent(rr) for t in dx.texts]
    for i, b in enumerate(sboxes):
        assert b.x1 <= fig.bbox.x1, f"support text {stexts[i].get_text()!r} clipped"
        assert not any(b.overlaps(o) for j, o in enumerate(sboxes) if j != i), f"{stexts[i].get_text()!r} overlaps {[stexts[j].get_text() for j, o in enumerate(sboxes) if j != i and b.overlaps(o)]}"
        assert not any(b.overlaps(o) for o in dright), f"{stexts[i].get_text()!r} overlaps panel D numbers"
    assert all(b.x1 <= fig.bbox.x1 for b in dright), "panel D numbers clipped"
    fs.save(fig, out, qa_json=f"{V8}/merge_rule_human_qa.json", dpi=300)

    p = ptab.set_index(["floor_set", "statistic"]).value
    words = "zero one two three four five six seven eight nine ten".split()
    npass = int(pairs.above_floor_2plus.sum())
    outs = ", ".join(f"{short(r.A)}–{short(r.B)}" for r in out_pairs.itertuples())
    cr = pd.DataFrame([c for c in crow if c[2]], columns=["m", "k", "n", "a", "b", "c", "d", "rm"])
    gain = cr.rm - cr[["a", "b"]].max(axis=1)
    nodata = [c[0].replace(" + ", "–") for c in crow if not c[2]]
    dd = pd.DataFrame(drow, columns=["row", "a", "b", "m", "n", "contrasts"])
    both = dd[dd.m.notna()]
    dgain = both.m - both[["a", "b"]].max(axis=1)
    one = dd[dd.m.isna() & (dd.a.notna() | dd.b.notna())].row.tolist()
    none = dd[dd.a.isna() & dd.b.isna()].row.tolist()
    better = both[dgain > 0].row.tolist()
    cap = f"""# merge_rule_human.png

![](merge_rule_human.png)

**What it is.** Panel A shows the confusion between the two types of each candidate pair (types that share a family_cell_type in the pipeline rename table; larger of the two directions, averaged per sample, then per study, then across studies; line: 95% bootstrap interval over samples; colour: family, also shown as the sidebar left of the labels, where rows of one family form a block named beside it; inside each block, rows run from the lowest to the highest deployed F1 of the weaker type, ties broken by the F1 if merged) above the {len(ad)} pairs of types from different families, which should be distinct (grey). Panel B shows deployed F1 for each type (dots coloured by cell type) and if merged (black bar); deployed whole-cortex reference only. Panel C shows how reproducible PsychENCODE DE is between cohort pairs for each type and the merged type (Spearman ρ of per-cohort limma moderated t between two cohorts, averaged per contrast and then over age, sex and disorder contrasts), on the matched cohort pairs only, where both types and the merged type were fitted (number at right); the values over all cohort pairs of each type are in `merge_rule_human_panel_c.tsv`. Panel D shows how well the DE of each type, with all ten cohorts pooled into one limma-voom fit, agrees with the published PsychENCODE DE tables (Emani et al.) of the matching author types: Spearman ρ of the signed Wald statistic (log2 fold change / standard error; for our limma fits this is the moderated t), on the genes in both tables, averaged over the author types of the type and over the published contrasts (schizophrenia, bipolar disorder, autism and aging) where both types of the pair have a table (number at right). The black bar is the merged type: its pooled DE (members' pseudobulks summed per donor) against a combined published statistic, the sum of the members' published Wald z over all their author types divided by the square root of their number (an equal-weight Stouffer combination, derived by us, on genes in every table). The published tables have no PC, SMC, VLMC, L5 ET, PAX6, Erythroid, Myeloid or T Cell, and Endo only for autism.

**How to read it.** The dashed line is the noise floor ({100 * X99:.1f}%), the 99th percentile of confusion among pairs that should be distinct ({100 * p[('without one-study pairs', 'p99')]:.1f}% without pairs whose confusion comes from one study; p95 {100 * p[('all assumed distinct', 'p95')]:.2f}%). Black named dots are the floor pairs at or above the line ({outs or 'none'}). The x axis of A is linear below 1% and logarithmic above. A grey band and bold label mark the rows the rule merges (confusion above the floor and no member's F1 lower if merged; a type without F1, having no author labels, cannot be checked and counts as not lowered): {', '.join(rowlabel(r) for r in show[show.merged_by_rule].itertuples())}. In D, a bar right of both dots means the merged DE matches the combined published DE better than either type matches its own published DE.

**What it shows.** {words[npass].capitalize() if npass <= 10 else npass} candidate pairs met the merge rule; pooling them would give {nde} DE types (today 18): {"; ".join(" + ".join(short(t) for t in g) for g in groups) or "none"}. In C, DE reproducibility was low for every type of the pairs (ρ {cr[['a', 'b']].min().min():.2f} to {cr[['a', 'b']].max().max():.2f}); the merged type differed from the more reproducible of its two types by {gain.min():+.2f} to {gain.max():+.2f}. {' and '.join(nodata)} have no value in C (fewer than ten donors with ten or more cells in two cohorts). In D, {words[len(both)] if len(both) <= 10 else len(both)} pairs had published tables for both types; the merged DE differed from the better type by {dgain.min():+.2f} to {dgain.max():+.2f} ({"higher for " + ", ".join(better) if better else "never higher"}). {", ".join(one)} have a published table for one type only and no bar; {", ".join(none)} have none and are blank.

Source: `merge_rule_human.py`; tables in `../noise_floor_family` (written by `noise_floor_family.py`; row values in `f1_by_pair_ordered.tsv`), `../f1_groups.tsv`, `../de_reproducibility/merge_vs_members.tsv` and `reproducibility_by_type.tsv` (written by `summarize_reproducibility.py`), `../merged_de/published_agreement.tsv` (written by `published_agreement.py` from the pooled DE of `merged_de.py`). Panel values: `merge_rule_human_panel_c.tsv`, `merge_rule_human_panel_d.tsv`; per-pair support (not drawn): `merge_rule_human_support.tsv` (from `../counts_scvi_rf_500.tsv.gz`, reference whole_cortex). Colours: `benchmark-post-hoc/manuscript_palette.tsv` (family level in A; class level in B to D, with fallback colours listed in the script for {", ".join(short(t) for t in types if tcol[t][1] == "fallback")}).
"""
    open(capf, "w").write(cap)
    return out, capf, crow, drow, sp


def main():
    started = dt.datetime.now().astimezone().isoformat(timespec="seconds")
    ins = {k: f"{HERE}/{k}" for k in ("assumed_distinct_pairs.tsv", "top5_assumed_distinct.tsv", "candidates.tsv",
                                      "floor.tsv", "de_types.tsv")}
    ad = pd.read_csv(ins["assumed_distinct_pairs.tsv"], sep="\t")
    top5 = pd.read_csv(ins["top5_assumed_distinct.tsv"], sep="\t")
    cand = pd.read_csv(ins["candidates.tsv"], sep="\t")
    ptab = pd.read_csv(ins["floor.tsv"], sep="\t")
    X99 = ptab.query("floor_set == 'all assumed distinct' and statistic == 'p99'").value.item()
    de = pd.read_csv(ins["de_types.tsv"], sep="\t")
    r = de[de.rule.str.startswith("family floor p99")].iloc[0]
    groups = [g.split(" + ") for g in r.groups.split("; ")] if r.groups != "none" else []
    ins["merge_vs_members.tsv"] = f"{DR}/merge_vs_members.tsv"
    ins["reproducibility_by_type.tsv"] = REPRO_ALL
    ins["f1_groups.tsv"] = f"{MR}/f1_groups.tsv"
    ins["published_agreement.tsv"] = PUBT
    mvm = pd.read_csv(ins["merge_vs_members.tsv"], sep="\t")
    f1g = pd.read_csv(ins["f1_groups.tsv"], sep="\t")
    pubt = pd.read_csv(PUBT, sep="\t")
    ins["counts_scvi_rf_500.tsv.gz"] = COUNTS
    counts = pd.read_csv(COUNTS, sep="\t", usecols=["study", "query", "reference", "author_subclass", "n"])
    png, cap, crow, drow, sp = figure(ad, top5, cand, X99, ptab, groups, int(r.n_de_types), mvm, f1g, pubt, counts)
    sp.to_csv(f"{V8}/merge_rule_human_support.tsv", sep="\t", index=False)
    allp = pd.read_csv(REPRO_ALL, sep="\t").set_index("unit")
    cv = pd.DataFrame(crow, columns=["row", "merge_vs_members_row", "matched_cohort_pairs", "rho_1", "rho_2", "rho_3",
                                     "rho_4", "rho_merged"]).drop(columns=["rho_3", "rho_4"])
    mem = cv.merge_vs_members_row.str.split(" + ", regex=False)
    cv["rho_all_pairs_1"] = [allp.reproducibility.get(m[0]) for m in mem]
    cv["rho_all_pairs_2"] = [allp.reproducibility.get(m[1]) for m in mem]
    cv["rho_all_pairs_merged"] = [allp.reproducibility.get(k) for k in cv.merge_vs_members_row]
    cv["n_cohort_pairs_merged_all"] = [allp.n_cohort_pairs.get(k) for k in cv.merge_vs_members_row]
    cv.to_csv(f"{V8}/merge_rule_human_panel_c.tsv", sep="\t", index=False, float_format="%.4f")
    pd.DataFrame(drow, columns=["row", "published_1", "published_2", "merged_vs_combined_published", "n_contrasts",
                                "contrasts"]).to_csv(f"{V8}/merge_rule_human_panel_d.tsv", sep="\t", index=False,
                                                     float_format="%.4f")
    outs = (png, cap, f"{V8}/merge_rule_human_panel_c.tsv", f"{V8}/merge_rule_human_panel_d.tsv", f"{V8}/merge_rule_human_qa.json",
            f"{V8}/merge_rule_human_support.tsv")
    json.dump({"script": os.path.abspath(__file__), "script_sha256": sha(os.path.abspath(__file__)),
               "reused_code": {nff.__file__: sha(nff.__file__)},
               "data_version": "census 2024-07-01; human; scvi_rf; ref_500; cutoff 0; deployed whole_cortex; "
                               "relabel_2026-11-20 scoring; tables from ../manifest.json; panel D: Emani et al. "
                               "published DEGs vs PsychENCODE 10-cohort limma-voom on sc-annotation-pipeline v2.2.0 "
                               "subclass pseudobulks (results_v2.2.0_limma_10cohort_2026-12), merges by summed pseudobulks",
               "palette_sha256": sha(fs.PALETTE_TSV),
               "inputs_sha256": {p: sha(p) for p in ins.values()},
               "inputs_mtime": {p: dt.datetime.fromtimestamp(os.path.getmtime(p)).astimezone().isoformat()
                                for p in ins.values()},
               "outputs_sha256": {p: sha(p) for p in outs},
               "started": started, "finished": dt.datetime.now().astimezone().isoformat(timespec="seconds")},
              open(f"{V8}/merge_rule_human_manifest.json", "w"), indent=1)
    print(open(cap).read())


if __name__ == "__main__":
    main()
