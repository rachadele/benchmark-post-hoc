#!/usr/bin/env python3
"""2026-12-13 (Rachel: "you can relax the study rule", task fig_relax_studies): the highlight no longer needs the
pair above the floor in 2 or more studies. A row is highlighted when its mean confusion s is above the floor and merging
lowers no member's F1 (a member without F1, i.e. without author labels, cannot be checked and counts as not lowered).

2026-12-13 (Rachel: "it's not in the figure", task fig_mouse_allpairs): the filter
`cand.testable & (cand.human_match | (cand.s >= 0.5 * X))` is gone. `testable` required author cells in 2 or more
studies, so it kept only Endo-PC, Endo-SMC, Endo-VLMC and Micro-Macro. Panel A now shows every same-family pair whose
confusion is defined (author cells of at least one of the two types in at least one study; 40 pairs). Pairs at 0% in
every study are collapsed into one grey line per family; a grey Studies column right of A gives studies_with_data.
The highlight rule is unchanged.

Fixed path (manuscript-server for Rachel, 2026-12-11: one figure path per figure, overwritten on every redraw;
git keeps the history).

2026-12-11 (Rachel: "also f1 first, second, merged"): the F1 first, F1 second and F1 merged text columns right of
B are no longer drawn or captioned; gridspec 3 -> 2 columns, width 1.4 -> 1.1 FULL_W.

2026-12-11 (Rachel: "i dont want those columns ... anymore, its getting too messy"): the Studies, Samples and Cells
columns are no longer drawn or captioned; figure narrowed so no gap remains on the right (right=0.97, width 1.7 -> 1.4 FULL_W). The support
values are still written to merge_rule_mouse_support.tsv.

2026-12-11 (Rachel: "we don't need all the stuff about greater or less than two studies ... just write the support
across queries and total cell count on the side"; and, via manuscript-server, "add the numbers" for F1): one circle
marker for every pair in A (no diamonds, no 2-study legend entries); right of B, three columns give the F1 values of B
(first type, second type, merged); at the far right, Studies and Samples with author cells of either type and Cells =
author cells of both types summed, deployed whole_cortex only (counts_mouse_scvi_rf_500.tsv.gz filtered to
reference == whole_cortex). Values in merge_rule_mouse_support.tsv.

Copied from ../../merge_rule_mouse/fig/v5/merge_rule_mouse.py.

v5 (Rachel, 2026-12-11: "remake the figure and order by F1"): copied from ../v4. Inside each family block the
rows are sorted by the lower of the two types' deployed F1, ascending from the top, ties broken by the merged F1.

v4 (Rachel, 2026-12-10: "instead of a legend for the families just write the name next to the left sidebar"):
each family name is written beside its sidebar block (rotated along the strip, or horizontal below a block too short
for it) and the family entries are gone from the legend. Copied from ../v3/fig_merge_rule_mouse_v3.py.

v3 (Rachel, 2026-12-10: "can we color the left sidebar by family?"): rows grouped by family (LIN_ORDER top to
bottom, by confusion within a family) with a narrow strip at the far left of panel A, one colour block per family (same
colours as the CI bars); family names appear once, in the legend. Copied from ../v2/fig_merge_rule_mouse_v2.py.

v2 (Rachel, 2026-12-10: "stop highlighting stuff we haven't decided"): no row is highlighted or bold.
Copied from ../fig_merge_rule_mouse.py; only the bold labels and their caption sentence were removed.

Mouse merge-rule figure in the style of ../../merge_rule/noise_floor_cross_only/fig_v4/fig_noise_floor_v4.py.

Reads only the cached tables in .. (candidates.tsv, pairs_all.tsv, percentiles.tsv, top10_assumed_distinct.tsv,
threshold.tsv). Panel A: confusion of testable same-family pairs (family colours) above the cross-family
assumed-distinct pairs, one "Noise floor" line. Panel B: deployed F1 per type (cell-type colours) and if merged
(black bar). All rows use the same plain styling.
Run: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python -I merge_rule_mouse.py
"""
import datetime as dt
import hashlib
import json
import os
import sys

import matplotlib.transforms as mtransforms
import numpy as np
from matplotlib.patches import Patch, Rectangle
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))  # benchmark-post-hoc
SRC = os.path.join(ROOT, "results_de_merge_level/merge_rule_mouse")  # cached tables
sys.path.insert(0, ROOT)
import figstyle as fs  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

# 2026-12-13 (Rachel: "doesn't look any bigger?"): the figure was 9.7 in wide, so 12 pt text was small on screen.
# Now 7.5 in wide (2250 px at 300 dpi), 0.5 in per row, text 14/16/18 pt, larger markers (task fig_confusion_bigger2).
T, A, L = 14, 16, 18  # text; axis titles, family names, legend; panel letters (pt at the saved size, dpi 300)
S_DOT, S_BAR, LW_BAR, S_FLOOR, LW_CI = 160, 350, 3.5, 50, 2.5  # scatter sizes (pt^2) and line widths
# Rows the rule merges (s above the floor, no study minimum since 2026-12-13, and merged F1 >= every
# member's F1 that exists) get a light grey band across both panels and a bold label.
HL = "#E4E4E4"
HL_LAB = "Merged by the rule (above the\nnoise floor, no F1 lost)"
fs.TXT, fs.AX, fs.LET = T, A, L  # check_layout floors and panel letter size
plt.rcParams.update({"font.size": T, "xtick.labelsize": T, "ytick.labelsize": T, "axes.labelsize": A,
                     "legend.fontsize": A, "legend.title_fontsize": A, "axes.linewidth": 1.0})

OUT = f"{HERE}/merge_rule_mouse.png"
CAP = f"{HERE}/merge_rule_mouse.md"
SUP = f"{HERE}/merge_rule_mouse_support.tsv"
COUNTS = os.path.join(SRC, "counts_mouse_scvi_rf_500.tsv.gz")
DEPLOYED = "whole_cortex"
SHORT = {"Endothelial": "Endo", "Pericyte": "PC", "Oligodendrocyte": "Oligo", "Astrocyte": "Astro",
         "Microglia": "Micro", "Macrophage": "Macro", "Neural stem cell": "NSC", "Cajal-Retzius cell": "CR",
         "L2/3-6 IT": "IT"}
# pipeline family (rename_cells_mus_musculus.tsv family_cell_type) -> (legend label, palette level, palette label)
FAMCOL = {"glutamatergic neuron": ("Glutamatergic neuron", "global", "Glutamatergic"),
          "GABAergic interneuron": ("GABAergic interneuron", "global", "GABAergic"),
          "brain vascular cell": ("Brain vascular cell", "family", "Vascular"),
          "central nervous system macrophage": ("CNS macrophage", "family", "CNS macrophage")}
FALLBACK = {"Endothelial": fs.color("Vascular", "class"), "Pericyte": "#EE3377", "VLMC": "#0077BB",
            "SMC": "#CCBB44"}  # as fig_v4
LIN_ORDER = tuple(FAMCOL)
FLOOR, LINE = "#9E9E9E", "#333333"


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def short(t):
    return SHORT.get(t, t)


def lin_color(l):
    return fs.color(FAMCOL[l][2], FAMCOL[l][1])


def type_color(t):
    """Fallback colour, else the palette's class level, else its subclass level (hippocampal types)."""
    if t in FALLBACK:
        return FALLBACK[t], "fallback"
    try:
        return fs.color(t, "class"), "palette"
    except KeyError:
        return fs.color(t, "subclass"), "palette"


def support(counts, show):
    """Per pair, under the deployed reference only (the count table holds four references): studies and samples with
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
    """Write each family name beside its sidebar block (v4). Rotated 90 degrees along the strip when it fits inside
    the block's height and left of the tick labels; otherwise horizontal, just below the block. Text stays at the
    figure's default 10 pt; asserts the text is inside the figure and clear of every y tick label."""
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


def main():
    started = dt.datetime.now().astimezone().isoformat(timespec="seconds")
    ins = {k: f"{SRC}/{k}" for k in ("candidates.tsv", "pairs_all.tsv", "percentiles.tsv",
                                      "top10_assumed_distinct.tsv", "threshold.tsv")}
    ins["counts_mouse_scvi_rf_500.tsv.gz"] = COUNTS
    counts = pd.read_csv(COUNTS, sep="\t", usecols=["study", "query", "reference", "author_subclass", "n"])
    cand = pd.read_csv(ins["candidates.tsv"], sep="\t")
    pairs = pd.read_csv(ins["pairs_all.tsv"], sep="\t")
    pct = pd.read_csv(ins["percentiles.tsv"], sep="\t")
    top = pd.read_csv(ins["top10_assumed_distinct.tsv"], sep="\t")
    X = pd.read_csv(ins["threshold.tsv"], sep="\t").X.item()
    ad = pairs[pairs.assumed_distinct].reset_index(drop=True)
    allset = pct.floor_set.iloc[0]
    P = {r.statistic: r.value for r in pct[pct.floor_set == allset].itertuples()}
    assert abs(P["p99"] - X) < 1e-4
    X1 = pct.query("floor_set == 'without one-study pairs' and statistic == 'p99'").value.item()
    t3 = top.head(3)
    # every same-family pair with confusion defined (author cells of at least one type in at least one study)
    allp = cand[(cand.kind == "same family") & cand.s.notna()]
    assert (allp.family_A == allp.family_B).all() and (allp.studies_with_data >= 1).all()
    allp = allp.assign(f1_lower=allp[["f1_A", "f1_B"]].min(axis=1))  # NaN F1 skipped
    allp["merged_by_rule"] = ((allp.s > X)
                              & (allp.f1_merged >= allp[["f1_A", "f1_B"]].max(axis=1)))
    sp = support(counts, allp)
    sp.to_csv(SUP, sep="\t", index=False)
    zero = allp[allp.s == 0]  # s is a mean of non-negative per-study values, so 0 means 0% in every study
    assert not zero.merged_by_rule.any()
    show = allp[allp.s > 0]
    fams = [l for l in LIN_ORDER if l in set(allp.family_A)]
    # row 0 is at the bottom: first family on top; inside a family, lowest member F1 on top (merged F1 breaks ties),
    # then one grey line for the family's 0% pairs
    blocks, zlines, parts, y = [], [], [], 0
    for l in fams[::-1]:
        z = zero[zero.family_A == l]
        lo = y
        if len(z):
            zn = (f"{short(z.A.iloc[0])} – {short(z.B.iloc[0])} at 0%" if len(z) == 1
                  else f"plus {len(z)} pairs at 0%")
            zlines.append((y, zn, l))
            y += 1
        f = show[show.family_A == l].sort_values(["f1_lower", "f1_merged"], ascending=False)
        parts.append(f.assign(y=np.arange(y, y + len(f))))
        y += len(f)
        blocks.append((l, lo, y - 1))
    show = pd.concat(parts).reset_index(drop=True)
    NROW = y

    types = []
    for l in LIN_ORDER:
        for r in show[show.family_A == l].iloc[::-1].itertuples():  # top to bottom, as drawn
            for t, f in ((r.A, r.f1_A), (r.B, r.f1_B)):
                if pd.notna(f) and t not in types:
                    types.append(t)
    tcol = {t: type_color(t) for t in types}
    for l in LIN_ORDER:
        cs = [tcol[t][0] for t in types if t in set(show[show.family_A == l][["A", "B"]].values.ravel())]
        assert len(cs) == len(set(cs)), f"repeated colour within {l}"

    W, ROW, BOT, TOP, LEFT, RIGHT = 7.5, 0.55, 3.55, 0.45, 2.65, 0.25  # inches
    y0 = -2.2
    units = (NROW + 0.5) - (y0 - 1.0)
    H = BOT + TOP + ROW * units
    fig = plt.figure(figsize=(W, H))
    gsp = fig.add_gridspec(1, 2, width_ratios=[1.35, 0.9], left=LEFT / W, right=1 - RIGHT / W, bottom=BOT / H,
                           top=1 - TOP / H, wspace=0.3)
    ax, bx = (fig.add_subplot(gsp[i]) for i in range(2))
    rng = np.random.default_rng(0)
    v = 100 * ad.s.values
    ax.boxplot([v], positions=[y0], vert=False, widths=0.9, showfliers=False, medianprops=dict(color="black"),
               boxprops=dict(color="#555555"), whiskerprops=dict(color="#555555"), capprops=dict(color="#555555"))
    jit = rng.uniform(-0.35, 0.35, len(v))
    ax.scatter(v, y0 + jit, s=S_FLOOR, c=FLOOR, alpha=0.55, lw=0, zorder=3)
    # label the two highest floor pairs on their dots
    for (va, dy), r in zip((("top", -4), ("bottom", 4)), t3.head(2).itertuples()):
        i = ad.index[(ad.A == r.A) & (ad.B == r.B)].item()
        ax.scatter(100 * r.s, y0 + jit[i], s=80, c="black", lw=0, zorder=4)
        ax.annotate(f"{short(r.A)}–{short(r.B)}", (100 * r.s, y0 + jit[i]), xytext=(4, dy), textcoords="offset points",
                    ha="left", va=va, zorder=5, bbox=dict(facecolor="white", edgecolor="none", pad=0.5))

    for r in show.itertuples():
        k = r.y
        col = lin_color(r.family_A)
        ax.plot([100 * r.ci_lo, 100 * r.ci_hi], [k, k], color=col, lw=LW_CI)
        ax.scatter(100 * r.s, k, s=S_DOT, color=col, zorder=4, marker="o", edgecolor="white", lw=1.0)
    tr = mtransforms.blended_transform_factory(fig.transFigure, ax.transData)
    for l, lo, hi in blocks:
        fig.add_artist(Rectangle((0.012, lo - 0.42), 0.018, hi - lo + 0.84, transform=tr,
                                 color=lin_color(l), lw=0, clip_on=False))
    # Studies: studies with author cells for the pair (candidates.tsv studies_with_data), grey, right of A
    for r in show.itertuples():
        ax.text(1.04, r.y, str(r.studies_with_data), transform=ax.get_yaxis_transform(), ha="center",
                va="center", color="#757575", clip_on=False)
    ax.text(1.04, NROW - 0.4, "Studies", transform=ax.get_yaxis_transform(), ha="center", va="bottom",
            color="#757575", clip_on=False)
    for k in show.y[show.merged_by_rule]:  # band behind the whole row, from the labels to the right edge
        fig.add_artist(Rectangle((0.09, k - 0.5), 0.905, 1.0, transform=tr, color=HL, lw=0, zorder=-1))
    ax.axvline(100 * X, color=LINE, lw=1.5, ls="--", zorder=1)
    ax.annotate(f"Noise floor {100 * X:.1f}%", (100 * X, NROW - 0.6), xytext=(-6, 0),
                textcoords="offset points", color=LINE, va="bottom", ha="right")
    ax.set_xscale("symlog", linthresh=1)
    ax.set_xlim(-0.8, 150)
    ax.set_xticks([0, 1, 10, 100], ["0", "1", "10", "100"])
    ax.set_yticks(list(show.y) + [z[0] for z in zlines] + [y0],
                  [f"{short(r.A)} – {short(r.B)}" for r in show.itertuples()] + [z[1] for z in zlines]
                  + [f"Pairs that should\nbe distinct ({len(ad)})"])
    ax.set_ylim(y0 - 1.0, NROW + 0.5)
    nz = len(zlines)
    for i, t in enumerate(ax.get_yticklabels()):
        hl = i < len(show) and show.merged_by_rule.iloc[i]
        t.set_fontweight("bold" if hl else "normal")
        if len(show) <= i < len(show) + nz:
            t.set_color("#757575")
            t.set_fontstyle("italic")
    ax.set_xlabel("Confusion, larger\ndirection (%)")

    for r in show.itertuples():
        k = r.y
        fs_ = [(t, f) for t, f in ((r.A, r.f1_A), (r.B, r.f1_B)) if pd.notna(f)]
        bx.plot([f for _, f in fs_] + [r.f1_merged], [k] * (len(fs_) + 1), color="#BDBDBD", lw=1.5, zorder=1)
        for t, f in fs_:
            bx.scatter(f, k, s=S_DOT, facecolor=tcol[t][0], edgecolor="#333333", lw=1.0, zorder=2)
        bx.scatter(r.f1_merged, k, s=S_BAR, color="black", marker="|", zorder=3, lw=LW_BAR)
    bx.set_ylim(ax.get_ylim())
    for a in (ax, bx):
        a.patch.set_visible(False)  # so the row band is not covered
    bx.set_yticks([])
    bx.spines["left"].set_visible(False)
    bx.set_xlim(-0.05, 1.05)
    bx.set_xticks([0, 0.5, 1.0], ["0", "0.5", "1"])
    bx.set_xlabel("Deployed F1")
    h = [Line2D([], [], color=FLOOR, marker="o", ls="", ms=S_FLOOR ** 0.5),
         Line2D([], [], color="#555555", marker="o", ls="", ms=S_DOT ** 0.5),
         Line2D([], [], color="black", marker="|", ls="", ms=S_BAR ** 0.5, mew=LW_BAR)]
    labs = ["Pair that should be distinct", "Candidate pair (colour: family)", "F1 if merged"]
    fig.legend([Patch(facecolor=HL, edgecolor="none")], [HL_LAB], loc="lower center", bbox_to_anchor=(0.5, 2.02 / H),
               borderaxespad=0, frameon=False, handletextpad=0.4)
    fig.legend(h, labs, loc="lower center", ncol=2, bbox_to_anchor=(0.5, 1.3 / H), handletextpad=0.3,
               columnspacing=1.0, borderaxespad=0, frameon=False)
    ht = [Line2D([], [], marker="o", ls="", ms=S_DOT ** 0.5, mfc=tcol[t][0], mec="#333333", mew=1.0) for t in types]
    fig.legend(ht, [short(t) for t in types], loc="lower center", ncol=4, bbox_to_anchor=(0.5, 0.03 / H),
               handletextpad=0.1, columnspacing=0.8, borderaxespad=0, frameon=False,
               title="F1 of each type (B), coloured by cell type")
    label_blocks(fig, ax, tr, [(FAMCOL[l][0].replace("Brain vascular cell", "Brain\nvascular\ncell")
                                .replace("Glutamatergic neuron", "Glutamatergic"), lo, hi) for l, lo, hi in blocks])
    fs.letter(fig, 0.05, H - 0.05, "A")
    fs.letter(fig, W * (bx.get_position().x0 + 0.005), H - 0.05, "B")
    fs.save(fig, OUT, qa_json=f"{HERE}/merge_rule_mouse_qa.json", dpi=300)

    words = "zero one two three four five six seven eight nine ten".split()
    up = show[show.merged_by_rule].sort_values("s", ascending=False)
    one = show[(show.s > X) & ~show.merged_by_rule].sort_values("s", ascending=False)
    one_txt = ", ".join(f"{short(r.A)} – {short(r.B)} ({100 * r.s:.0f}%, {r.studies_with_data} "
                        f"{'study' if r.studies_with_data == 1 else 'studies'})" for r in one.itertuples())
    hip = show[show.family_A == "glutamatergic neuron"]
    hip_st = sorted({k.split("=")[0] for v in hip.per_study_s for k in v.split("; ")})
    zl = "; ".join(f"{FAMCOL[l][0].lower()}: {n}" for _, n, l in zlines)
    t3n = " and ".join(f"{short(r.A)}–{short(r.B)} ({100 * r.s:.0f}%)" for r in t3.head(2).itertuples())
    desc = "; ".join(f"{short(r.A)} + {short(r.B)} (F1 gain {r.f1_gain:+.3f})"
                     for r in up.itertuples())
    cap = f"""# merge_rule_mouse.png

![](merge_rule_mouse.png)

**What it is.** Panel A shows, for every pair of mouse subclasses in the same pipeline family whose confusion is defined (author cells of at least one of the two types in at least one study; {len(allp)} pairs), the confusion between the two types under the deployed aggregated (whole cortex) reference (larger direction, averaged per sample, then per study, then across studies; line: 95% bootstrap interval; colour: family, also shown as the sidebar left of the labels, where rows of one family form a block named beside it; inside each block, rows run from the lowest to the highest deployed F1 of the weaker type, ties broken by the F1 if merged) above the {len(ad)} cross-family pairs that should be distinct (grey), and panel B shows deployed F1 for each type (dots coloured by cell type; no dot where the type has no F1) and if merged (black bar). The {len(zero)} pairs at 0% confusion in every study are not drawn as rows; each family has one grey italic line for them ({zl}). GABAergic interneuron pairs are absent because no mouse study gives subclass-level author labels for GABAergic types.

**How to read it.** The dashed line is the noise floor ({100 * X:.1f}%), the 99th percentile of confusion between pairs that should be distinct ({100 * X1:.1f}% without pairs confused in one study only; p95 {100 * P['p95']:.1f}%), set mostly by {t3n}; the x axis of A is linear below 1% and logarithmic above; the grey number right of A (Studies) is the number of studies with author cells for the pair; a grey band and bold label mark the rows the rule merges (above the floor and no member's F1 lower if merged; a type without F1, having no author labels, cannot be checked and counts as not lowered): {', '.join(f'{short(r.A)} – {short(r.B)}' for r in show[show.merged_by_rule].itertuples())}.

**What it shows.** {words[len(up)].capitalize()} {"pair" if len(up) == 1 else "pairs"} met the merge rule: {desc}. Other pairs above the floor lose a member's F1 if merged (shown: confusion, studies with author cells): {one_txt}. All glutamatergic pairs above 0% come from {", ".join(hip_st)}. SMC – VLMC has no author cells of either type and is not shown; Endo – VLMC and Endo – SMC depend on the Endo direction only.

Source: `merge_rule_mouse.py`; data in `../../merge_rule_mouse`: `candidates.tsv`, `pairs_all.tsv`, `percentiles.tsv`, `top10_assumed_distinct.tsv`, `threshold.tsv` (row values in `f1_by_pair_ordered.tsv`); per-pair support (not drawn): `merge_rule_mouse_support.tsv` (from `counts_mouse_scvi_rf_500.tsv.gz`, reference whole_cortex). Colours: `benchmark-post-hoc/manuscript_palette.tsv`; {", ".join(t for t in types if tcol[t][1] == "fallback")} use the fig_v4 fallback colours.
"""
    open(CAP, "w").write(cap)
    json.dump({"script": os.path.abspath(__file__), "script_sha256": sha(os.path.abspath(__file__)),
               "data_version": "census 2024-07-01; mouse; scvi_rf; ref_500; cutoff 0; deployed whole_cortex "
                               "(aggregated); annotation-benchmark-mm-probs-2026-10-28 (tables from ../manifest.json)",
               "palette_sha256": sha(fs.PALETTE_TSV),
               "inputs_sha256": {p: sha(p) for p in ins.values()},
               "outputs_sha256": {p: sha(p) for p in (OUT, CAP, SUP, f"{HERE}/merge_rule_mouse_qa.json")},
               "started": started, "finished": dt.datetime.now().astimezone().isoformat(timespec="seconds")},
              open(f"{HERE}/merge_rule_mouse_manifest.json", "w"), indent=1)
    print(cap)


if __name__ == "__main__":
    main()
