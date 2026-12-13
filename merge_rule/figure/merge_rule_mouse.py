#!/usr/bin/env python3
"""Fixed path (manuscript-server for Rachel, 2026-12-11: one figure path per figure, overwritten on every redraw;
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
ROOT = os.path.dirname(os.path.dirname(HERE))  # benchmark-post-hoc
SRC = os.path.join(ROOT, "merge_rule_mouse")  # cached tables
sys.path.insert(0, ROOT)
import figstyle as fs  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

# 2026-12-13 (Rachel: "doesn't look any bigger?"): the figure was 9.7 in wide, so 12 pt text was small on screen.
# Now 7.5 in wide (2250 px at 300 dpi), 0.5 in per row, text 14/16/18 pt, larger markers (task fig_confusion_bigger2).
T, A, L = 14, 16, 18  # text; axis titles, family names, legend; panel letters (pt at the saved size, dpi 300)
S_DOT, S_BAR, LW_BAR, S_FLOOR, LW_CI = 160, 350, 3.5, 50, 2.5  # scatter sizes (pt^2) and line widths
# Same day (manuscript-server for Rachel): rows the rule merges (above the floor, in >= 2 studies, and merged F1 >= every
# member's F1) get a light grey band across both panels and a bold label.
HL = "#E4E4E4"
HL_LAB = "Merged by the rule (above the floor in\n2 or more studies, no F1 lost)"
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
    return (FALLBACK[t], "fallback") if t in FALLBACK else (fs.color(t, "class"), "palette")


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
    show = cand[cand.testable & (cand.human_match | (cand.s >= 0.5 * X))]
    fams = [l for l in LIN_ORDER if l in set(show.family_A)]
    assert set(show.family_A) <= set(fams)
    # row 0 is at the bottom: first family on top; inside a family, lowest member F1 on top (merged F1 breaks ties)
    show = show.assign(f1_lower=show[["f1_A", "f1_B"]].min(axis=1))
    show = pd.concat([show[show.family_A == l].sort_values(["f1_lower", "f1_merged"], ascending=False)
                      for l in fams[::-1]]).reset_index(drop=True)
    show["merged_by_rule"] = (show.above_floor & (show.studies_above_floor >= 2)
                              & (show.f1_merged >= show[["f1_A", "f1_B"]].max(axis=1)))
    sp = support(counts, show)
    sp.to_csv(SUP, sep="\t", index=False)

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

    W, ROW, BOT, TOP, LEFT, RIGHT = 7.5, 0.55, 3.15, 0.45, 2.4, 0.25  # inches
    y0 = -2.2
    units = (len(show) + 0.5) - (y0 - 1.0)
    H = BOT + TOP + ROW * units
    fig = plt.figure(figsize=(W, H))
    gsp = fig.add_gridspec(1, 2, width_ratios=[1.35, 1], left=LEFT / W, right=1 - RIGHT / W, bottom=BOT / H,
                           top=1 - TOP / H, wspace=0.1)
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

    for k, r in enumerate(show.itertuples()):
        col = lin_color(r.family_A)
        ax.plot([100 * r.ci_lo, 100 * r.ci_hi], [k, k], color=col, lw=LW_CI)
        ax.scatter(100 * r.s, k, s=S_DOT, color=col, zorder=4, marker="o", edgecolor="white", lw=1.0)
    tr = mtransforms.blended_transform_factory(fig.transFigure, ax.transData)
    for l in fams:
        ks = show.index[show.family_A == l]
        fig.add_artist(Rectangle((0.012, ks.min() - 0.42), 0.018, ks.max() - ks.min() + 0.84, transform=tr,
                                 color=lin_color(l), lw=0, clip_on=False))
    for k in show.index[show.merged_by_rule]:  # band behind the whole row, from the labels to the right edge
        fig.add_artist(Rectangle((0.09, k - 0.5), 0.905, 1.0, transform=tr, color=HL, lw=0, zorder=-1))
    ax.axvline(100 * X, color=LINE, lw=1.5, ls="--", zorder=1)
    ax.annotate(f"Noise floor {100 * X:.1f}%", (100 * X, len(show) - 0.6), xytext=(-6, 0),
                textcoords="offset points", color=LINE, va="bottom", ha="right")
    ax.set_xscale("symlog", linthresh=1)
    ax.set_xlim(-0.8, 150)
    ax.set_xticks([0, 1, 10, 100], ["0", "1", "10", "100"])
    ax.set_yticks(list(range(len(show))) + [y0], [f"{short(r.A)} – {short(r.B)}" for r in show.itertuples()]
                  + [f"Pairs that should\nbe distinct ({len(ad)})"])
    ax.set_ylim(y0 - 1.0, len(show) + 0.5)
    for t, hl in zip(ax.get_yticklabels(), list(show.merged_by_rule) + [False]):
        t.set_fontweight("bold" if hl else "normal")
    ax.set_xlabel("Confusion, larger\ndirection (%)")

    for k, r in enumerate(show.itertuples()):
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
    fig.legend([Patch(facecolor=HL, edgecolor="none")], [HL_LAB], loc="lower center", bbox_to_anchor=(0.5, 1.62 / H),
               borderaxespad=0, frameon=False, handletextpad=0.4)
    fig.legend(h, labs, loc="lower center", ncol=2, bbox_to_anchor=(0.5, 0.9 / H), handletextpad=0.3,
               columnspacing=1.0, borderaxespad=0, frameon=False)
    ht = [Line2D([], [], marker="o", ls="", ms=S_DOT ** 0.5, mfc=tcol[t][0], mec="#333333", mew=1.0) for t in types]
    fig.legend(ht, [short(t) for t in types], loc="lower center", ncol=6, bbox_to_anchor=(0.5, 0.03 / H),
               handletextpad=0.1, columnspacing=0.8, borderaxespad=0, frameon=False,
               title="F1 of each type (B), coloured by cell type")
    label_blocks(fig, ax, tr, [(FAMCOL[l][0].replace("Brain vascular cell", "Brain\nvascular\ncell"), show.index[show.family_A == l].min(),
                                show.index[show.family_A == l].max()) for l in fams])
    fs.letter(fig, 0.05, H - 0.05, "A")
    fs.letter(fig, W * (bx.get_position().x0 + 0.005), H - 0.05, "B")
    fs.save(fig, OUT, qa_json=f"{HERE}/merge_rule_mouse_qa.json", dpi=300)

    words = "zero one two three four five six seven eight nine ten".split()
    up = show[show.above_floor].sort_values("s", ascending=False)
    t3n = " and ".join(f"{short(r.A)}–{short(r.B)} ({100 * r.s:.0f}%)" for r in t3.head(2).itertuples())
    desc = "; ".join(f"{short(r.A)} + {short(r.B)} (F1 gain {r.f1_gain:+.3f})"
                     for r in up.itertuples())
    cap = f"""# merge_rule_mouse.png

![](merge_rule_mouse.png)

**What it is.** Panel A shows, for each pair of mouse subclasses in the same pipeline family with author cells in at least two studies, the confusion between the two types under the deployed aggregated (whole cortex) reference (larger direction, averaged per sample, then per study, then across studies; line: 95% bootstrap interval; colour: family, also shown as the sidebar left of the labels, where rows of one family form a block named beside it; inside each block, rows run from the lowest to the highest deployed F1 of the weaker type, ties broken by the F1 if merged) above the {len(ad)} cross-family pairs that should be distinct (grey), and panel B shows deployed F1 for each type (dots coloured by cell type) and if merged (black bar).

**How to read it.** The dashed line is the noise floor ({100 * X:.1f}%), the 99th percentile of confusion between pairs that should be distinct ({100 * X1:.1f}% without pairs confused in one study only; p95 {100 * P['p95']:.1f}%), set mostly by {t3n}; the x axis of A is linear below 1% and logarithmic above; a grey band and bold label mark the rows the rule merges (above the floor in two or more studies, no member's F1 lower if merged): {', '.join(f'{short(r.A)} – {short(r.B)}' for r in show[show.merged_by_rule].itertuples())}.

**What it shows.** {words[len(up)].capitalize()} {"pair" if len(up) == 1 else "pairs"} met the merge rule: {desc}; neuronal pairs (IT layers, Lamp5, Sst, Pvalb), PC–VLMC and SMC–VLMC could not be tested because no mouse study gives author labels for them in two or more studies, and Endo–VLMC and Endo–SMC depend on the Endo direction only.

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
