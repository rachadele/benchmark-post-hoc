#!/usr/bin/env python3
"""Fixed path (manuscript-server for Rachel, 2026-12-11: one figure path per figure, overwritten on every redraw;
git keeps the history).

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
from matplotlib.patches import Rectangle
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))  # benchmark-post-hoc
SRC = os.path.join(ROOT, "merge_rule_mouse")  # cached tables
sys.path.insert(0, ROOT)
import figstyle as fs  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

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
                     va="center", color="#333333")
        bb = t.get_window_extent(r)
        if bb.height > (yhi - ylo) or any(bb.overlaps(k) for k in ticks):
            t.remove()
            t = fig.text(x_strip, lo - 0.5, name, transform=tr, ha="left", va="top", color="#333333")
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

    W = fs.FULL_W * 1.7
    fig = plt.figure(figsize=(W, fs.FULL_W * 1.05))
    gsp = fig.add_gridspec(1, 3, width_ratios=[1.35, 1, 1.0], left=0.19, right=0.76, bottom=0.31, top=0.92, wspace=0.12)
    ax, bx, fx = (fig.add_subplot(gsp[i]) for i in range(3))
    fx.axis("off")  # text columns: F1 values of panel B
    rng = np.random.default_rng(0)
    y0 = -1.8
    v = 100 * ad.s.values
    ax.boxplot([v], positions=[y0], vert=False, widths=0.9, showfliers=False, medianprops=dict(color="black"),
               boxprops=dict(color="#555555"), whiskerprops=dict(color="#555555"), capprops=dict(color="#555555"))
    jit = rng.uniform(-0.35, 0.35, len(v))
    ax.scatter(v, y0 + jit, s=9, c=FLOOR, alpha=0.7, lw=0, zorder=3)
    # label the two highest floor pairs on their dots
    for (va, dy), r in zip((("top", -4), ("bottom", 4)), t3.head(2).itertuples()):
        i = ad.index[(ad.A == r.A) & (ad.B == r.B)].item()
        ax.scatter(100 * r.s, y0 + jit[i], s=14, c="black", lw=0, zorder=4)
        ax.annotate(f"{short(r.A)}–{short(r.B)}", (100 * r.s, y0 + jit[i]), xytext=(4, dy), textcoords="offset points",
                    ha="left", va=va, zorder=5, bbox=dict(facecolor="white", edgecolor="none", pad=0.5))

    for k, r in enumerate(show.itertuples()):
        col = lin_color(r.family_A)
        ax.plot([100 * r.ci_lo, 100 * r.ci_hi], [k, k], color=col, lw=1.6)
        ax.scatter(100 * r.s, k, s=30, color=col, zorder=4, marker="o", edgecolor="white", lw=0.4)
    tr = mtransforms.blended_transform_factory(fig.transFigure, ax.transData)
    for l in fams:
        ks = show.index[show.family_A == l]
        fig.add_artist(Rectangle((0.012, ks.min() - 0.42), 0.018, ks.max() - ks.min() + 0.84, transform=tr,
                                 color=lin_color(l), lw=0, clip_on=False))
    ax.axvline(100 * X, color=LINE, lw=1.2, ls="--", zorder=1)
    ax.annotate(f"Noise floor {100 * X:.1f}%", (100 * X, len(show) - 0.6), xytext=(-3, 0),
                textcoords="offset points", color=LINE, va="bottom", ha="right")
    ax.set_xscale("symlog", linthresh=1)
    ax.set_xlim(-0.2, 100)
    ax.set_xticks([0, 1, 3, 10, 30, 100], ["0", "1", "3", "10", "30", "100"])
    ax.set_yticks(list(range(len(show))) + [y0], [f"{short(r.A)} – {short(r.B)}" for r in show.itertuples()]
                  + [f"Pairs that should\nbe distinct ({len(ad)})"])
    ax.set_ylim(y0 - 1.2, len(show) + 0.3)
    ax.set_xlabel("Confusion, larger direction (%)")

    for k, r in enumerate(show.itertuples()):
        fs_ = [(t, f) for t, f in ((r.A, r.f1_A), (r.B, r.f1_B)) if pd.notna(f)]
        bx.plot([f for _, f in fs_] + [r.f1_merged], [k] * (len(fs_) + 1), color="#BDBDBD", lw=1, zorder=1)
        for t, f in fs_:
            bx.scatter(f, k, s=26, facecolor=tcol[t][0], edgecolor="#333333", lw=0.6, zorder=2)
        bx.scatter(r.f1_merged, k, s=40, color="black", marker="|", zorder=3, lw=2)
    bx.set_ylim(ax.get_ylim())
    bx.set_yticks([])
    bx.spines["left"].set_visible(False)
    bx.set_xlim(-0.02, 1.02)
    bx.set_xticks([0, 0.25, 0.5, 0.75, 1.0], ["0", "0.25", "0.5", "0.75", "1"])
    bx.set_xlabel("Deployed F1")
    fx.set_ylim(ax.get_ylim())
    ftr = mtransforms.blended_transform_factory(fx.transAxes, ax.transData)
    coltexts = []
    fcols = {"F1\nfirst": (0.3, "f1_A"), "F1\nsecond": (0.65, "f1_B"), "F1\nmerged": (1.0, "f1_merged")}
    for col, (x, attr) in fcols.items():
        coltexts.append(fig.text(x, len(show) - 0.6, col, transform=ftr, ha="right", va="bottom", color="#333333"))
        for k, r in enumerate(show.itertuples()):
            val = getattr(r, attr)
            coltexts.append(fig.text(x, k, "–" if pd.isna(val) else f"{val:.2f}", transform=ftr, ha="right", va="center",
                     color="#333333"))
    sup_x = {"Studies": 0.84, "Samples": 0.92, "Cells": 0.985}
    for col, x in sup_x.items():
        coltexts.append(fig.text(x, len(show) - 0.6, col, transform=tr, ha="right", va="bottom", color="#333333"))
        for k, r in enumerate(sp.itertuples()):
            coltexts.append(fig.text(x, k, f"{getattr(r, col.lower()):,}", transform=tr, ha="right", va="center",
                                     color="#333333"))

    h = [Line2D([], [], color=FLOOR, marker="o", ls="", ms=4),
          Line2D([], [], color="#555555", marker="o", ls="", ms=5),
          Line2D([], [], color="black", marker="|", ls="", ms=8, mew=2)]
    labs = ["Pair that should be distinct", "Candidate pair (colour: family)", "F1 if merged"]
    fig.legend(h, labs, loc="lower center", ncol=3, bbox_to_anchor=(0.5, 0.11), handletextpad=0.4,
               columnspacing=1.0)
    ht = [Line2D([], [], marker="o", ls="", ms=5.5, mfc=tcol[t][0], mec="#333333", mew=0.6) for t in types]
    fig.legend(ht, [short(t) for t in types], loc="lower center", ncol=6, bbox_to_anchor=(0.5, 0.0),
               handletextpad=0.2, columnspacing=0.8, title="F1 of each type (B), coloured by cell type")
    H = fig.get_size_inches()[1]
    label_blocks(fig, ax, tr, [(FAMCOL[l][0], show.index[show.family_A == l].min(),
                                show.index[show.family_A == l].max()) for l in fams])
    fs.letter(fig, 0.05, H - 0.05, "A")
    fs.letter(fig, W * (bx.get_position().x0 + 0.005), H - 0.05, "B")
    fig.canvas.draw()
    rr = fig.canvas.get_renderer()
    tb = [(t.get_text(), t.get_window_extent(rr)) for t in coltexts]
    bxr = bx.get_window_extent(rr)
    for i, (txt, b) in enumerate(tb):
        assert b.x1 <= fig.bbox.x1 and b.y1 <= fig.bbox.y1, f"{txt!r} clipped"
        assert b.x0 > bxr.x1, f"{txt!r} overlaps panel B"
        assert not any(b.overlaps(o) for j, (_, o) in enumerate(tb) if j != i), f"{txt!r} overlaps"
    fs.save(fig, OUT, qa_json=f"{HERE}/merge_rule_mouse_qa.json")

    words = "zero one two three four five six seven eight nine ten".split()
    up = show[show.above_floor].sort_values("s", ascending=False)
    t3n = " and ".join(f"{short(r.A)}–{short(r.B)} ({100 * r.s:.0f}%)" for r in t3.head(2).itertuples())
    desc = "; ".join(f"{short(r.A)} + {short(r.B)} (F1 gain {r.f1_gain:+.3f})"
                     for r in up.itertuples())
    cap = f"""# merge_rule_mouse.png

![](merge_rule_mouse.png)

**What it is.** Panel A shows, for each pair of mouse subclasses in the same pipeline family with author cells in at least two studies, the confusion between the two types under the deployed aggregated (whole cortex) reference (larger direction, averaged per sample, then per study, then across studies; line: 95% bootstrap interval; colour: family, also shown as the sidebar left of the labels, where rows of one family form a block named beside it; inside each block, rows run from the lowest to the highest deployed F1 of the weaker type, ties broken by the F1 if merged) above the {len(ad)} cross-family pairs that should be distinct (grey), and panel B shows deployed F1 for each type (dots coloured by cell type) and if merged (black bar); the three columns right of B give these values (first and second type of the row label, then merged), and the columns at the far right give each pair's support under the deployed reference: studies and samples with author cells of either type, and the author cells of both types summed.

**How to read it.** The dashed line is the noise floor ({100 * X:.1f}%), the 99th percentile of confusion between pairs that should be distinct ({100 * X1:.1f}% without pairs confused in one study only; p95 {100 * P['p95']:.1f}%), set mostly by {t3n}; the x axis of A is linear below 1% and logarithmic above.

**What it shows.** {words[len(up)].capitalize()} {"pair" if len(up) == 1 else "pairs"} met the merge rule: {desc}; neuronal pairs (IT layers, Lamp5, Sst, Pvalb), PC–VLMC and SMC–VLMC could not be tested because no mouse study gives author labels for them in two or more studies, and Endo–VLMC and Endo–SMC depend on the Endo direction only.

Source: `merge_rule_mouse.py`; data in `../../merge_rule_mouse`: `candidates.tsv`, `pairs_all.tsv`, `percentiles.tsv`, `top10_assumed_distinct.tsv`, `threshold.tsv` (row values in `f1_by_pair_ordered.tsv`); support columns: `merge_rule_mouse_support.tsv` (from `counts_mouse_scvi_rf_500.tsv.gz`, reference whole_cortex). Colours: `benchmark-post-hoc/manuscript_palette.tsv`; {", ".join(t for t in types if tcol[t][1] == "fallback")} use the fig_v4 fallback colours.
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
