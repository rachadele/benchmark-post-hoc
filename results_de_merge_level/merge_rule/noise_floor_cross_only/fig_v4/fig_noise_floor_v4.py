#!/usr/bin/env python3
"""Merge-rule figure, version 4 (Rachel, 2026-12-10).

Copy of ../fig_v3/fig_noise_floor_v3.py. Changes from v3: panel A keeps one vertical line (p99 of the pairs
that should be distinct, labelled "Noise floor"); p95 and p99-without-top-3 lines removed (numbers stay in
the caption and ../fig_v2/percentiles.tsv); the three highest floor pairs labelled by name on the dots; legend
in plain words.

v3 header follows. Copy of ../fig_v2/fig_noise_floor_lineage.py. Reads only the cached tables in ../fig_v2 (candidates.tsv,
pairs_all.tsv, percentiles.tsv, top10_assumed_distinct.tsv); no prediction files.
Changes from v2: panel B merged-F1 marker is one black bar for every pair; panel B per-type dots coloured by
cell type (manuscript_palette.tsv class level where the type has its own entry, fixed fallback colours otherwise);
panel A one colour per lineage; the chosen merge (Pericyte + VLMC) highlighted.

Run: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python -I fig_noise_floor_v4.py
"""
import datetime as dt
import hashlib
import json
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(os.path.dirname(HERE), "fig_v2")  # cached tables
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(HERE))))  # benchmark-post-hoc
sys.path.insert(0, ROOT)
import figstyle as fs  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

OUT = f"{HERE}/fig_noise_floor_v4.png"
CAP = f"{HERE}/fig_noise_floor_v4.md"
CHOSEN = ("Pericyte", "VLMC")  # Rachel's decision, 2026-12-10: the only merge applied
SHORT = {"Endothelial": "Endo", "Pericyte": "PC", "Oligodendrocyte": "Oligo", "Astrocyte": "Astro",
         "Microglia": "Micro", "Chandelier": "Chand", "L2/3-6 IT": "IT"}
# lineage -> (legend label, palette level, palette label); glia and immune share one colour (no glia entry exists)
LINCOL = {"excitatory": ("Excitatory", "global", "Glutamatergic"),
          "inhibitory": ("Inhibitory", "global", "GABAergic"),
          "vascular": ("Vascular", "family", "Vascular"),
          "glia": ("Glia / immune", "global", "Non-neuronal"),
          "immune": ("Glia / immune", "global", "Non-neuronal")}
# Cell types without their own class entry in manuscript_palette.tsv: palette parent colour for one type per
# group, Paul Tol bright/vibrant colours for the rest, distinct within each lineage.
FALLBACK = {"L5 ET": fs.color("deep layer non-IT", "class"), "L6 CT": "#EE7733", "L6b": "#33BBEE",
            "L5/6 NP": "#009988",
            "Endothelial": fs.color("Vascular", "class"), "Pericyte": "#EE3377", "VLMC": "#0077BB",
            "SMC": "#CCBB44", "Erythroid": "#BBBBBB",
            "T Cell": fs.color("Immune", "class")}
LIN_ORDER = ("excitatory", "inhibitory", "vascular", "glia", "immune")
FLOOR = "#9E9E9E"
LINE = "#333333"
HILITE = "#FFF1C2"


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def short(t):
    return SHORT.get(t, t)


def lin_color(l):
    return fs.color(LINCOL[l][2], LINCOL[l][1])


def type_color(t):
    if t in FALLBACK:
        return FALLBACK[t], "fallback"
    return fs.color(t, "class"), "palette"


def main():
    started = dt.datetime.now().astimezone().isoformat(timespec="seconds")
    ins = {k: f"{SRC}/{k}" for k in ("candidates.tsv", "pairs_all.tsv", "percentiles.tsv",
                                      "top10_assumed_distinct.tsv")}
    cand = pd.read_csv(ins["candidates.tsv"], sep="\t")
    pairs = pd.read_csv(ins["pairs_all.tsv"], sep="\t")
    pct = pd.read_csv(ins["percentiles.tsv"], sep="\t")
    top = pd.read_csv(ins["top10_assumed_distinct.tsv"], sep="\t")
    ad = pairs[pairs.assumed_distinct].reset_index(drop=True)
    X = {r.statistic: r.value for r in pct[pct.floor_set == "all 240"].itertuples()}
    X3 = pct.query("floor_set == 'without top 3' and statistic == 'p99'").value.item()
    t3 = top.head(3).copy()
    assert (t3.studies_nonzero == 1).all(), "top-3 floor pair seen in more than one study"
    assert (cand.lineage_A == cand.lineage_B).all(), "candidate pair spans two lineages"
    assert len(ad) == 240

    show = cand[cand.named | (cand.s >= 0.5 * X["p99"])].sort_values("s").reset_index(drop=True)
    is_chosen = (show.A == CHOSEN[0]) & (show.B == CHOSEN[1])
    assert is_chosen.sum() == 1 and show[is_chosen].pass_rule.item()
    kc = int(np.flatnonzero(is_chosen)[0])

    # cell-type colours, in lineage then first-appearance order
    types = []
    for l in LIN_ORDER:
        for r in show[show.lineage_A == l].sort_values("s", ascending=False).itertuples():
            for t, f in ((r.A, r.f1_A), (r.B, r.f1_B)):
                if pd.notna(f) and t not in types:
                    types.append(t)
    tcol = {t: type_color(t) for t in types}
    for l in LIN_ORDER:  # distinct within lineage
        cs = [tcol[t][0] for t in types if t in set(show[show.lineage_A == l][["A", "B"]].values.ravel())]
        assert len(cs) == len(set(cs)), f"repeated colour within {l}"

    fig = plt.figure(figsize=(fs.FULL_W, fs.FULL_W * 1.14))
    gsp = fig.add_gridspec(1, 2, width_ratios=[1.35, 1], left=0.25, right=0.98, bottom=0.325, top=0.95, wspace=0.08)
    ax, bx = fig.add_subplot(gsp[0]), fig.add_subplot(gsp[1])
    for a in (ax, bx):
        a.axhspan(kc - 0.45, kc + 0.45, color=HILITE, zorder=0, lw=0)
    rng = np.random.default_rng(0)
    y0 = -1.8
    v = 100 * ad.s.values
    ax.boxplot([v], positions=[y0], vert=False, widths=0.9, showfliers=False,
               medianprops=dict(color="black"), boxprops=dict(color="#555555"), whiskerprops=dict(color="#555555"),
               capprops=dict(color="#555555"))
    jit = rng.uniform(-0.35, 0.35, len(v))
    ax.scatter(v, y0 + jit, s=9, c=FLOOR, alpha=0.7, lw=0, zorder=3)
    # direct labels on the three highest floor pairs (sorted by s, descending): alternate below / above / below
    # labels kept clear of the noise floor line: the lowest of the three sits just left of the line
    place = [("left", "top", -0.55, None), ("left", "bottom", 0.5, None), ("right", "top", -0.55, 100 * X["p99"])]
    for (ha, va, dy, xl), r in zip(place, t3.itertuples()):
        i = ad.index[(ad.A == r.A) & (ad.B == r.B)].item()
        ax.scatter(100 * r.s, y0 + jit[i], s=14, c="black", lw=0, zorder=4)
        ax.annotate(f"{short(r.A)}–{short(r.B)}", (100 * r.s if xl is None else xl, y0 + dy),
                    xytext=(-4 if xl is not None else -2, 0), textcoords="offset points", ha=ha, va=va, zorder=5)

    for k, r in enumerate(show.itertuples()):
        col = lin_color(r.lineage_A)
        ax.plot([100 * r.ci_lo, 100 * r.ci_hi], [k, k], color=col, lw=1.6)
        ax.scatter(100 * r.s, k, s=30, color=col, zorder=4, marker="o" if r.pass_rule else "D",
                   edgecolor="white", lw=0.4)
    ytop = len(show) - 0.3
    ax.axvline(100 * X["p99"], color=LINE, lw=1.2, ls="--", zorder=1)
    ax.annotate(f"Noise floor {100 * X['p99']:.1f}%", (100 * X["p99"], ytop), xytext=(-3, 0),
                textcoords="offset points", color=LINE, va="bottom", ha="right")
    ax.set_xscale("symlog", linthresh=1)
    ax.set_xlim(-0.2, 100)
    ax.set_xticks([0, 1, 3, 10, 30, 100], ["0", "1", "3", "10", "30", "100"])
    labs = [f"{short(r.A)} – {short(r.B)}" for r in show.itertuples()]
    ax.set_yticks(list(range(len(show))) + [y0], labs + [f"Pairs that should\nbe distinct ({len(ad)})"])
    ax.get_yticklabels()[kc].set_fontweight("bold")
    ax.set_ylim(y0 - 1.6, len(show) + 1.2)
    ax.set_xlabel("Confusion, max of both directions (%)")

    for k, r in enumerate(show.itertuples()):
        fs_ = [(t, f) for t, f in ((r.A, r.f1_A), (r.B, r.f1_B)) if pd.notna(f)]
        bx.plot([f for _, f in fs_] + [r.f1_merged], [k] * (len(fs_) + 1), color="#BDBDBD", lw=1, zorder=1)
        for t, f in fs_:
            bx.scatter(f, k, s=26, facecolor=tcol[t][0], edgecolor="#333333", lw=0.6, zorder=2)
        bx.scatter(r.f1_merged, k, s=40, color="black", marker="|", zorder=3, lw=2)
    bx.set_ylim(ax.get_ylim())
    bx.set_yticks([])
    bx.spines["left"].set_visible(False)
    bx.set_xlim(0.35, 1.02)
    bx.set_xticks([0.4, 0.6, 0.8, 1.0])
    bx.set_xlabel("Deployed F1")

    seen = [l for l in LIN_ORDER if l in set(show.lineage_A)]
    labs_l = list(dict.fromkeys(LINCOL[l][0] for l in seen))
    h = [Line2D([], [], color=lin_color(next(l for l in seen if LINCOL[l][0] == n)), marker="o", ls="-", lw=1.6,
                ms=5) for n in labs_l]
    h += [Line2D([], [], color=FLOOR, marker="o", ls="", ms=4),
          Line2D([], [], color="#555555", marker="o", ls="", ms=5),
          Line2D([], [], color="#555555", marker="D", ls="", ms=5),
          Line2D([], [], color="black", marker="|", ls="", ms=8, mew=2)]
    labs_l += ["Pair that should be distinct", "Above the noise floor in 2 or more studies",
               "Above the noise floor in fewer than 2 studies", "F1 if merged"]
    fig.legend(h, labs_l, loc="lower center", ncol=2, bbox_to_anchor=(0.5, 0.122), handletextpad=0.4,
                      columnspacing=1.0)
    ht = [Line2D([], [], marker="o", ls="", ms=5.5, mfc=tcol[t][0], mec="#333333", mew=0.6) for t in types]
    fig.legend(ht, [short(t) for t in types], loc="lower center", ncol=6, bbox_to_anchor=(0.5, 0.0),
               handletextpad=0.2, columnspacing=0.8, title="F1 of each type (B), coloured by cell type")
    H = fig.get_size_inches()[1]
    fs.letter(fig, 0.05, H - 0.05, "A")
    fs.letter(fig, fs.FULL_W * (0.25 + 0.73 * 1.35 / 2.35 + 0.01), H - 0.05, "B")
    fs.save(fig, OUT, qa_json=f"{HERE}/fig_noise_floor_v4_qa.json")

    # caption, numbers from the tables
    ch = show.iloc[kc]
    other = show[show.pass_rule & ~is_chosen].sort_values("s", ascending=False)
    lose = [f"{short(r.A)} + {short(r.B)} ({r.f1_gain:+.3f})" for r in other.itertuples() if r.f1_gain <= 0]
    gain = [f"{short(r.A)} + {short(r.B)} ({r.f1_gain:+.3f})" for r in other.itertuples() if r.f1_gain > 0]
    words = "zero one two three four five six seven eight nine ten".split()
    n_pass = int(show.pass_rule.sum())
    reason = f"merging lowered F1 for {', '.join(lose)}"
    if gain:
        reason += f", while {' and '.join(gain)} gained F1 but is a known biological distinction"
    t3n = ", ".join(f"{short(r.A)}–{short(r.B)}" for r in t3.itertuples())
    cap = f"""# fig_noise_floor_v4.png

![](fig_noise_floor_v4.png)

**What it is.** Panel A shows the confusion between the two types of each sibling candidate pair (larger of the two directions, averaged per sample, then per study, then across studies; line: 95% bootstrap interval; colour: lineage) above the {len(ad)} cross-lineage pairs that should be distinct (grey), and panel B shows deployed F1 for each type separately (dots coloured by cell type) and if merged (black bar).

**How to read it.** The dashed line is the noise floor ({100 * X['p99']:.1f}%), the 99th percentile of confusion between pairs that should be distinct, set by three pairs each seen in a single study ({t3n}; {100 * X3:.1f}% without them, p95 {100 * X['p95']:.1f}%); circles are pairs above the floor in two or more studies, diamonds in fewer, the x axis of A is linear below 1% and logarithmic above, and the shaded bold row is the one merge applied.

**What it shows.** {words[n_pass].capitalize()} pairs were above the noise floor in two or more studies, and only {short(CHOSEN[0])} + {CHOSEN[1]} was merged ({int(ch.studies_reach_p99)} studies above the floor, F1 {max(ch.f1_A, ch.f1_B):.3f} to {ch.f1_merged:.3f}, {ch.f1_gain:+.3f}); the others stayed split because {reason}.

Source: `fig_noise_floor_v4.py`; data `../fig_v2/candidates.tsv`, `pairs_all.tsv`, `percentiles.tsv`, `top10_assumed_distinct.tsv`. Colours: `benchmark-post-hoc/manuscript_palette.tsv` (lineage: global/family level; cell type: class level where the type has an entry; {", ".join(t for t in types if tcol[t][1] == "fallback")} use fallback colours listed in the script).
"""
    open(CAP, "w").write(cap)
    json.dump({"script": os.path.abspath(__file__), "script_sha256": sha(os.path.abspath(__file__)),
               "data_version": "census 2024-07-01; human; scvi_rf; ref_500; cutoff 0; deployed whole_cortex; "
                               "relabel_2026-11-20 scoring; psychENCODE v2.2.0 DE labels (tables from ../manifest.json)",
               "palette_sha256": sha(fs.PALETTE_TSV),
               "type_colours": {t: {"hex": c, "source": s} for t, (c, s) in tcol.items()},
               "inputs_sha256": {p: sha(p) for p in ins.values()},
               "outputs_sha256": {p: sha(p) for p in (OUT, CAP)},
               "started": started, "finished": dt.datetime.now().astimezone().isoformat(timespec="seconds")},
              open(f"{HERE}/manifest.json", "w"), indent=1)
    print(cap)


if __name__ == "__main__":
    main()
