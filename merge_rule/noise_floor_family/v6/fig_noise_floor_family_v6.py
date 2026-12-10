#!/usr/bin/env python3
"""v6 (Rachel, 2026-12-10, unattended task): adds panel D and a four-way vascular row. Copied from ../v5.

Panel D: agreement with the published (author-label) PsychENCODE DE, all ten cohorts pooled. For each type, the mean
over the eight contrasts of the Spearman rho of the limma moderated t (column spearman_stat) between the pipeline-label
DE and the author-label DE, read from the v2.2.0 subclass run's combined_filtered_corr.tsv (the table that
de_agreement_vs_annotation.py reads; its celltype_summary.tsv mean_rho is the same average of spearman_log2FoldChange,
which is checked below). A benchmark type matched by several author types (IT: five; LAMP5, SST: two) takes the mean
over those author types, as summarize_reproducibility.py does (author -> benchmark type map from ../../de_by_type.tsv).
The only merged DE is the four-way vascular label of the subclassvasc run: mean_rho_t of brain.vascular.cell in
merged/de_agreement/celltype_merged.tsv (written by merged_author_de_agreement.py). It is the black "if merged" marker
on the four-way row; pair rows have no marker in D.

Four-way row "Endo + PC + SMC + VLMC" at the bottom of the vascular block: A empty; B deployed F1 of the four types and
of "Endothelial + Pericyte + SMC + VLMC" (../../f1_groups.tsv, setting deployed); C the "Vascular (subclassvasc run)"
row of ../../de_reproducibility/merge_vs_members.tsv (5 matched cohort pairs); D as above.

v5: panel C, DE reproducibility between cohort pairs. v4: family names beside the sidebar. v3: sidebar by family.
Reads cached tables only. Run: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python -I fig_noise_floor_family_v6.py
"""
import datetime as dt
import hashlib
import importlib.util
import json
import os

import matplotlib.transforms as mtransforms
import numpy as np
from matplotlib.patches import Rectangle
import pandas as pd

V6 = os.path.dirname(os.path.abspath(__file__))
HERE = os.path.dirname(V6)  # noise_floor_family: cached tables
MR = os.path.dirname(HERE)  # merge_rule
DR = os.path.join(MR, "de_reproducibility")
PE = "/space/grp/rschwartz/rschwartz/psychENCODE-reanalysis"
PLAIN_DIR = f"{PE}/results_v2.2.0_limma_10cohort_2026-12/de_10cohort"
PLAIN_CORR = f"{PLAIN_DIR}/comparison/subclass/average_corr/combined/combined_filtered_corr.tsv"
PLAIN_SUMMARY = f"{PLAIN_DIR}/de_agreement_vs_annotation/celltype_summary.tsv"
MERGED_TAB = f"{PE}/results_subclassvasc_limma_10cohort_2026-12-09/de_10cohort/merged/de_agreement/celltype_merged.tsv"
FOUR = ("Endothelial", "Pericyte", "SMC", "VLMC")
FOUR_F1 = "Endothelial + Pericyte + SMC + VLMC"
FOUR_REPRO = "Vascular (subclassvasc run)"
FOUR_DE = "brain.vascular.cell"

_spec = importlib.util.spec_from_file_location("nff", f"{HERE}/noise_floor_family.py")
nff = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(nff)
fs, plt, Line2D = nff.fs, nff.plt, nff.Line2D
FAMPAL, FAMSHORT, FALLBACK, FLOOR, LINE, short = nff.FAMPAL, nff.FAMSHORT, nff.FALLBACK, nff.FLOOR, nff.LINE, nff.short


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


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


def agreement_tables(dbt):
    """Per benchmark type: pooled agreement with author DE (mean rho of moderated t over 8 contrasts; mean over the
    author types mapped to the type). log2FC version kept for the check against celltype_summary.tsv."""
    c = pd.read_csv(PLAIN_CORR, sep="\t")
    per_author = c.groupby("ct_author").agg(rho_t=("spearman_stat", "mean"), rho_lfc=("spearman_log2FoldChange", "mean"),
                                           n_contrasts=("contrast", "nunique"))
    assert (per_author.n_contrasts == 8).all()
    summ = pd.read_csv(PLAIN_SUMMARY, sep="\t").set_index("ct_author").mean_rho
    assert np.allclose(per_author.rho_lfc.reindex(summ.index), summ, atol=1e-6), "log2FC mean differs from summary"
    m = dbt.set_index("ct_author").benchmark_type
    per_author["benchmark_type"] = m.reindex(per_author.index)
    assert per_author.benchmark_type.notna().all()
    per_type = per_author.groupby("benchmark_type").agg(
        rho_t=("rho_t", "mean"), rho_log2fc=("rho_lfc", "mean"),
        author_types=("rho_t", lambda s: ";".join(s.index)))
    mt = pd.read_csv(MERGED_TAB, sep="\t").set_index("celltype")
    assert mt.loc[FOUR_DE, "author_types"] == "Endo;PC;SMC;VLMC"
    return per_type, float(mt.loc[FOUR_DE, "mean_rho_t"]), float(mt.loc[FOUR_DE, "mean_rho_log2FC"])


def figure(ad, top5, cand, X99, ptab, groups, nde, mvm, f1g, agr, agr_four):
    out, capf = f"{V6}/fig_noise_floor_family.png", f"{V6}/fig_noise_floor_family.md"
    show = cand[(cand.s >= 0.5 * X99) | cand.above_floor_2plus].copy()
    show["four"] = False
    famorder = [f for f in FAMSHORT if f in set(show.family_A)]
    vfam = show.loc[(show.A == "Pericyte") & (show.B == "VLMC"), "family_A"].item()
    f1d = f1g[f1g.setting == "deployed"].set_index("group").f1
    four = pd.DataFrame([dict(A=FOUR_F1, B="", family_A=vfam, s=np.nan, four=True, f1_merged=f1d[FOUR_F1])])
    # row 0 is at the bottom: first family on top, highest confusion on top; four-way row at the bottom of vascular
    parts = []
    for f in famorder[::-1]:
        p = show[show.family_A == f].sort_values("s")
        parts.append(pd.concat([four, p]) if f == vfam else p)
    show = pd.concat(parts).reset_index(drop=True)
    pairs = show[~show.four]
    types = []
    for f in famorder:
        for r in pairs[pairs.family_A == f].sort_values("s", ascending=False).itertuples():
            for t, v in ((r.A, r.f1_A), (r.B, r.f1_B)):
                if pd.notna(v) and t not in types:
                    types.append(t)
    assert all(t in types for t in FOUR)
    tcol = {t: (FALLBACK[t], "fallback") if t in FALLBACK else (fs.color(t, "class"), "palette") for t in types}
    for f in famorder:
        cs = [tcol[t][0] for t in types if t in set(pairs[pairs.family_A == f][["A", "B"]].values.ravel())]
        assert len(cs) == len(set(cs)), f"repeated colour within {f}"

    def members(r):
        return list(FOUR) if r.four else [r.A, r.B]

    def rowlabel(r):
        return " + ".join(short(t) for t in FOUR) if r.four else f"{short(r.A)} – {short(r.B)}"

    W = fs.FULL_W * 1.65
    fig = plt.figure(figsize=(W, fs.FULL_W * (0.62 + 0.04 * len(show))))
    gsp = fig.add_gridspec(1, 4, width_ratios=[1.35, 1, 1, 1.3], left=0.2, right=0.97, bottom=0.25, top=0.96,
                           wspace=0.26)
    ax, bx, cx, dx = (fig.add_subplot(gsp[i]) for i in range(4))
    rng = np.random.default_rng(0)
    y0 = -1.8
    v = 100 * ad.s.values
    ax.boxplot([v], positions=[y0], vert=False, widths=0.9, showfliers=False, medianprops=dict(color="black"),
               boxprops=dict(color="#555555"), whiskerprops=dict(color="#555555"), capprops=dict(color="#555555"))
    jit = pd.Series(rng.uniform(-0.35, 0.35, len(v)), index=ad.index)
    ax.scatter(v, y0 + jit.values, s=9, c=FLOOR, alpha=0.7, lw=0, zorder=3)
    out_pairs = top5[top5.s >= X99].head(3)
    place = [("left", "top", -0.55, None), ("left", "bottom", 0.5, None), ("right", "top", -0.55, 100 * X99)]
    for (ha, va, dy, xl), r in zip(place, out_pairs.itertuples()):
        i = ad.index[(ad.A == r.A) & (ad.B == r.B)].item()
        ax.scatter(100 * r.s, y0 + jit[i], s=14, c="black", lw=0, zorder=4)
        ax.annotate(f"{short(r.A)}–{short(r.B)}", (100 * r.s if xl is None else xl, y0 + dy),
                    xytext=(-4 if xl is not None else -2, 0), textcoords="offset points", ha=ha, va=va, zorder=5)
    for k, r in enumerate(show.itertuples()):
        if r.four:  # no confusion value for the four-way row
            continue
        col = fs.color(FAMPAL[r.family_A], "family")
        ax.plot([100 * r.ci_lo, 100 * r.ci_hi], [k, k], color=col, lw=1.6)
        ax.scatter(100 * r.s, k, s=30, color=col, zorder=4, marker="o" if r.above_floor_2plus else "D",
                   edgecolor="white", lw=0.4)
    tr = mtransforms.blended_transform_factory(fig.transFigure, ax.transData)
    for f in famorder:
        ks = show.index[show.family_A == f]
        fig.add_artist(Rectangle((0.012, ks.min() - 0.42), 0.014, ks.max() - ks.min() + 0.84, transform=tr,
                                 color=fs.color(FAMPAL[f], "family"), lw=0, clip_on=False))
    ax.axvline(100 * X99, color=LINE, lw=1.2, ls="--", zorder=1)
    ax.annotate(f"Noise floor {100 * X99:.1f}%", (100 * X99, len(show) - 0.3), xytext=(-3, 0),
                textcoords="offset points", color=LINE, va="bottom", ha="right")
    ax.set_xscale("symlog", linthresh=1)
    ax.set_xlim(-0.2, 100)
    ax.set_xticks([0, 1, 3, 10, 30, 100], ["0", "1", "3", "10", "30", "100"])
    ax.set_yticks(list(range(len(show))) + [y0], [rowlabel(r) for r in show.itertuples()]
                  + [f"Pairs that should\nbe distinct ({len(ad)})"])
    ax.set_ylim(y0 - 1.6, len(show) + 1.2)
    ax.set_xlabel("Confusion, max of both directions (%)")

    def dots(axis, k, vals, merged):
        """grey line through the dots and the merged value; one dot per type; black bar if merged is not NaN"""
        xs = [x for _, x in vals if pd.notna(x)] + ([merged] if pd.notna(merged) else [])
        if not xs:
            return
        axis.plot([min(xs), max(xs)], [k, k], color="#BDBDBD", lw=1, zorder=1)
        for t, x in vals:
            if pd.notna(x):
                axis.scatter(x, k, s=26, facecolor=tcol[t][0], edgecolor="#333333", lw=0.6, zorder=2)
        if pd.notna(merged):
            axis.scatter(merged, k, s=40, color="black", marker="|", zorder=3, lw=2)

    for k, r in enumerate(show.itertuples()):
        vals = [(t, f1d[t]) for t in FOUR] if r.four else [(r.A, r.f1_A), (r.B, r.f1_B)]
        dots(bx, k, vals, r.f1_merged)
    lo = min(0.4, np.floor(10 * np.nanmin(pairs[["f1_A", "f1_B", "f1_merged"]].values)) / 10)
    bx.set_xlim(lo - 0.05, 1.02)
    bx.set_xlabel("Deployed F1")

    # C: DE reproducibility (mean Spearman rho of moderated t between cohort pairs), matched cohort pairs
    mvi = mvm.set_index("merge")
    crow = []
    for k, r in enumerate(show.itertuples()):
        mem = [short(t) for t in members(r)]
        key = FOUR_REPRO if r.four else next((m for m in mvi.index if set(mvi.loc[m, "members"].split(" + ")) == set(mem)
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
    cx.set_xlabel("DE reproducibility (ρ)")
    cx.annotate("Cohort\npairs", (1.0, len(show) - 0.3), xycoords=("axes fraction", "data"), xytext=(2, 0),
                textcoords="offset points", va="bottom", ha="left", color="#555555")

    # D: agreement with the published DE, all cohorts pooled; merged marker only for the four-way merge
    drow = []
    for k, r in enumerate(show.itertuples()):
        vals = [(t, agr.rho_t.get(t, np.nan)) for t in members(r)]
        vm = agr_four if r.four else np.nan
        drow.append((rowlabel(r), *[x for _, x in vals] + [np.nan] * (4 - len(vals)), vm))
        dots(dx, k, vals, vm)
    dv = np.array([x for c in drow for x in c[1:]], dtype=float)
    dx.set_xlim(np.floor(10 * np.nanmin(dv)) / 10 - 0.03, 1.01)
    dx.set_xlabel("Agreement with published DE\n(all cohorts pooled)")

    for a in (bx, cx, dx):
        a.set_ylim(ax.get_ylim())
        a.set_yticks([])
        a.spines["left"].set_visible(False)

    h = [Line2D([], [], color=FLOOR, marker="o", ls="", ms=4),
         Line2D([], [], color="#555555", marker="o", ls="", ms=5),
         Line2D([], [], color="#555555", marker="D", ls="", ms=5),
         Line2D([], [], color="black", marker="|", ls="", ms=8, mew=2)]
    labs = ["Pair that should be distinct", "Above the noise floor in 2 or more studies",
            "Above the noise floor in fewer than 2 studies", "If merged (B, C, D)"]
    H = fig.get_size_inches()[1]
    fig.legend(h, labs, loc="lower center", ncol=2, bbox_to_anchor=(0.5, 0.95 / H + 0.01), handletextpad=0.4,
               columnspacing=1.0)
    ht = [Line2D([], [], marker="o", ls="", ms=5.5, mfc=tcol[t][0], mec="#333333", mew=0.6) for t in types]
    fig.legend(ht, [short(t) for t in types], loc="lower center", ncol=9, bbox_to_anchor=(0.5, 0.0),
               handletextpad=0.2, columnspacing=0.8, title="Each type (B, C, D), coloured by cell type")
    label_blocks(fig, ax, tr, [(FAMSHORT[f], show.index[show.family_A == f].min(),
                                show.index[show.family_A == f].max()) for f in famorder], w_strip=0.014)
    rr = fig.canvas.get_renderer()
    strip_x1 = fig.transFigure.transform((0.012 + 0.014, 0))[0]
    for t in ax.get_yticklabels():
        assert t.get_window_extent(rr).x0 > strip_x1 + 2, f"tick label {t.get_text()!r} overlaps the sidebar"
    fs.letter(fig, 0.05, H - 0.05, "A")
    for a, L in ((bx, "B"), (cx, "C"), (dx, "D")):
        fs.letter(fig, W * (a.get_position().x0 + 0.005), H - 0.05, L)
    fs.save(fig, out, qa_json=f"{V6}/fig_noise_floor_family_qa.json")

    p = ptab.set_index(["floor_set", "statistic"]).value
    words = "zero one two three four five six seven eight nine ten".split()
    npass = int(pairs.above_floor_2plus.sum())
    outs = ", ".join(f"{short(r.A)}–{short(r.B)}" for r in out_pairs.itertuples())
    cr = pd.DataFrame([c for c in crow if c[1] != FOUR_REPRO and c[2]], columns=["m", "k", "n", "a", "b", "c", "d", "rm"])
    gain = cr.rm - cr[["a", "b"]].max(axis=1)
    nodata = [c[0].replace(" + ", "–") for c in crow if not c[2]]
    fr = mvi.loc[FOUR_REPRO]
    no_d = sorted({short(t) for r in show.itertuples() for t in members(r) if pd.isna(agr.rho_t.get(t, np.nan))})
    multi = {short(t): len(agr.author_types[t].split(";")) for t in agr.index if t in types
             and ";" in agr.author_types[t]}
    d_types = [agr.rho_t[t] for t in types if pd.notna(agr.rho_t.get(t, np.nan))]
    cap = f"""# fig_noise_floor_family.png

![](fig_noise_floor_family.png)

**What it is.** Panel A shows the confusion between the two types of each candidate pair (types that share a family_cell_type in the pipeline rename table; larger of the two directions, averaged per sample, then per study, then across studies; line: 95% bootstrap interval over samples; colour: family, also shown as the sidebar left of the labels, where rows of one family form a block named beside it) above the {len(ad)} pairs of types from different families, which should be distinct (grey). Panel B shows deployed F1 for each type (dots coloured by cell type) and if merged (black bar); deployed whole-cortex reference only. Panel C shows how reproducible PsychENCODE DE is between cohort pairs for each type and the merged type (Spearman ρ of per-cohort limma moderated t between pairs of cohorts, averaged per contrast and then over age, sex and disorder contrasts, on the cohort pairs where all types and the merge were fitted; number at right). Panel D shows how well the DE of each pipeline type agrees with the published DE of the matching author type, with all ten cohorts pooled into one DE (unlike C, which compares cohort pairs): Spearman ρ of the limma moderated t between pipeline-label and author-label DE, averaged over eight contrasts ({", ".join(f"{k} averages {v} author types" for k, v in multi.items())}). The bottom vascular row, Endo + PC + SMC + VLMC, is the four-way vascular merge: A is left empty (no single confusion value for four types; the pairwise values are in the rows above), B and C show the four types and the merged label, and D shows the four types and the merged DE of the subclassvasc run. Only this merge has a merged DE, so it is the only row with a black bar in D. In D, the PC and SMC dots nearly coincide (ρ {agr.rho_t['Pericyte']:.2f} and {agr.rho_t['SMC']:.2f}).

**How to read it.** The dashed line is the noise floor ({100 * X99:.1f}%), the 99th percentile of confusion among pairs that should be distinct ({100 * p[('without one-study pairs', 'p99')]:.1f}% without pairs whose confusion comes from one study; p95 {100 * p[('all assumed distinct', 'p95')]:.2f}%). Black named dots are the floor pairs at or above the line ({outs or 'none'}). Circles are pairs above the floor in two or more studies, diamonds in fewer. The x axis of A is linear below 1% and logarithmic above.

**What it shows.** {words[npass].capitalize() if npass <= 10 else npass} candidate pairs were above the noise floor in two or more studies; pooling them would give {nde} DE types (today 18): {"; ".join(" + ".join(short(t) for t in g) for g in groups) or "none"}. In C, DE reproducibility was low for every type of the pairs (ρ {cr[['a', 'b']].min().min():.2f} to {cr[['a', 'b']].max().max():.2f}); the merged type differed from the more reproducible of its two types by {gain.min():+.2f} to {gain.max():+.2f}. {' and '.join(nodata)} have no value in C (fewer than ten donors with ten or more cells in two cohorts). The four-way vascular label reached ρ {fr.rho_merged:.2f} on {int(fr.n_matched_pairs)} cohort pairs, against {fr[['rho_Endo', 'rho_PC', 'rho_SMC', 'rho_VLMC']].min():.2f} to {fr[['rho_Endo', 'rho_PC', 'rho_SMC', 'rho_VLMC']].max():.2f} for its four types; F1 was {f1d[FOUR_F1]:.2f}. In D, agreement ranged from {min(d_types):.2f} to {max(d_types):.2f} over the types; the four vascular types ranged from {min(agr.rho_t[t] for t in FOUR):.2f} to {max(agr.rho_t[t] for t in FOUR):.2f} and the merged vascular label reached {agr_four:.2f}. {", ".join(no_d[:-1]) + " and " + no_d[-1] if len(no_d) > 1 else no_d[0]} have no published DE to compare with and no dot in D.

Source: `fig_noise_floor_family_v6.py`; tables in `..` (written by `../noise_floor_family.py`), `../../f1_groups.tsv`, `../../de_by_type.tsv`, `../../de_reproducibility/merge_vs_members.tsv` (written by `summarize_reproducibility.py`), `{PLAIN_CORR}` and `{MERGED_TAB}`. Panel values: `panel_c_values.tsv`, `panel_d_values.tsv`. Colours: `benchmark-post-hoc/manuscript_palette.tsv` (family level in A; class level in B to D, with fallback colours listed in the script for {", ".join(short(t) for t in types if tcol[t][1] == "fallback")}).
"""
    open(capf, "w").write(cap)
    return out, capf, crow, drow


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
    ins["f1_groups.tsv"] = f"{MR}/f1_groups.tsv"
    ins["de_by_type.tsv"] = f"{MR}/de_by_type.tsv"
    ins["plain_corr"], ins["plain_summary"], ins["merged_de"] = PLAIN_CORR, PLAIN_SUMMARY, MERGED_TAB
    mvm = pd.read_csv(ins["merge_vs_members.tsv"], sep="\t")
    f1g = pd.read_csv(ins["f1_groups.tsv"], sep="\t")
    agr, agr_four, agr_four_lfc = agreement_tables(pd.read_csv(ins["de_by_type.tsv"], sep="\t"))
    png, cap, crow, drow = figure(ad, top5, cand, X99, ptab, groups, int(r.n_de_types), mvm, f1g, agr, agr_four)
    pd.DataFrame(crow, columns=["row", "merge_vs_members_row", "matched_cohort_pairs", "rho_1", "rho_2", "rho_3",
                                "rho_4", "rho_merged"]).to_csv(f"{V6}/panel_c_values.tsv", sep="\t", index=False,
                                                               float_format="%.4f")
    pd.DataFrame(drow, columns=["row", "agree_1", "agree_2", "agree_3", "agree_4", "agree_merged"]).to_csv(
        f"{V6}/panel_d_values.tsv", sep="\t", index=False, float_format="%.4f")
    agr.to_csv(f"{V6}/panel_d_by_type.tsv", sep="\t", float_format="%.4f")
    with open(f"{V6}/panel_d_by_type.tsv", "a") as fh:
        fh.write(f"{FOUR_F1} (subclassvasc merged)\t{agr_four:.4f}\t{agr_four_lfc:.4f}\tEndo;PC;SMC;VLMC\n")
    outs = (png, cap, f"{V6}/panel_c_values.tsv", f"{V6}/panel_d_values.tsv", f"{V6}/panel_d_by_type.tsv",
            f"{V6}/fig_noise_floor_family_qa.json")
    json.dump({"script": os.path.abspath(__file__), "script_sha256": sha(os.path.abspath(__file__)),
               "reused_code": {nff.__file__: sha(nff.__file__)},
               "data_version": "census 2024-07-01; human; scvi_rf; ref_500; cutoff 0; deployed whole_cortex; "
                               "relabel_2026-11-20 scoring; tables from ../manifest.json; panel D: PsychENCODE "
                               "10-cohort limma-voom, sc-annotation-pipeline v2.2.0 subclass labels "
                               "(results_v2.2.0_limma_10cohort_2026-12) and subclassvasc merged labels "
                               "(results_subclassvasc_limma_10cohort_2026-12-09)",
               "palette_sha256": sha(fs.PALETTE_TSV),
               "inputs_sha256": {p: sha(p) for p in ins.values()},
               "inputs_mtime": {p: dt.datetime.fromtimestamp(os.path.getmtime(p)).astimezone().isoformat()
                                for p in ins.values()},
               "outputs_sha256": {p: sha(p) for p in outs},
               "started": started, "finished": dt.datetime.now().astimezone().isoformat(timespec="seconds")},
              open(f"{V6}/manifest.json", "w"), indent=1)
    print(open(cap).read())


if __name__ == "__main__":
    main()
