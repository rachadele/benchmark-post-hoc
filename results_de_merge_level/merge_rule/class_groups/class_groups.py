#!/usr/bin/env python3
"""Whole-class merge test with the data-driven rule, human and mouse (Rachel, 2026-12-11).

Classes: class_cell_type of the pipeline rename tables (sc-annotation-pipeline-rachel-dev/assets). Human benchmark
types map to subclass_cell_type through ../noise_floor_family/type_family.tsv; mouse types map through the census
author map (as merge_rule_mouse.families()). Members: types of the class with author cells in the deployed setting.

Deployed setting only: whole cortex reference, scVI RF, 500 reference cells per type, cutoff 0. Reads cached count
tables only (../counts_scvi_rf_500.tsv.gz, ../../merge_rule_mouse/counts_mouse_scvi_rf_500.tsv.gz).

For a group G and member m:
  confusion into the rest = proportion of author m cells called any other member of G, per sample (denominator: all
    predictions on m cells, as noise_floor_cross_only.rate_arrays); mean per study; mean across studies.
  noisy = that per-study confusion is above the noise floor in >= 2 studies (human floor 0.0467, p99 of
    ../noise_floor_family/floor.tsv; mouse 0.0964, ../../merge_rule_mouse/threshold.tsv). Otherwise clean.
  own F1 and merged F1 per sample, then per study, then across studies (f1_gain_ci.per_sample_f1); paired difference
    merged - own in samples with author m cells; 95% interval from 2000 resamples (studies, then samples within
    studies; seed 1), as ../f1_gain_ci/f1_gain_ci.py.
  hurt = mean difference < 0 or the whole interval below 0 (hi < 0).
Group merge supported only if every member is noisy and no member is hurt. For classes that are not supported, every
sub-group of 2 or more members is tested the same way and the largest supported sub-groups are listed.

Run: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python -I class_groups.py
     (--figure-only redraws the figure and caption from the cached TSVs without rewriting them)
"""
import datetime as dt
import hashlib
import importlib.util
import itertools as it
import json
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
MR = os.path.dirname(HERE)
BPH = os.path.dirname(os.path.dirname(MR))
sys.path.insert(0, BPH)
import figstyle as fs  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

_spec = importlib.util.spec_from_file_location("fgc", f"{MR}/f1_gain_ci/f1_gain_ci.py")
fgc = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(fgc)

ASSETS = "/space/grp/rschwartz/rschwartz/sc-annotation-pipeline-rachel-dev/assets"
CMAP_MM = "/space/grp/rschwartz/rschwartz/annotation-benchmark/meta/census_map_mouse_author.tsv"
FIG_DIR = f"{MR}/figure"
FIG, CAP, FIG_QA = f"{FIG_DIR}/merge_rule_classes.png", f"{FIG_DIR}/merge_rule_classes.md", f"{HERE}/figure_qa.json"
DEPLOYED, MIN_STUDIES = "whole_cortex", 2
COL_X = (1.45, 1.82)  # right edges of the Studies and Cells columns, in panel B axes fractions
SETS = {
    "human": dict(counts=f"{MR}/counts_scvi_rf_500.tsv.gz", rename=f"{ASSETS}/rename_cells_homo_sapiens.tsv",
                  typemap=f"{MR}/noise_floor_family/type_family.tsv", floor_tsv=f"{MR}/noise_floor_family/floor.tsv"),
    "mouse": dict(counts=f"{BPH}/results_de_merge_level/merge_rule_mouse/counts_mouse_scvi_rf_500.tsv.gz",
                  rename=f"{ASSETS}/rename_cells_mus_musculus.tsv", typemap=CMAP_MM,
                  floor_tsv=f"{BPH}/results_de_merge_level/merge_rule_mouse/threshold.tsv"),
}
F1_CHECK = f"{MR}/f1_gain_ci/f1_gain_ci.tsv"
SHORT = {"Endothelial": "Endo", "Pericyte": "PC", "deep layer non-IT": "deep layer", "brain vascular cell": "vascular",
         "hippocampal neuron": "hippocampal", "immune": "immune"}
CLASS_COL = {"deep layer non-IT": fs.color("deep layer non-IT", "class"), "brain vascular cell": fs.color("Vascular", "class"),
             "hippocampal neuron": fs.color("Hippocampal neuron", "class"), "immune": fs.color("Immune", "class")}


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


def short(t):
    return SHORT.get(t, t)


def floor(org, p):
    t = pd.read_csv(p, sep="\t")
    if org == "human":
        return float(t[(t.floor_set == "all assumed distinct") & (t.statistic == "p99")].value.item())
    return float(t.X.item())


def class_of(org, cfg, types):
    rn = pd.read_csv(cfg["rename"], sep="\t")
    if org == "human":
        tm = pd.read_csv(cfg["typemap"], sep="\t")
        cls = rn.drop_duplicates("subclass_cell_type").set_index("subclass_cell_type").class_cell_type
        m = {r.benchmark_type: cls[r.subclass_cell_type] for r in tm.itertuples()}
    else:
        cm = pd.read_csv(cfg["typemap"], sep="\t")[["author_cell_type", "subclass"]]
        j = cm.merge(rn[["author_cell_type", "class_cell_type"]], on="author_cell_type").drop_duplicates(["subclass", "class_cell_type"])
        assert not j.subclass.duplicated().any()
        m = dict(zip(j.subclass, j.class_cell_type))
    return {t: m[t] for t in types if t in m}


def confusion(c, m, others, studies):
    """per-study mean of the per-sample proportion of author m cells called any of `others`."""
    d = c[c.author_subclass == m]
    s = d.assign(hit=d.n * d.predicted_subclass.isin(others)).groupby(["study", "query"])[["hit", "n"]].sum()
    s = s[s.n > 0]
    per = (s.hit / s.n).groupby(level="study").mean()
    return per.reindex(studies)


def evaluate(c, group, X, samples, st, studies):
    """per-member rows for one group; returns (rows, supported)."""
    fm = fgc.per_sample_f1(c, group, samples).to_numpy()
    f1_merged = fgc.hier_mean(fm, st)
    rows = []
    for m in group:
        per = confusion(c, m, [o for o in group if o != m], studies)
        fo = fgc.per_sample_f1(c, (m,), samples).to_numpy()
        d = fm - fo
        ok = ~np.isnan(d)
        lo, hi = fgc.boot(d, st, np.random.default_rng(fgc.SEED), True)
        n_above = int((per > X).sum())
        diff = fgc.hier_mean(d, st)
        rows.append(dict(member=m, f1_own=fgc.hier_mean(fo, st), confusion_into_rest=per.mean(),
                         n_studies=int(per.notna().sum()), n_samples=int(ok.sum()), studies_above_floor=n_above,
                         per_study_confusion="; ".join(f"{k}={v:.3f}" for k, v in per.dropna().items()),
                         status="noisy" if n_above >= MIN_STUDIES else "clean",
                         f1_merged=f1_merged, diff_merged_minus_own=diff, ci_lo=lo, ci_hi=hi,
                         hurt=bool(diff < 0 or hi < 0)))
    t = pd.DataFrame(rows)
    return t, bool((t.status == "noisy").all() and not t.hurt.any())


def reason(t, X, untestable):
    bits = []
    for r in t.itertuples():
        if r.status == "clean":
            why = (f"has author cells in only {r.n_studies} study" if r.n_studies < MIN_STUDIES else
                   f"is identified cleanly (F1 {r.f1_own:.2f}, {100 * r.confusion_into_rest:.0f}% confusion with the "
                   f"others; above the floor in {r.studies_above_floor} of {r.n_studies} studies)")
            if r.n_studies < MIN_STUDIES:
                why += f" (F1 {r.f1_own:.2f}, {100 * r.confusion_into_rest:.0f}% confusion), so it cannot be shown to be noisy"
            bits.append(f"{r.member} {why}")
        if r.hurt:
            bits.append(f"{r.member} F1 decreases when merged ({r.f1_own:.2f} to {r.f1_merged:.2f}, "
                        f"interval {r.ci_lo:+.2f} to {r.ci_hi:+.2f})")
    if not bits:
        s = "every member is confused with the others above the floor in 2 or more studies and none has lower F1 merged"
    else:
        s = "; ".join(bits)
    if untestable:
        s += f" ({' and '.join(untestable)} had no author cells and {'was' if len(untestable) == 1 else 'were'} not tested)"
    return s[0].upper() + s[1:] + "."


def run(org, cfg):
    X = floor(org, cfg["floor_tsv"])
    c = pd.read_csv(cfg["counts"], sep="\t", dtype={"n": int})
    c = c[(c.reference == DEPLOYED) & (c.n > 0)]
    samples = pd.MultiIndex.from_frame(c[["study", "query"]].drop_duplicates().sort_values(["study", "query"]))
    st = samples.get_level_values("study").to_numpy()
    studies = sorted(np.unique(st))
    author_types = set(c.author_subclass)
    rn_types = list(pd.read_csv(cfg["typemap"], sep="\t").iloc[:, :2].iloc[:, 0 if org == "human" else 1].unique())
    cls = class_of(org, cfg, rn_types)
    classes = {}
    for t, k in cls.items():
        classes.setdefault(k, []).append(t)
    members, verdicts, subs = [], [], []
    for k, ts in classes.items():
        with_cells = [t for t in ts if t in author_types]
        untestable = [t for t in ts if t not in author_types]
        if len(ts) < 2:
            continue
        base = dict(organism=org, class_cell_type=k, members=" + ".join(with_cells),
                    no_author_cells=" + ".join(untestable), n_members=len(with_cells))
        if len(with_cells) < 2:
            verdicts.append(dict(base, verdict="not tested", f1_merged=np.nan,
                                 reason=("No member has" if not with_cells else "Only one member has") + " author cells, so there is nothing to merge."))
            continue
        t, ok = evaluate(c, tuple(with_cells), X, samples, st, studies)
        members.append(t.assign(organism=org, class_cell_type=k, floor=X))
        best = ""
        if not ok:
            found = []
            for n in range(len(with_cells) - 1, 1, -1):
                for g in it.combinations(with_cells, n):
                    tg, okg = evaluate(c, g, X, samples, st, studies)
                    subs.append(dict(organism=org, class_cell_type=k, subgroup=" + ".join(g), size=n, supported=okg,
                                     f1_merged=tg.f1_merged.iloc[0],
                                     members_noisy=", ".join(tg[tg.status == "noisy"].member),
                                     members_clean=", ".join(tg[tg.status == "clean"].member),
                                     members_hurt=", ".join(tg[tg.hurt].member),
                                     min_diff=tg.diff_merged_minus_own.min()))
                    if okg and not any(set(g) <= set(f) for f in found):
                        found.append(g)
            best = "; ".join(" + ".join(g) for g in found) or "none"
        verdicts.append(dict(base, verdict="class merge supported" if ok else "not supported",
                             f1_merged=t.f1_merged.iloc[0], reason=reason(t, X, untestable),
                             largest_supported_subgroups=best))
    return X, pd.concat(members), pd.DataFrame(verdicts), pd.DataFrame(subs), len(samples), len(studies)


def check_pairs(subs, members):
    """merged F1 of two-member groups must reproduce ../f1_gain_ci/f1_gain_ci.tsv."""
    ref = pd.read_csv(F1_CHECK, sep="\t")
    dev, n = 0.0, 0
    groups = pd.concat([subs[["organism", "subgroup", "f1_merged"]],
                        members.groupby(["organism", "class_cell_type"]).agg(
                            subgroup=("member", " + ".join), f1_merged=("f1_merged", "first")).reset_index()])
    for r in ref.itertuples():
        for g in (f"{r.A} + {r.B}", f"{r.B} + {r.A}"):
            hit = groups[(groups.organism == r.organism) & (groups.subgroup == g)]
            if len(hit):
                dev, n = max(dev, abs(hit.f1_merged.iloc[0] - r.f1_merged)), n + 1
    assert dev < 1e-3, dev
    return dev, n


def support(org):
    """studies and total author cells per member, deployed whole_cortex reference only (one count per cell)."""
    c = pd.read_csv(SETS[org]["counts"], sep="\t", dtype={"n": int})
    c = c[(c.reference == DEPLOYED) & (c.n > 0)]
    return c.groupby("author_subclass").agg(n_cells=("n", "sum"), n_studies_cells=("study", "nunique"))


def figure(mem, ver, floors):
    sup = pd.concat([support(o).assign(organism=o) for o in SETS]).reset_index().rename(columns={"author_subclass": "member"})
    mem = mem.merge(sup, on=["organism", "member"], how="left")
    m = mem.merge(ver[["organism", "class_cell_type", "verdict"]], on=["organism", "class_cell_type"])
    blocks, rows = [], []
    order = [(o, k) for o, k in ver[ver.verdict != "not tested"][["organism", "class_cell_type"]].itertuples(index=False)]
    y = 0
    for o, k in order[::-1]:  # bottom to top
        d = m[(m.organism == o) & (m.class_cell_type == k)].sort_values("f1_own", ascending=False)
        lo = y
        for r in d.itertuples():
            rows.append((y, r))
            y += 1
        v = ver[(ver.organism == o) & (ver.class_cell_type == k)].verdict.item()
        blocks.append((o, k, v, lo, y - 1))
        y += 0.6
    H = 0.62 + 0.30 * y
    fig = plt.figure(figsize=(fs.FULL_W, H))
    left, gap, wA, wB = 0.28, 0.05, 0.27, 0.20
    axA = fig.add_axes([left, 1.15 / H, wA, 1 - 1.55 / H])
    axB = fig.add_axes([left + wA + gap, 1.15 / H, wB, 1 - 1.55 / H], sharey=axA)
    ylim = (-0.7, y - 0.6 + 0.1)
    for r_y, r in rows:
        col = CLASS_COL[r.class_cell_type]
        per = [float(v.split("=")[1]) for v in r.per_study_confusion.split("; ") if v]
        axA.scatter([100 * p for p in per], [r_y] * len(per), s=10, color="#9a9a9a", zorder=2, lw=0)
        axA.scatter(100 * r.confusion_into_rest, r_y, s=42, zorder=4, color=col, edgecolor=col, lw=1.4)
        axB.scatter(r.f1_own, r_y, s=42, zorder=4, color=col, edgecolor=col, lw=1.4)
        axB.text(COL_X[0], r_y, f"{r.n_studies_cells}", transform=axB.get_yaxis_transform(), ha="right",
                 va="center", color="#333333")
        axB.text(COL_X[1], r_y, f"{r.n_cells:,}", transform=axB.get_yaxis_transform(), ha="right", va="center",
                 color="#333333")
        axB.scatter(r.f1_merged, r_y, s=120, marker="|", color="black", lw=2.2, zorder=5)
        left_of = r.f1_own < r.f1_merged
        axB.annotate(f"{r.f1_own:.2f}", (r.f1_own, r_y), xytext=(-8 if left_of else 8, 0), textcoords="offset points",
                     ha="right" if left_of else "left", va="center", color="#333333")
    for o, k, v, lo, hi in blocks:  # merged F1 once per class, right of the bar on a row whose own F1 is lower
        b = [(r_y, r) for r_y, r in rows if lo <= r_y <= hi]
        r_y, r = min(b, key=lambda t: t[1].f1_own)
        axB.annotate(f"{r.f1_merged:.2f}", (r.f1_merged, r_y), xytext=(8, 0), textcoords="offset points",
                     ha="left", va="center", color="black", fontweight="bold")
    for o, k, v, lo, hi in blocks:
        axA.plot([100 * floors[o]] * 2, [lo - 0.45, hi + 0.45], ls="--", color="#555555", lw=1, zorder=3)
    axA.set_yticks([r_y for r_y, _ in rows])
    axA.set_yticklabels([short(r.member) for _, r in rows])
    axA.set_ylim(*ylim)
    axA.set_xlim(-2, 102)
    axA.set_xlabel("Cells called another\nclass member (%)")
    axB.set_xlabel("F1")
    axB.set_xlim(0, 1.2)
    axB.set_xticks([0, 0.5, 1.0])
    plt.setp(axB.get_yticklabels(), visible=False)
    for a in (axA, axB):
        a.grid(axis="x", color="#eeeeee", lw=0.6, zorder=0)
    # class sidebar with names beside it
    tr = axA.get_yaxis_transform()
    fig.canvas.draw()
    rr = fig.canvas.get_renderer()
    tick_x0 = min(t.get_window_extent(rr).x0 for t in axA.get_yticklabels()) / fig.bbox.width
    sx = tick_x0 - 0.018
    import matplotlib.transforms as mt
    btr = mt.blended_transform_factory(fig.transFigure, axA.transData)
    for o, k, v, lo, hi in blocks:
        fig.patches.append(plt.Rectangle((sx, lo - 0.42), 0.008, hi - lo + 0.84, transform=btr,
                                         color=CLASS_COL[k], clip_on=False))
        lab = f"{o.capitalize()}\n{short(k)}"
        fig.text(sx - 0.008, (lo + hi) / 2, lab, transform=btr, ha="right", va="center", color="#333333")
    fs.letter(fig, 0.05, H - 0.05, "A")
    fs.letter(fig, (left + wA + gap - 0.04) * fs.FULL_W, H - 0.05, "B")
    for x, lab in zip(COL_X, ("Studies", "Cells")):
        axB.text(x, ylim[1] + 0.15, lab, transform=axB.get_yaxis_transform(), ha="right", va="bottom",
                 fontweight="bold", color="#333333")
    hA = [Line2D([], [], marker="o", ls="", color="#555555", ms=7, label="Mean across studies"),
          Line2D([], [], marker="o", ls="", color="#9a9a9a", ms=4, label="One study's value"),
          Line2D([], [], ls="--", color="#555555", label="Noise floor"),
          Line2D([], [], marker="|", ls="", color="black", ms=11, mew=2.2, label="F1 of one label for the class")]
    fig.legend(handles=hA, loc="lower center", ncol=2, bbox_to_anchor=(0.5, 0.0), handletextpad=0.3,
               columnspacing=1.0)
    qa = fs.save(fig, FIG, qa_json=FIG_QA)
    return qa


def caption(mem, ver, floors):
    tested = ver[ver.verdict != "not tested"][["organism", "class_cell_type"]].itertuples(index=False)
    parts = []
    for o, k in tested:
        d = mem[(mem.organism == o) & (mem.class_cell_type == k)].sort_values("f1_own", ascending=False)
        ms = ", ".join(f"{r.member} {100 * r.confusion_into_rest:.0f}% (F1 {r.f1_own:.2f})" for r in d.itertuples())
        parts.append(f"{o} {short(k)}, {ms}, merged F1 {d.f1_merged.iloc[0]:.2f}")
    txt = f"""# merge_rule_classes.png

![](merge_rule_classes.png)

**What it is.** One row per cell type with author cells, grouped by its class in the pipeline rename table (class_cell_type, named beside the sidebar), showing in panel A the proportion of the type's author cells that the deployed classifier (whole cortex reference, scVI RF, 500 cells per type, cutoff 0) called another member of its class (grey dots per study, coloured dot the mean across studies) and in panel B the type's own F1 (coloured dot) and the F1 of one merged label for the class (black bar), each computed per sample, then per study, then across studies.

**How to read it.** The dashed line is the noise floor (human {100 * floors['human']:.1f}%, mouse {100 * floors['mouse']:.1f}%), the numbers in panel B are the own F1 (plain text) and the merged F1 (bold, once per class), and the Studies and Cells columns give the number of studies with author cells of the type and their total author cells under the whole cortex reference.

**What it shows.** Across studies, the proportion called another class member and own F1 were: {"; ".join(parts)}.

Source: `benchmark-post-hoc/results_de_merge_level/merge_rule/class_groups/class_groups.py`; values in `class_members.tsv` in that folder.
"""
    open(CAP, "w").write(txt)


def figure_only():
    """redraw the figure and caption from the cached tables without rewriting them; refresh their manifest entries."""
    mem = pd.read_csv(f"{HERE}/class_members.tsv", sep="\t")
    ver = pd.read_csv(f"{HERE}/class_verdicts.tsv", sep="\t")
    mem["per_study_confusion"] = mem.per_study_confusion.fillna("")
    floors = mem.groupby("organism").floor.first().to_dict()
    qa = figure(mem, ver, floors)
    caption(mem, ver, floors)
    man = json.load(open(f"{HERE}/manifest.json"))
    man.update(script_sha256=sha(__file__), figure_qa=qa,
               figure_redrawn=dt.datetime.now().astimezone().isoformat(timespec="seconds"))
    for p in (FIG, CAP, FIG_QA):
        man["outputs"][p] = sha(p)
    json.dump(man, open(f"{HERE}/manifest.json", "w"), indent=1)
    lines = open(f"{HERE}/MANIFEST.sha256").read().splitlines()
    new = {os.path.relpath(p, HERE): sha(p) for p in (FIG, CAP, FIG_QA, __file__)}
    with open(f"{HERE}/MANIFEST.sha256", "w") as f:
        for ln in lines:
            h, n = ln.split("  ", 1)
            f.write(f"{new.get(n, h)}  {n}\n")
    print(json.dumps(qa, indent=1))


def main():
    started = dt.datetime.now().astimezone().isoformat(timespec="seconds")
    floors, M, V, S, meta = {}, [], [], [], {}
    for org, cfg in SETS.items():
        X, mem, ver, sub, ns, nst = run(org, cfg)
        floors[org] = X
        M.append(mem), V.append(ver), S.append(sub)
        meta[org] = dict(floor=X, n_samples_deployed=ns, n_studies_deployed=nst)
    mem, ver, sub = pd.concat(M), pd.concat(V), pd.concat(S)
    dev, n = check_pairs(sub, mem)
    cols = ["organism", "class_cell_type", "member", "n_studies", "n_samples", "f1_own", "confusion_into_rest",
            "studies_above_floor", "floor", "status", "f1_merged", "diff_merged_minus_own", "ci_lo", "ci_hi", "hurt",
            "per_study_confusion"]
    out = {"class_members.tsv": mem[cols], "class_verdicts.tsv": ver, "subgroups.tsv": sub}
    for f, t in out.items():
        t.to_csv(f"{HERE}/{f}", sep="\t", index=False, float_format="%.4f")
    qa = figure(mem, ver, floors)
    caption(mem, ver, floors)
    outs = [f"{HERE}/{f}" for f in out] + [FIG, CAP, FIG_QA]
    inputs = [p for cfg in SETS.values() for p in (cfg["counts"], cfg["rename"], cfg["typemap"], cfg["floor_tsv"])]
    man = dict(script=__file__, script_sha256=sha(__file__), started=started,
               finished=dt.datetime.now().astimezone().isoformat(timespec="seconds"),
               data_version="census 2024-07-01; scvi_rf; ref_500; cutoff 0; deployed whole_cortex",
               n_boot=fgc.NBOOT, seed=fgc.SEED, summary=meta, pair_check=dict(max_abs_diff_vs_f1_gain_ci=dev, n_pairs=n),
               figure_qa=qa, inputs={p: sha(p) for p in inputs + [F1_CHECK, fgc.__file__]},
               outputs={p: sha(p) for p in outs})
    json.dump(man, open(f"{HERE}/manifest.json", "w"), indent=1)
    with open(f"{HERE}/MANIFEST.sha256", "w") as f:
        for p in outs + [__file__]:
            f.write(f"{sha(p)}  {os.path.relpath(p, HERE)}\n")
    with pd.option_context("display.width", 250, "display.max_columns", 30, "display.max_colwidth", 200):
        print(mem[cols[:-1]].round(3).to_string(index=False))
        print(ver.to_string(index=False))
        print(sub.round(3).to_string(index=False))
    print(json.dumps(dict(meta, pair_check=(dev, n)), indent=1))


if __name__ == "__main__":
    figure_only() if "--figure-only" in sys.argv else main()
