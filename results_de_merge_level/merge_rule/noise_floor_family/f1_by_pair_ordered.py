#!/usr/bin/env python3
"""F1 by pair, in the row order of the merge-rule figures (Rachel, 2026-12-11: "remake the figure and order by F1").

Rows are the pairs drawn in ../figure/merge_rule_human.png and ../figure/merge_rule_mouse.png, top to
bottom: family blocks as in the figures, then the lower member F1 ascending, ties by the merged F1. F1 values are the
deployed F1 of candidates.tsv (per sample, then per study, then across studies); paired gain intervals (merged minus
each member) and the rule outcome come from ../f1_gain_ci/f1_gain_ci.tsv. Cached tables only.
Run: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python -I f1_by_pair_ordered.py
"""
import datetime as dt
import hashlib
import json
import os

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
MR = os.path.dirname(HERE)
MM = os.path.join(os.path.dirname(os.path.dirname(MR)), "results_de_merge_level/merge_rule_mouse")
CI = f"{MR}/f1_gain_ci/f1_gain_ci.tsv"
HFAM = ("glutamatergic neuron", "GABAergic interneuron", "brain vascular cell", "immune")  # nff.FAMSHORT order
MFAM = ("glutamatergic neuron", "GABAergic interneuron", "brain vascular cell", "central nervous system macrophage")


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def order(show, fams):
    show = show.assign(f1_lower=show[["f1_A", "f1_B"]].min(axis=1))
    return pd.concat([show[show.family_A == f].sort_values(["f1_lower", "f1_merged"]) for f in fams
                      if f in set(show.family_A)])


def table(show, ci, organism, rule_col):
    c = ci[ci.organism == organism].set_index(["A", "B"])
    rows = []
    for r in show.itertuples():
        q = c.loc[(r.A, r.B)]
        for k in ("f1_A", "f1_B", "f1_merged"):
            a, b = getattr(r, k), q[k]
            assert (pd.isna(a) and pd.isna(b)) or abs(a - b) < 1e-3, (r.A, r.B, k, a, b)
        rows.append(dict(organism=organism, family=r.family_A, A=r.A, B=r.B, f1_A=r.f1_A, f1_B=r.f1_B,
                         f1_merged=r.f1_merged, f1_lower=r.f1_lower,
                         gain_vs_A=q.diff_vs_A, gain_vs_A_lo=q.lo_A, gain_vs_A_hi=q.hi_A,
                         gain_vs_B=q.diff_vs_B, gain_vs_B_lo=q.lo_B, gain_vs_B_hi=q.hi_B,
                         studies_above_floor=r.studies_above_floor, confusion_pass=q.confusion_pass,
                         merge_by_rule=q.merge_by_rule, outcome="merge" if q.merge_by_rule else "no"))
    return pd.DataFrame(rows)


def main():
    started = dt.datetime.now().astimezone().isoformat(timespec="seconds")
    ci = pd.read_csv(CI, sep="\t")
    hin = {k: f"{HERE}/{k}" for k in ("candidates.tsv", "floor.tsv")}
    cand = pd.read_csv(hin["candidates.tsv"], sep="\t")
    pt = pd.read_csv(hin["floor.tsv"], sep="\t")
    X99 = pt.query("floor_set == 'all assumed distinct' and statistic == 'p99'").value.item()
    show = order(cand[(cand.s >= 0.5 * X99) | cand.above_floor_2plus], HFAM)  # selection as v8
    assert set(show.family_A) <= set(HFAM)
    h = table(show, ci, "human", "merge_by_rule")
    min_ = {k: f"{MM}/{k}" for k in ("candidates.tsv", "threshold.tsv")}
    mc = pd.read_csv(min_["candidates.tsv"], sep="\t")
    X = pd.read_csv(min_["threshold.tsv"], sep="\t").X.item()
    ms = order(mc[mc.testable & (mc.human_match | (mc.s >= 0.5 * X))], MFAM)  # selection as mouse v5
    assert set(ms.family_A) <= set(MFAM)
    m = table(ms, ci, "mouse", "merge_by_rule")
    outs = {"human": f"{HERE}/f1_by_pair_ordered.tsv", "mouse": f"{MM}/f1_by_pair_ordered.tsv"}
    h.to_csv(outs["human"], sep="\t", index=False, float_format="%.4f")
    m.to_csv(outs["mouse"], sep="\t", index=False, float_format="%.4f")
    ins = [CI, *hin.values(), *min_.values()]
    json.dump({"script": os.path.abspath(__file__), "script_sha256": sha(os.path.abspath(__file__)),
               "data_version": "census 2024-07-01; scvi_rf; ref_500; cutoff 0; deployed whole_cortex; "
                               "tables from ./manifest.json and ../../merge_rule_mouse/counts_manifest.json",
               "inputs_sha256": {p: sha(p) for p in ins},
               "inputs_mtime": {p: dt.datetime.fromtimestamp(os.path.getmtime(p)).astimezone().isoformat() for p in ins},
               "outputs_sha256": {p: sha(p) for p in outs.values()},
               "started": started, "finished": dt.datetime.now().astimezone().isoformat(timespec="seconds")},
              open(f"{HERE}/f1_by_pair_ordered_manifest.json", "w"), indent=1)
    print(h.to_string(), m.to_string(), sep="\n")


if __name__ == "__main__":
    main()
