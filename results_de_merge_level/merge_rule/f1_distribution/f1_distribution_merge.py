#!/usr/bin/env python3
"""F1-distribution merge rule with the noise floor, human and mouse (Rachel, 2026-12-13: "please make a figure").

Cutoff = lower bound of the 95% bootstrap interval of the median deployed F1 across types with author cells
(types resampled, 5000 resamples, one generator seeded 1, human drawn first, then mouse; F1 per type from
../below_median/below_median_types.tsv). A label with F1 below the cutoff (lowest first) merges with the same-family
label its author cells are most often called (share per sample, per study, across studies; f1_cutoff_merge.shares),
only if the pairwise confusion s (larger direction, per sample/study/across; pairs_all.tsv) between any of its
original member types and any of the partner's original member types is above the noise floor (99th percentile of
cross-family pairs: human ../noise_floor_family/floor.tsv, mouse ../../merge_rule_mouse/threshold.tsv). F1 of the
merged label is recomputed (f1_cutoff_merge.f1) and the loop repeats with the cutoff fixed.
Reads cached per-sample counts only, never prediction files.
Run: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python -I f1_distribution_merge.py
"""
import datetime as dt
import hashlib
import importlib.util
import json
import os

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
MR = os.path.dirname(HERE)
BPH = os.path.dirname(os.path.dirname(MR))
_s = importlib.util.spec_from_file_location("fcm", f"{MR}/f1_cutoff/f1_cutoff_merge.py")
M = importlib.util.module_from_spec(_s)
_s.loader.exec_module(M)

TYPES_TSV = f"{MR}/below_median/below_median_types.tsv"
PAIRS = {"human": f"{MR}/noise_floor_family/pairs_all.tsv", "mouse": f"{BPH}/results_de_merge_level/merge_rule_mouse/pairs_all.tsv"}
FLOOR_SRC = {"human": f"{MR}/noise_floor_family/floor.tsv", "mouse": f"{BPH}/results_de_merge_level/merge_rule_mouse/threshold.tsv"}
N_BOOT, SEED = 5000, 1
OUT_T, OUT_M = f"{HERE}/f1_distribution_types.tsv", f"{HERE}/f1_distribution_merges.tsv"


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def floor(org):
    f = pd.read_csv(FLOOR_SRC[org], sep="\t")
    if org == "human":
        return float(f[(f.floor_set == "all assumed distinct") & (f.statistic == "p99")].value.item())
    return float(f[f.reference == M.DEPLOYED].X.item())


def pair_s(pairs, a, b):
    m = pairs[((pairs.A == a) & (pairs.B == b)) | ((pairs.A == b) & (pairs.B == a))]
    return float(m.s.iloc[0]) if len(m) else np.nan


def run(org, c, tt, cut, fl, pairs):
    fam = tt.family_cell_type.to_dict()
    with_cells = c.groupby("author_subclass").n.sum()
    types = [t for t in tt.index if with_cells.get(t, 0) > 0]
    base = {t: M.f1(c, (t,)) for t in types}
    labels = {t: (t,) for t in types}
    F = {t: v["f1"] for t, v in base.items()}
    stuck, steps, final_of = set(), [], {t: t for t in types}
    while True:
        low = sorted([l for l in labels if F[l] < cut and l not in stuck], key=lambda l: (F[l], l))
        if not low:
            break
        A = low[0]
        sib = {l: m for l, m in labels.items() if l != A and fam[m[0]] == fam[labels[A][0]]}
        sh = M.shares(c, labels[A], sib) if sib else {}
        row = dict(organism=org, step=len(steps) + 1, label=A, family_cell_type=fam[labels[A][0]],
                   f1_before=F[A], cutoff=cut, noise_floor=fl)
        if not sh or max(sh.values()) <= 0:
            stuck.add(A)
            steps.append(dict(row, partner="none", share_called_partner=np.nan, pair_confusion_max=np.nan,
                              pair_confusion_each="", above_floor=False, merged=False, f1_merged=np.nan,
                              note="no family partner" if not sib else "never called a family label"))
            continue
        B = max(sh, key=lambda l: (sh[l], l))
        each = {(a, b): pair_s(pairs, a, b) for a in labels[A] for b in labels[B]}
        smax = np.nanmax(list(each.values())) if any(np.isfinite(list(each.values()))) else np.nan
        txt = "; ".join(f"{a}-{b} {v:.3f}" for (a, b), v in each.items())
        if not (smax > fl):
            stuck.add(A)
            steps.append(dict(row, partner=B, share_called_partner=sh[B], pair_confusion_max=smax,
                              pair_confusion_each=txt, above_floor=False, merged=False, f1_merged=np.nan,
                              note="pair confusion not above the noise floor"))
            continue
        new = tuple(sorted(labels[A] + labels[B]))
        name = " + ".join(new)
        fm = M.f1(c, new)["f1"]
        steps.append(dict(row, partner=B, share_called_partner=sh[B], pair_confusion_max=smax,
                          pair_confusion_each=txt, above_floor=True, merged=True, f1_merged=fm, note=""))
        for l in (A, B):
            labels.pop(l)
            F.pop(l)
        stuck.discard(B)
        labels[name], F[name] = new, fm
        for t in new:
            final_of[t] = name
    return base, steps, final_of, F


def main():
    started = dt.datetime.now().astimezone().isoformat(timespec="seconds")
    tb = pd.read_csv(TYPES_TSV, sep="\t")
    rng = np.random.default_rng(SEED)
    cuts = {}
    for org, d in tb.groupby("organism"):  # human, then mouse (shared generator, as in the reference run)
        v = d.f1.dropna().values
        bs = np.array([np.median(rng.choice(v, len(v))) for _ in range(N_BOOT)])
        cuts[org] = dict(median=float(np.median(v)), lo=float(np.percentile(bs, 2.5)),
                         hi=float(np.percentile(bs, 97.5)), n_types=len(v))
    trows, mrows = [], []
    for org, cfg in M.SETS.items():
        c = pd.read_csv(cfg["counts"], sep="\t", dtype={"n": int})
        c = c[(c.reference == M.DEPLOYED) & (c.n > 0)]
        tt = M.type_table(org, cfg)
        fl = floor(org)
        base, steps, final_of, F = run(org, c, tt, cuts[org]["lo"], fl, pd.read_csv(PAIRS[org], sep="\t"))
        mrows += steps
        d = tb[tb.organism == org].set_index("type")
        for t, v in base.items():
            assert abs(v["f1"] - d.loc[t, "f1"]) < 1e-3, (org, t, v["f1"], d.loc[t, "f1"])
            st = [s for s in steps if t in s["label"].split(" + ") and s["step"] == min(
                x["step"] for x in steps if t in x["label"].split(" + "))] if any(
                t in x["label"].split(" + ") for x in steps) else []
            s0 = st[0] if st and st[0]["label"] == t else None
            trows.append(dict(organism=org, type=t, family_cell_type=tt.loc[t].family_cell_type, f1=v["f1"],
                              f1_lo=d.loc[t, "f1_lo"], f1_hi=d.loc[t, "f1_hi"], n_studies=d.loc[t, "n_studies"],
                              median_f1_types=cuts[org]["median"], median_lo=cuts[org]["lo"],
                              median_hi=cuts[org]["hi"], cutoff=cuts[org]["lo"], noise_floor=fl,
                              below_cutoff=v["f1"] < cuts[org]["lo"],
                              partner=s0["partner"] if s0 else "", share_called_partner=s0["share_called_partner"] if s0 else np.nan,
                              pair_confusion_max=s0["pair_confusion_max"] if s0 else np.nan,
                              above_floor=s0["above_floor"] if s0 else np.nan, note=s0["note"] if s0 else "",
                              final_label=final_of[t], final_label_f1=F[final_of[t]]))
    pd.DataFrame(trows).round(4).to_csv(OUT_T, sep="\t", index=False)
    pd.DataFrame(mrows).round(4).to_csv(OUT_M, sep="\t", index=False)
    ins = [TYPES_TSV, *PAIRS.values(), *FLOOR_SRC.values(), f"{MR}/f1_cutoff/f1_cutoff_merge.py", f"{MR}/merge_rule.py"]
    ins += [M.SETS[o][k] for o in M.SETS for k in ("counts", "rename", "typemap")]
    json.dump({"script": os.path.abspath(__file__), "script_sha256": sha(os.path.abspath(__file__)),
               "data_version": "census 2024-07-01; whole_cortex reference; scvi_rf; ref_500; cutoff 0; "
                               "relabel_2026-11-20 scoring", "cutoffs": cuts, "n_boot": N_BOOT, "seed": SEED,
               "started": started, "finished": dt.datetime.now().astimezone().isoformat(timespec="seconds"),
               "inputs_sha256": {p: sha(p) for p in ins}, "outputs_sha256": {p: sha(p) for p in (OUT_T, OUT_M)}},
              open(f"{HERE}/manifest.json", "w"), indent=1)


if __name__ == "__main__":
    main()
