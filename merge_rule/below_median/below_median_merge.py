#!/usr/bin/env python3
"""Below-median merge rule, human and mouse (Rachel, 2026-12-13: "option 1").

For each metric m in {f1, precision, recall}: m per sample, mean per study, mean across studies (never pooled),
with the definitions and code of ../f1_cutoff/f1_cutoff_merge.py (imported). Reference value = median of m over
types with author cells (deployed whole_cortex). 95% interval per type: 2000 bootstrap resamples (seed 1 per label),
studies then samples within studies as in ../f1_gain_ci/; types with author cells in one study resample samples only
("one study"). A label is below typical when its upper bound < median. Below-typical labels merge, lowest m first,
with the same-family label their author cells are most often called (f1_cutoff partner rule); the merged label's m and
interval are recomputed and it may merge again. The median stays fixed at the value from unmerged types. Merging runs
separately for each metric. Sensitivity: below typical against the 25th percentile (no merging).
CL terms: f1_cutoff.cl_for_group with a copy of its OLS cache (new lookups <= 1 request per second).

Run: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python -I below_median_merge.py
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
_s = importlib.util.spec_from_file_location("fc", f"{MR}/f1_cutoff/f1_cutoff_merge.py")
fc = importlib.util.module_from_spec(_s)
_s.loader.exec_module(fc)
fc.CL_CACHE = f"{HERE}/ols_cache.json"  # never write into f1_cutoff/
mr = fc.mr
METRICS = ("f1", "precision", "recall")
NBOOT, SEED = 2000, 1
STEPS_REF = f"{MR}/f1_cutoff/f1_cutoff_steps.tsv"
TYPES_TSV, STEPS_TSV, MED_TSV = (f"{HERE}/below_median_types.tsv", f"{HERE}/below_median_steps.tsv",
                                 f"{HERE}/medians.tsv")


def per_sample(c, group):
    t = mr.f1_table(c, set(), [tuple(group)])
    t["precision"] = (t.tp / t.npd).where(t.npd > 0)
    t["recall"] = t.tp / t.nt
    return t


def boot(v, st, one_study):
    ok = ~np.isnan(v)
    v, st = v[ok], st[ok]
    groups = [v[st == u] for u in np.unique(st)]
    k = len(groups)
    if k == 0:
        return np.nan, np.nan
    rng = np.random.default_rng(SEED)
    out = np.empty(NBOOT)
    for b in range(NBOOT):
        pick = np.arange(k) if one_study else rng.integers(0, k, k)
        out[b] = np.mean([groups[i][rng.integers(0, len(groups[i]), len(groups[i]))].mean() for i in pick])
    return tuple(np.percentile(out, [2.5, 97.5]))


def stats(c, group):
    """point value (fc.f1), interval and study counts for each metric."""
    t = per_sample(c, group)
    pt = fc.f1(c, group)
    st = t.study.to_numpy()
    n_st = t.study.nunique()
    out = dict(n_samples=len(t), n_studies=n_st, one_study=n_st == 1, n_samples_no_pred=pt["n_samples_no_pred"])
    for m in METRICS:
        lo, hi = boot(t[m].to_numpy(dtype=float), st, n_st == 1)
        out.update({m: pt[m], f"{m}_lo": lo, f"{m}_hi": hi})
    return out


def run_org(org, c, tt, ols):
    fam = tt.family_cell_type.to_dict()
    cells = c.groupby("author_subclass").n.sum()
    types = [t for t in tt.index if cells.get(t, 0) > 0]
    untest = {t for t in tt.index if t not in types}
    S = {t: stats(c, (t,)) for t in types}
    med = {m: float(np.nanmedian([S[t][m] for t in types])) for m in METRICS}
    p25 = {m: float(np.nanpercentile([S[t][m] for t in types], 25)) for m in METRICS}
    rows = {t: dict(organism=org, type=t, family_cell_type=fam[t], **S[t]) for t in types}
    for t in types:
        for m in METRICS:
            rows[t][f"below_{m}"] = bool(S[t][f"{m}_hi"] < med[m])
            rows[t][f"below_{m}_p25"] = bool(S[t][f"{m}_hi"] < p25[m])
    steps, groups = [], []
    for m in METRICS:
        labels, V, stuck, k = {t: (t,) for t in types}, dict(S), set(), 0
        while True:
            low = sorted([l for l in labels if V[l][f"{m}_hi"] < med[m] and l not in stuck],
                         key=lambda l: (V[l][m], l))
            if not low:
                break
            A = low[0]
            fa = fam[labels[A][0]]
            allsh = fc.shares(c, labels[A], {l: x for l, x in labels.items() if l != A})
            sh = {l: allsh[l] for l in labels if l != A and fam[labels[l][0]] == fa}
            k += 1
            base = dict(metric=m, organism=org, step=k, family_cell_type=fa, label=A, median=med[m],
                        value_before=V[A][m], hi_before=V[A][f"{m}_hi"])
            if not sh or max(sh.values()) <= 0:
                stuck.add(A)
                steps.append(dict(base, partner="none", note="no same-family partner" if not sh
                                  else "never called a same-family label"))
                continue
            B = max(sh, key=lambda l: (sh[l], l))
            new = tuple(sorted(labels[A] + labels[B]))
            name = " + ".join(new)
            V[name] = stats(c, new)
            steps.append(dict(base, partner=B, share_called_partner=sh[B], partner_value=V[B][m],
                              merged=name, **{f"merged_{x}": V[name][x] for x in
                                              ("f1", "f1_lo", "f1_hi", "precision", "recall", f"{m}_lo", f"{m}_hi")},
                              merged_below=bool(V[name][f"{m}_hi"] < med[m]), note=""))
            for l in (A, B):
                labels.pop(l)
            stuck.discard(B)
            labels[name] = new
        for l, mem in labels.items():
            if len(mem) > 1:
                fam_types = [t for t in tt.index if fam[t] == fam[mem[0]]]
                cl = fc.cl_for_group(list(mem), fam_types, frozenset(fam_types) - untest, tt, ols)
                term = cl["cl_term"] or f"none exact; nearest broader {cl['nearest_broader']}"
                lab = cl["cl_label"] or cl["nearest_broader_label"]
                groups.append(dict(metric=m, group=l, cl=f"{term} ({lab})", cl_match=cl["cl_match"]))
                for t in mem:
                    rows[t].update({f"merged_group_by_{m}": l, f"merged_f1_by_{m}": V[l]["f1"],
                                    f"merged_precision_by_{m}": V[l]["precision"],
                                    f"merged_recall_by_{m}": V[l]["recall"], f"cl_by_{m}": f"{term} ({lab})",
                                    f"cl_match_by_{m}": cl["cl_match"]})
    for st in steps:  # partner per type for each metric (first merge step naming it)
        if st["partner"] != "none" and " + " not in st["label"]:
            rows[st["label"]].setdefault(f"partner_by_{st['metric']}", st["partner"])
        elif st["partner"] == "none" and " + " not in st["label"]:
            rows[st["label"]].setdefault(f"partner_by_{st['metric']}", "none")
    medrows = [dict(organism=org, metric=m, median=med[m], p25=p25[m], n_types=len(types)) for m in METRICS]
    return list(rows.values()), steps, medrows


def main():
    started = dt.datetime.now().astimezone().isoformat(timespec="seconds")
    ref = pd.read_csv(STEPS_REF, sep="\t")
    ols = fc.Ols()
    T, ST, MD, checks = [], [], [], []
    for org, cfg in fc.SETS.items():
        c = pd.read_csv(cfg["counts"], sep="\t", dtype={"n": int})
        c = c[(c.reference == fc.DEPLOYED) & (c.n > 0)]
        t, s, md = run_org(org, c, fc.type_table(org, cfg), ols)
        T += t
        ST += s
        MD += md
        # check point values against f1_cutoff_steps.tsv (type columns, first step at each type)
        r = ref[(ref.organism == org)].drop_duplicates("type_merged")
        byt = {x["type"]: x for x in t}
        for x in r.itertuples():
            if x.type_merged in byt:
                y = byt[x.type_merged]
                for m, v in (("f1", x.f1_type_before), ("precision", x.precision_type), ("recall", x.recall_type)):
                    if pd.notna(v):
                        checks.append(dict(organism=org, type=x.type_merged, metric=m, now=round(y[m], 4),
                                           f1_cutoff=v, match=abs(y[m] - v) < 1e-3))
    assert all(x["match"] for x in checks), [x for x in checks if not x["match"]]
    pd.DataFrame(T).round(4).to_csv(TYPES_TSV, sep="\t", index=False)
    pd.DataFrame(ST).round(4).to_csv(STEPS_TSV, sep="\t", index=False)
    pd.DataFrame(MD).round(4).to_csv(MED_TSV, sep="\t", index=False)

    def sha(p):
        return hashlib.sha256(open(p, "rb").read()).hexdigest()
    ins = [fc.SETS[o][k] for o in fc.SETS for k in ("counts", "rename", "typemap")] + [
        STEPS_REF, f"{MR}/merge_rule.py", f"{MR}/f1_cutoff/f1_cutoff_merge.py"]
    outs = [TYPES_TSV, STEPS_TSV, MED_TSV, fc.CL_CACHE]
    json.dump(dict(script=os.path.abspath(__file__), script_sha256=sha(os.path.abspath(__file__)),
                   data_version="census 2024-07-01; whole_cortex reference; scvi_rf; ref_500; cutoff 0; "
                                "relabel_2026-11-20 scoring; Cell Ontology via OLS4 (cached responses)",
                   started=started, finished=dt.datetime.now().astimezone().isoformat(timespec="seconds"),
                   n_boot=NBOOT, seed=SEED, ols_requests_this_run=ols.n, checks=checks,
                   inputs_sha256={p: sha(p) for p in ins}, outputs_sha256={p: sha(p) for p in outs}),
              open(f"{HERE}/manifest.json", "w"), indent=1, default=str)
    print(pd.DataFrame(MD).round(3).to_string(index=False))
    print(pd.DataFrame(ST).round(3).to_string(index=False))
    print("OLS requests:", ols.n)


if __name__ == "__main__":
    main()
