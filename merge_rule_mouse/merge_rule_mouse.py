#!/usr/bin/env python3
"""Merge rule for mouse subclasses, deployed (aggregated whole cortex) reference, cross-family noise floor.

Same method as ../merge_rule/noise_floor_cross_only/noise_floor_cross_only.py (human), mouse data
(Rachel, 2026-12-10: "just do it with the aggregated reference and we will change it later").

Deployed classifier: scVI RF, reference "whole_cortex" (aggregated mouse reference), 500 cells per type, cutoff 0,
subclass level. Scores: annotation-benchmark-mm-probs-2026-10-28/score_split_allcutoffs.
Inputs (cached, no prediction files):
  counts_mouse_scvi_rf_500.tsv.gz  per-sample author x predicted subclass counts (build_counts.py), 4 references
  label_results.tsv.gz of mus_musculus_split_taxonomy  ref_support per type and reference (coverage)

Statistic for an unordered pair (A, B): rate A->B = share of author A cells called B, per sample; mean over samples
per study; mean across studies; s = max(A->B, B->A), ignoring a direction with no author cells. Cells never pooled.
Assumed-distinct pairs: different family_cell_type in the mouse pipeline rename table; candidates share a family. Pairs need data in >= 2 studies. Floor X = 99th percentile of s (95th in the table), also without pairs nonzero in one study only.
Bootstrap: resample samples with replacement within each study (B = 2000).
Rule: pool A and B when s > X and at least two studies exceed X. F1 gain = merged F1 - max(F1_A, F1_B), flag < 0.02.
Coverage: reference cells per type from census cell_type_info (checked against label_results ref_support).

Run: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python -I merge_rule_mouse.py
"""
import datetime as dt
import hashlib
import itertools as it
import json
import os
import warnings

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
COUNTS = f"{HERE}/counts_mouse_scvi_rf_500.tsv.gz"
LR = ("/space/grp/rschwartz/rschwartz/evaluation_summary.nf/2024-07-01/mus_musculus_split_taxonomy/100/dataset_id/"
      "SCT/gap_false/aggregated_results/files/label_results.tsv.gz")
CTI = "/space/grp/rschwartz/rschwartz/annotation-benchmark/meta/census_info/2024-07-01/mus_musculus_cell_type_info.tsv"
DEPLOYED = "whole_cortex"
SEED, NBOOT, PCT, MIN_STUDIES, GAIN_MIN = 1, 2000, 99, 2, 0.02
# Families (Rachel via manuscript-server, 2026-12-10): family_cell_type of the mouse pipeline rename table, joined to
# benchmark subclasses through author_cell_type in the census map. Same family = candidate pair; different = assumed
# distinct. TYPES keeps a fixed order for reproducible tables.
TYPES = ["L2/3-6 IT", "L5 ET", "NP", "CT", "L6b", "CA1-ProS", "CA2-IG-FC", "CA3", "DG", "SUB-ProS",
         "Cajal-Retzius cell", "LAMP5", "PVALB", "SNCG", "SST", "VIP", "Astrocyte", "Oligodendrocyte", "OPC",
         "Neural stem cell", "Endothelial", "Pericyte", "SMC", "VLMC", "Microglia", "Macrophage"]
CMAP = "/space/grp/rschwartz/rschwartz/annotation-benchmark/meta/census_map_mouse_author.tsv"
RENAME = "/space/grp/rschwartz/rschwartz/sc-annotation-pipeline-rachel-dev/assets/rename_cells_mus_musculus.tsv"


def families():
    cm = pd.read_csv(CMAP, sep="\t")[["author_cell_type", "subclass"]]
    rn = pd.read_csv(RENAME, sep="\t")[["author_cell_type", "family_cell_type"]]
    m = cm.merge(rn, on="author_cell_type").drop_duplicates(["subclass", "family_cell_type"])
    assert not m.subclass.duplicated().any(), "subclass maps to more than one family"
    fam = dict(zip(m.subclass, m.family_cell_type))
    assert set(TYPES) <= set(fam), set(TYPES) - set(fam)
    return {t: fam[t] for t in TYPES}


LIN = families()
# mouse equivalents of the human pairs in ../merge_rule (human name in brackets where it differs)
HUMAN_MATCH = {("L2/3-6 IT", "L5 ET"), ("CT", "L6b"), ("LAMP5", "SNCG"), ("PVALB", "SST"), ("SST", "VIP"),
               ("LAMP5", "VIP"), ("Endothelial", "Pericyte"), ("Endothelial", "VLMC"), ("Pericyte", "VLMC"),
               ("SMC", "VLMC"), ("Pericyte", "SMC"), ("Endothelial", "SMC"), ("Microglia", "Macrophage"),
               ("Oligodendrocyte", "OPC"), ("Astrocyte", "Oligodendrocyte")}


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


def rate_arrays(c):
    """Per study: (samples x A x B) rate A->B, NaN where the sample has no author A cells."""
    a = c[c.author_subclass.isin(TYPES)]
    n = a.groupby(["study", "query", "author_subclass", "predicted_subclass"]).n.sum()
    out = {}
    for s, d in n.groupby(level="study"):
        w = d.droplevel("study").unstack("predicted_subclass", fill_value=0).reindex(columns=TYPES, fill_value=0)
        tot = d.droplevel("study").groupby(level=["query", "author_subclass"]).sum()
        r = w.div(tot, axis=0)  # denominator: all predictions on A cells, including coarse labels
        qs = sorted(r.index.get_level_values("query").unique())
        arr = np.full((len(qs), len(TYPES), len(TYPES)), np.nan)
        qi = {q: i for i, q in enumerate(qs)}
        for (q, A), row in r.iterrows():
            arr[qi[q], TYPES.index(A), :] = row.values
        out[s] = arr
    return out


def summarise(arrs, idx=None):
    sm = []
    for s, arr in arrs.items():
        x = arr if idx is None else arr[idx[s]]
        with np.errstate(all="ignore"):
            sm.append(np.nanmean(x, axis=0))
    sm = np.stack(sm)
    with np.errstate(all="ignore"):
        return sm, np.nanmean(sm, axis=0)


def pair_stat(M):
    with np.errstate(all="ignore"):
        return np.fmax(M, M.T)


def f1_per_group(c, groups):
    """deployed F1 per sample, then per study, then across studies (samples with author cells of the group)."""
    res = {}
    for g in groups:
        gs = set(g)
        yt, yp = c.author_subclass.isin(gs), c.predicted_subclass.isin(gs)
        d = c.assign(tp=c.n * (yt & yp), nt=c.n * yt, npd=c.n * yp)
        s = d.groupby(["study", "query"])[["tp", "nt", "npd"]].sum().reset_index()
        s = s[s.nt > 0]
        s["f1"] = 2 * s.tp / (s.nt + s.npd)
        res[" + ".join(g)] = s.groupby("study").f1.mean().mean() if len(s) else np.nan
    return res


def components(pairs):
    parent = {}

    def find(x):
        parent.setdefault(x, x)
        while parent[x] != x:
            x = parent[x]
        return x
    for a, b in pairs:
        parent[find(a)] = find(b)
    g = {}
    for x in list(parent):
        g.setdefault(find(x), set()).add(x)
    return [tuple(sorted(v, key=TYPES.index)) for v in g.values() if len(v) > 1]


def ix(a, b):
    return TYPES.index(a), TYPES.index(b)


def coverage(call):
    """Reference cells per subclass: census cell_type_info (author types mapped with the census map), checked
    against label_results ref_support. whole_cortex is taken as the union of the three single references (its
    ref_support includes the MOp-only types OPC, Pericyte, Macrophage and Neural stem cell)."""
    ci = pd.read_csv(CTI, sep="\t")
    cm = pd.read_csv(CMAP, sep="\t")[["author_cell_type", "subclass"]].drop_duplicates()
    m = ci.merge(cm, on="author_cell_type", how="inner")
    m["reference"] = m.dataset_title.str.replace(r"[ ()&]", "_", regex=True).str.replace(r"_+", "_", regex=True) \
        .str.strip("_")
    w = m.groupby(["subclass", "reference"])["count"].sum().unstack(fill_value=0)
    refs = sorted(call.reference.unique())
    names = {r: next((c for c in w.columns if c.replace("_", "") == r.replace("_", "")), None) for r in refs}
    singles = [r for r in refs if r != DEPLOYED]
    assert all(names[r] for r in singles), names
    w = w[[names[r] for r in singles]].set_axis(singles, axis=1)
    w[DEPLOYED] = w.sum(1)
    w = w.reindex(TYPES, fill_value=0)
    t = pd.read_csv(LR, sep="\t", usecols=["reference", "label", "key", "cutoff", "method", "subsample_ref",
                                           "ref_support"])
    t = t[(t.key == "subclass") & (t.cutoff == 0) & (t.method == "scvi_rf") & (t.subsample_ref == 500)]
    t["reference"] = t.reference.str.replace(" ", "_")
    sup = t.groupby(["label", "reference"]).ref_support.max()
    bad = [(ty, r) for (ty, r), v in sup.items() if ty in TYPES and r in refs and (v > 0) != (w.loc[ty, r] > 0)]
    assert not bad, f"census coverage disagrees with label_results ref_support: {bad}"
    cov = w.reset_index().rename(columns={"subclass": "type", "index": "type"})
    cov.insert(1, "family", [LIN[x] for x in cov.type])
    cov["refs_lacking"] = [";".join(r for r in refs if w.loc[x, r] == 0) for x in cov.type]
    return cov, refs


def main():
    warnings.filterwarnings("ignore", "Mean of empty slice")
    started = dt.datetime.now().astimezone().isoformat(timespec="seconds")
    call = pd.read_csv(COUNTS, sep="\t", dtype={"n": int})
    cov, refs = coverage(call)
    has = {(t, r) for t in TYPES for r in refs if cov.set_index("type").loc[t, r] > 0}
    c = call[call.reference == DEPLOYED]
    arrs = rate_arrays(c)
    studies = list(arrs)
    sm, M = summarise(arrs)
    S = pair_stat(M)
    Sst = np.fmax(sm, np.transpose(sm, (0, 2, 1)))

    # author cells per type and study (deployed), for testability
    nauth = c[c.author_subclass.isin(TYPES)].groupby(["author_subclass", "study"]).n.sum().unstack(fill_value=0)
    nauth = nauth.reindex(TYPES, fill_value=0)
    nauth.to_csv(f"{HERE}/author_cells_by_study.tsv", sep="\t")

    upairs = list(it.combinations(TYPES, 2))
    f1 = f1_per_group(c, [(t,) for t in TYPES] + upairs)
    rng = np.random.default_rng(SEED)
    boot = np.empty((NBOOT, len(TYPES), len(TYPES)))
    for b in range(NBOOT):
        idx = {s: rng.integers(0, arr.shape[0], arr.shape[0]) for s, arr in arrs.items()}
        boot[b] = pair_stat(summarise(arrs, idx)[1])
    rows = []
    for a, b in upairs:
        i, j = ix(a, b)
        per = Sst[:, i, j]
        n_st = int(np.sum(~np.isnan(per)))
        fa, fb, fm = f1[a], f1[b], f1[f"{a} + {b}"]
        with np.errstate(all="ignore"):
            lo, hi = (np.nanpercentile(boot[:, i, j], q) for q in (2.5, 97.5)) if n_st else (np.nan, np.nan)
        rows.append(dict(A=a, B=b, kind="same family" if LIN[a] == LIN[b] else "cross-family", family_A=LIN[a],
                         family_B=LIN[b], A_to_B=M[i, j], B_to_A=M[j, i], s=S[i, j], ci_lo=lo, ci_hi=hi,
                         studies_with_data=n_st, studies_with_author_A=int((nauth.loc[a] > 0).sum()),
                         studies_with_author_B=int((nauth.loc[b] > 0).sum()),
                         max_study=np.nanmax(per) if n_st else np.nan,
                         f1_A=fa, f1_B=fb, f1_merged=fm,
                         f1_gain=fm - np.nanmax([fa, fb]) if pd.notna(fa) or pd.notna(fb) else np.nan,
                         deployed_has_A=(a, DEPLOYED) in has, deployed_has_B=(b, DEPLOYED) in has,
                         refs_without_A=";".join(r for r in refs if (a, r) not in has),
                         refs_without_B=";".join(r for r in refs if (b, r) not in has),
                         per_study_s="; ".join(f"{s}={v:.3f}" for s, v in zip(studies, per) if not np.isnan(v))))
    allp = pd.DataFrame(rows)
    pt = allp[allp.studies_with_data >= MIN_STUDIES].copy()
    pt["assumed_distinct"] = pt.kind == "cross-family"
    ad = pt[pt.assumed_distinct]
    ni = [ix(a, b) for a, b in zip(ad.A, ad.B)]
    bs = np.array([[boot[r, i, j] for i, j in ni] for r in range(NBOOT)])
    X = float(np.percentile(ad.s, PCT))
    nz = np.array([int(np.nansum(Sst[:, i, j] > 0)) for i, j in ni])
    keep = nz != 1  # drop pairs whose confusion is nonzero in exactly one study
    prow = []
    for name, v, bv in ((f"all {len(ad)}", ad.s.values, bs), ("without one-study pairs", ad.s.values[keep], bs[:, keep])):
        for p in (95, 99, "max"):
            f = (lambda x, ax=None: np.nanmax(x, axis=ax)) if p == "max" else \
                (lambda x, ax=None, p=p: np.nanpercentile(x, p, axis=ax))
            lo, hi = np.percentile(f(bv, 1), [2.5, 97.5])
            prow.append(dict(floor_set=name, n_pairs=len(v), statistic=f"p{p}" if p != "max" else "max",
                             value=float(f(v)), boot_lo=lo, boot_hi=hi))
    ptab = pd.DataFrame(prow)
    top10 = ad.nlargest(10, "s")[["A", "B", "A_to_B", "B_to_A", "s", "studies_with_data", "max_study",
                                   "per_study_s"]]
    top10["studies_nonzero"] = [sum(float(x.split("=")[1]) > 0 for x in p.split("; ")) for p in top10.per_study_s]

    # candidates: every sibling pair, testable or not
    cand = allp[allp.kind == "same family"].copy()
    cand["testable"] = cand.studies_with_data >= MIN_STUDIES
    cand["why_untestable"] = np.where(cand.testable, "", np.where(
        (cand.studies_with_author_A == 0) & (cand.studies_with_author_B == 0), "no author cells of either type",
        "author cells in fewer than 2 studies"))
    cand["studies_above_floor"] = [int(np.nansum(Sst[:, i, j] > X)) for i, j in (ix(a, b) for a, b in
                                                                                 zip(cand.A, cand.B))]
    cand["above_floor"] = cand.testable & (cand.s > X) & (cand.studies_above_floor >= MIN_STUDIES)
    cand["ci_class"] = np.where(~cand.testable, "", np.where(cand.ci_lo > X, "clearly above", np.where(
        cand.ci_hi < X, "clearly below", "inside")))
    cand["f1_gain_below_0.02"] = cand.f1_gain < GAIN_MIN
    cand["would_merge"] = cand.above_floor & ~cand["f1_gain_below_0.02"]
    cand["human_match"] = [(a, b) in HUMAN_MATCH or (b, a) in HUMAN_MATCH for a, b in zip(cand.A, cand.B)]
    cand["coverage_flag"] = ~(cand.deployed_has_A & cand.deployed_has_B)
    cand = cand.sort_values(["testable", "s"], ascending=False)
    groups = components(list(zip(cand[cand.above_floor].A, cand[cand.above_floor].B)))
    gm = components(list(zip(cand[cand.would_merge].A, cand[cand.would_merge].B)))
    gf = f1_per_group(c, groups + gm)
    grp = pd.DataFrame([dict(rule=r, group=" + ".join(g), n_types=len(g), f1_merged=gf[" + ".join(g)])
                        for r, gs in (("above floor in >= 2 studies", groups),
                                      ("above floor and F1 gain >= 0.02", gm)) for g in gs])

    # descriptive: deployed calls on coarse author "Vascular" cells (no subclass in these studies)
    v = c[c.author_subclass == "Vascular"]
    vs = v.groupby(["study", "query", "predicted_subclass"]).n.sum().unstack(fill_value=0)
    vs = vs.div(vs.sum(1), axis=0).groupby(level="study").mean()
    vasc = vs.T.reset_index().rename(columns={"index": "predicted_subclass"})

    thr = pd.DataFrame([dict(reference=DEPLOYED, percentile=PCT, X=X,
                             X_boot_lo=ptab.iloc[1].boot_lo, X_boot_hi=ptab.iloc[1].boot_hi,
                             X_without_one_study=ptab.iloc[4].value, n_one_study_pairs=int((~keep).sum()),
                             n_assumed_distinct=len(ad), n_studies=len(studies),
                             n_samples=int(sum(a.shape[0] for a in arrs.values())), n_boot=NBOOT, seed=SEED)])
    outs = {"threshold.tsv": thr, "percentiles.tsv": ptab, "top10_assumed_distinct.tsv": top10,
            "pairs_all.tsv": pt, "candidates.tsv": cand, "groups.tsv": grp, "coverage.tsv": cov,
            "vascular_coarse_calls.tsv": vasc}
    for k, d in outs.items():
        d.round(4).to_csv(f"{HERE}/{k}", sep="\t", index=False)
    files = list(outs) + ["author_cells_by_study.tsv"]
    json.dump({"script": os.path.abspath(__file__), "script_sha256": sha(os.path.abspath(__file__)),
               "data_version": "census 2024-07-01; mouse; scvi_rf; ref_500; cutoff 0; deployed whole_cortex "
                               "(aggregated); annotation-benchmark-mm-probs-2026-10-28 score_split_allcutoffs; "
                               "coverage from mus_musculus_split_taxonomy label_results",
               "inputs_sha256": {p: sha(p) for p in (COUNTS, LR, CTI, CMAP, RENAME)},
               "outputs_sha256": {f"{HERE}/{o}": sha(f"{HERE}/{o}") for o in files},
               "started": started, "finished": dt.datetime.now().astimezone().isoformat(timespec="seconds")},
              open(f"{HERE}/manifest.json", "w"), indent=1)
    pd.set_option("display.width", 250, "display.max_columns", 30, "display.max_colwidth", 60)
    print(thr.T, ptab, top10.drop(columns="per_study_s"),
          cand[["A", "B", "testable", "why_untestable", "s", "ci_lo", "ci_hi", "studies_with_data",
                "studies_above_floor", "above_floor", "f1_A", "f1_B", "f1_merged", "f1_gain", "coverage_flag",
                "human_match"]].to_string(), grp, vasc.round(3).to_string(),
          cov[["type"] + refs].to_string(), sep="\n")


if __name__ == "__main__":
    main()
