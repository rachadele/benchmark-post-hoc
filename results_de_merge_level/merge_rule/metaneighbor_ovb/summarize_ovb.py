#!/usr/bin/env python3
"""Summarize MetaNeighborUS one-vs-best AUROCs into type pairs and types (Rachel, 2026-12-11).

Input: metaneighbor_aurocs_one_vs_best.csv from bin/run_metaneighbor.R --one_vs_best (metaneighbor-analysis).
Matrix rows = test study|type, columns = training study|type. Per training column and test study, the best match
holds the AUROC (best vs second best) and the second best holds 1 - AUROC.

Events: one per (training study|type A, test study t != training study). Each event has best type, second type and
AUROC (best vs second). Oriented AUROC of A vs its runner-up = AUROC if best is A, 1 - AUROC if second is A.
Values are averaged over study pairs (MetaNeighbor already summarizes cells per study cluster).

Run: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python -I summarize_ovb.py
"""
import datetime as dt
import hashlib
import json
import os

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
MN = "/space/grp/rschwartz/rschwartz/cell-type-heterogeneity/metaneighbor-analysis"
ASSETS = "/space/grp/rschwartz/rschwartz/sc-annotation-pipeline-rachel-dev/assets"
TYPEMAP_HS = "/space/grp/rschwartz/rschwartz/benchmark-post-hoc/results_de_merge_level/merge_rule/noise_floor_family/type_family.tsv"
CMAP_MM = "/space/grp/rschwartz/rschwartz/annotation-benchmark/meta/census_map_mouse_author.tsv"
RUNS = {  # variant -> (organism, one-vs-best csv)
    "human": ("human", f"{MN}/human/main/results/harmonized_cell_type_one_vs_best/output/metaneighbor_aurocs_one_vs_best.csv"),
    "human_with_ref": ("human", f"{MN}/human/main/results/harmonized_cell_type_with_ref_one_vs_best/output/metaneighbor_aurocs_one_vs_best.csv"),
    "mouse": ("mouse", f"{MN}/mouse/results/harmonized_cell_type_one_vs_best/output/metaneighbor_aurocs_one_vs_best.csv"),
    "mouse_with_ref": ("mouse", f"{MN}/mouse/results/harmonized_cell_type_with_ref_mapped_one_vs_best/output/metaneighbor_aurocs_one_vs_best.csv"),
}
# Rachel, 2026-12-11: with-reference runs now use reference cells mapped to our taxonomy (metaneighbor-analysis
# bin/make_ref_label_map.py, build_input.py --ref_label_map); unmapped reference cells (mouse Meis2, L4 RSP-ACA;
# human "glutamatergic neuron" IT) are dropped. Human rebuilt in place (input first built 2026-12-11); mouse in a
# new *_with_ref_mapped folder (the Sept 2026 with_ref input backs a published supplement).
# author labels the harmonization left coarse or unresolved; family assigned by name, flagged coarse
COARSE = {"GABAergic": "GABAergic interneuron", "Glutamatergic": "glutamatergic neuron", "Neuron": "neuron",
          "Vascular": "brain vascular cell", "Immune": "immune", "unknown": "unknown"}
EXTRA = {"Meis2": "GABAergic interneuron"}  # Allen mouse reference type absent from the census map


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


def families(org):
    if org == "human":
        rn = pd.read_csv(f"{ASSETS}/rename_cells_homo_sapiens.tsv", sep="\t")
        fam = rn.drop_duplicates("subclass_cell_type").set_index("subclass_cell_type").family_cell_type
        tm = pd.read_csv(TYPEMAP_HS, sep="\t")
        out = {r.benchmark_type: fam[r.subclass_cell_type] for r in tm.itertuples()}
    else:
        rn = pd.read_csv(f"{ASSETS}/rename_cells_mus_musculus.tsv", sep="\t")
        cm = pd.read_csv(CMAP_MM, sep="\t")[["author_cell_type", "subclass"]]
        j = cm.merge(rn[["author_cell_type", "family_cell_type"]], on="author_cell_type").drop_duplicates(
            ["subclass", "family_cell_type"])
        assert not j.subclass.duplicated().any()
        out = dict(zip(j.subclass, j.family_cell_type))
    out.update({k: v for k, v in EXTRA.items() if k not in out})
    out.update(COARSE)
    return out


def stype(s):
    """build_input.py names Census reference atlases REF_<file stem>."""
    return "reference" if s.startswith("REF_") else "query"


def events(path):
    m = pd.read_csv(path, index_col=0)
    split = lambda s: s.split("|", 1)  # noqa: E731
    test_study = pd.Series([split(r)[0] for r in m.index], index=m.index)
    rows = []
    for col in m.columns:
        s_tr, a = split(col)
        v = m[col]
        for t, idx in test_study.groupby(test_study).groups.items():
            if t == s_tr:
                continue
            vv = v.loc[idx].dropna()
            if len(vv) < 2:
                continue
            hi = vv.idxmax()
            lo = vv.drop(hi).idxmax()
            auc = float(vv[hi])
            types_in_t = {split(r)[1] for r in idx}
            rows.append(dict(train_study=s_tr, train_study_type=stype(s_tr), type_a=a, test_study=t,
                             test_study_type=stype(t), best=split(hi)[1], second=split(lo)[1],
                             auroc=auc, test_has_a=a in types_in_t))
    return pd.DataFrame(rows), m


def summarize(variant, org, path):
    ev, m = events(path)
    fam = families(org)
    studies_with = pd.Series([c.split("|", 1) for c in m.columns]).apply(pd.Series)
    n_studies = studies_with.groupby(1)[0].nunique()
    # pairs: for each A and partner B != A that appears as best or second
    pr = []
    for (a, b), _ in ev.melt(id_vars=["type_a", "train_study", "test_study", "auroc", "test_has_a"],
                             value_vars=["best", "second"], value_name="b").query("b != type_a").groupby(["type_a", "b"]):
        e = ev[(ev.type_a == a) & ((ev.best == b) | (ev.second == b))]
        ab = e[((e.best == a) & (e.second == b)) | ((e.best == b) & (e.second == a))]
        # oriented: A vs B, >0.5 = A matched A better than B
        ori = np.where(ab.best == a, ab.auroc, 1 - ab.auroc)
        pr.append(dict(variant=variant, organism=org, type_a=a, type_b=b, family_a=fam.get(a, "unmapped"),
                       family_b=fam.get(b, "unmapped"), same_family=fam.get(a) == fam.get(b),
                       b_coarse=b in COARSE, n_studies_a=int(n_studies.get(a, 0)), n_studies_b=int(n_studies.get(b, 0)),
                       n_studies_a_ref=int(sum(stype(x) == "reference" for x in studies_with[studies_with[1] == a][0])),
                       n_study_pairs=len(e), n_study_pairs_with_ref=int(((e.train_study_type == "reference") |
                                                                          (e.test_study_type == "reference")).sum()),
                       mean_auroc_best_vs_second=e.auroc.mean(),
                       n_study_pairs_top2_ab=len(ab), mean_auroc_a_vs_b=float(np.mean(ori)) if len(ab) else np.nan,
                       min_auroc_a_vs_b=float(np.min(ori)) if len(ab) else np.nan,
                       n_test_has_a=int(e.test_has_a.sum()),
                       partner_best_rate=float((e.best == b).mean()),
                       partner_best_rate_test_has_a=float((e[e.test_has_a].best == b).mean()) if e.test_has_a.any() else np.nan))
    pairs = pd.DataFrame(pr)
    # types: events where the test study also has A
    ty = []
    for a in sorted(n_studies.index):
        e = ev[(ev.type_a == a) & ev.test_has_a]
        st = studies_with[studies_with[1] == a][0]
        rec = dict(variant=variant, organism=org, type=a, family=fam.get(a, "unmapped"), coarse=a in COARSE,
                   n_studies=int(n_studies[a]), n_query_studies=int((st.map(stype) == "query").sum()),
                   n_ref_studies=int((st.map(stype) == "reference").sum()), n_study_pairs=len(e),
                   n_study_pairs_query_only=int(((e.train_study_type == "query") & (e.test_study_type == "query")).sum()))
        if len(e):
            in2 = e[(e.best == a) | (e.second == a)]
            ru = np.where(in2.best == a, in2.second, in2.best)
            ori = np.where(in2.best == a, in2.auroc, 1 - in2.auroc)
            vc = pd.Series(ru).value_counts()
            rec.update(n_self_top2=len(in2), self_best_rate=float((e.best == a).mean()),
                       mean_auroc_self_vs_runnerup=float(np.mean(ori)) if len(in2) else np.nan,
                       min_auroc_self_vs_runnerup=float(np.min(ori)) if len(in2) else np.nan,
                       top_runnerup=vc.index[0] if len(vc) else "",
                       top_runnerup_n=int(vc.iloc[0]) if len(vc) else 0,
                       mean_auroc_vs_top_runnerup=float(np.mean(ori[ru == vc.index[0]])) if len(vc) else np.nan,
                       runnerups=";".join(f"{k}:{v}" for k, v in vc.items()),
                       best_when_not_self=";".join(f"{k}:{v}" for k, v in e[e.best != a].best.value_counts().items()))
        else:
            rec.update(note="one study only: no test possible" if n_studies[a] == 1 else "no test")
        ty.append(rec)
    return ev.assign(variant=variant, organism=org), pairs, pd.DataFrame(ty)


def main():
    allev, allp, allt, inputs = [], [], [], {}
    for v, (org, p) in RUNS.items():
        if not os.path.exists(p):
            print(f"skip {v}: {p} missing")
            continue
        inputs[p] = sha(p)
        e, pr, t = summarize(v, org, p)
        allev.append(e), allp.append(pr), allt.append(t)
    ev, pairs, types = (pd.concat(x, ignore_index=True) for x in (allev, allp, allt))
    pairs = pairs.sort_values(["variant", "mean_auroc_a_vs_b", "n_study_pairs"], ascending=[True, True, False])
    out = {"ovb_events.tsv": ev, "ovb_pairs.tsv": pairs, "ovb_types.tsv": types}
    for k, d in out.items():
        d.to_csv(f"{HERE}/{k}", sep="\t", index=False, float_format="%.4f")
    for p in (f"{ASSETS}/rename_cells_homo_sapiens.tsv", f"{ASSETS}/rename_cells_mus_musculus.tsv", TYPEMAP_HS, CMAP_MM):
        inputs[p] = sha(p)
    man = dict(created=dt.datetime.now().astimezone().isoformat(), script=dict(path=os.path.abspath(__file__),
               sha256=sha(os.path.abspath(__file__))), data_version="metaneighbor inputs built 2026-09-16 (mouse), 2026-09-23 (human); "
               "with_ref inputs rebuilt 2026-12-11 with taxonomy-mapped references; one-vs-best run 2026-12-11",
               inputs=inputs, outputs={f"{HERE}/{k}": sha(f"{HERE}/{k}") for k in out})
    json.dump(man, open(f"{HERE}/manifest.json", "w"), indent=1)
    print(types.to_string())


if __name__ == "__main__":
    main()
