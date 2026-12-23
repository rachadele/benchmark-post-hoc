#!/usr/bin/env python
"""Per-sample F1 averaged over every configuration, then the within-study tests on those means.

Usage: config_mean_tables.py CACHE_DIR   (same label-table cache as condition_effects_all_configs.py)
Writes c_sample_mean_f1.tsv, c_study_tests.tsv and c_celltype_means.tsv. Each sample (and each sample x cell
type) is averaged over its configurations first, so a sample counts once; cells are never pooled. BH runs over
the tested studies of both species, as in Figure S8. Cell types are described, not tested.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from concurrent.futures import ProcessPoolExecutor
import numpy as np, pandas as pd
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests
import condition_effects_all_configs as c

H = c.HERE
KEY = ["organism", "study", "group"]


def means(org):
    """Per-sample and per-sample x cell-type means; stops if samples of a study differ in configurations."""
    s, lab = c.load(org)
    out = []
    for d, v, by in ((s, "macro_f1", ["organism", "study", "query", "condition"]),
                     (lab, "f1_score", ["organism", "study", "query", "condition", "label"])):
        d = d.assign(label=d.label.astype(str)) if "label" in d else d
        m = d.groupby(by, observed=True)[v].agg(["mean", "size"]).reset_index().rename(columns={"mean": v, "size": "n_configs"})
        unit = ["study"] + (["label"] if "label" in m else [])
        if (m.groupby(unit).n_configs.nunique() > 1).any(): sys.exit(f"ERROR: unbalanced configurations in {org}")
        out.append(m)
    return out


if __name__ == "__main__":
    with ProcessPoolExecutor(6) as pool:
        chk = pool.map(c.check, [c.find(o, f) for o in c.DIRS for f in ("sample_results.tsv.gz", "label_results.tsv.gz")])
        parts = list(pool.map(means, c.DIRS)); list(chk)
    s, lab = (pd.concat([p[i] for p in parts], ignore_index=True) for i in (0, 1))
    b = pd.read_csv(f"{H}/b_study_tests.tsv", sep="\t"); bt = b[b.status == "tested"]
    bl = pd.read_csv(f"{H}/b_celltype_tests.tsv.gz", sep="\t")
    st, ct = [], []
    for (org, study), d in s.groupby(["organism", "study"], sort=False):
        ctl = d.loc[d.condition == "control", "macro_f1"].values
        for g in sorted(set(d.condition) - {"control"}):
            x = d.loc[d.condition == g, "macro_f1"].values
            tested = min(len(ctl), len(x)) >= c.MIN_N
            r = mannwhitneyu(x, ctl, alternative="two-sided") if tested else None
            k = bt[(bt.study == study) & (bt.group == g)]
            st.append(dict(organism=org, study=study, group=g, n_control=len(ctl), n_group=len(x),
                mean_f1_control=ctl.mean(), mean_f1_group=x.mean(), diff_control_minus_group=ctl.mean() - x.mean(),
                W=r.statistic if tested else np.nan, p=r.pvalue if tested else np.nan,
                status="tested" if tested else "too few samples", n_configs=int(d.n_configs.iloc[0]),
                n_configs_tested=len(k), n_configs_adj_lt_05=int((k.p_adj < c.ALPHA).sum())))
            for label, dd in lab[(lab.study == study) & lab.condition.isin(["control", g])].groupby("label"):
                a, e = (dd.loc[dd.condition == q, "f1_score"].values for q in ("control", g))
                if min(len(a), len(e)) < (c.MIN_N if tested else 1): continue
                k = bl[(bl.study == study) & (bl.group == g) & (bl.label == label)]
                ct.append(dict(organism=org, study=study, group=g, label=label, n_control=len(a), n_group=len(e),
                    mean_f1_control=a.mean(), mean_f1_group=e.mean(), diff_control_minus_group=a.mean() - e.mean(),
                    n_configs=int(dd.n_configs.iloc[0]), n_configs_adj_lt_05=int((k.p_adj < c.ALPHA).sum()),
                    status="tested per configuration" if tested else "descriptive"))
    st, ct = pd.DataFrame(st), pd.DataFrame(ct)
    t = st.p.notna(); st["p_adj"] = np.nan
    st.loc[t, "p_adj"] = multipletests(st.loc[t, "p"], method="fdr_bh")[1]
    # with balanced configurations these differences equal the mean of the per-configuration differences
    for new, old, k in ((st, b, KEY), (ct[ct.status != "descriptive"], bl, KEY + ["label"])):
        j = new.merge(old.groupby(k).diff_control_minus_group.agg(["mean", "size"]).reset_index(), on=k, how="left")
        if not (np.allclose(j.diff_control_minus_group, j["mean"], atol=1e-5) and (j.n_configs == j["size"]).all()):
            sys.exit("ERROR: means disagree with the b_* tables")
        print(f"{len(j)} differences match the per-configuration tables")
    for d, f in ((s, "sample_mean_f1"), (st, "study_tests"), (ct, "celltype_means")):
        d.to_csv(f"{H}/c_{f}.tsv", sep="\t", index=False, float_format="%.5g")
    print(st.to_string())
