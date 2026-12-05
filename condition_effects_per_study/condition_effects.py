#!/usr/bin/env python
"""Within-study condition effects on per-sample F1 at the default configuration.

For each query study with >= 2 conditions, compare per-sample subclass F1
(scvi_rf, whole cortex reference, 500 reference cells per type, cutoff 0)
between controls and each disease/perturbation group.
Human conditions follow Figure 2D (control vs each `disease` value); mouse conditions
follow each study's own perturbation (RULES). Both groups >= 3 samples: Wilcoxon rank-sum;
otherwise effect size only, or descriptive when there is a single control. Per sample, then mean;
no pooling of cells, no weighting.
"""
import sys as _sys, pathlib as _pl; _sys.path.insert(0, str(_pl.Path(__file__).resolve().parents[1] / "lib"))
from bph_paths import WORKSPACE  # noqa: E402  (config/paths.env)
import hashlib, json, os, subprocess, datetime
import numpy as np, pandas as pd
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests

HERE = os.path.dirname(os.path.abspath(__file__))
ES = f"{WORKSPACE}/evaluation_summary.nf/2024-07-01"
SUB = "100/dataset_id/SCT/gap_false/aggregated_results/files"
ORGS = {
    "human": dict(dir=f"{ES}/homo_sapiens_three_classifier_cmc_only_relabel_2026-11-20/{SUB}"),
    "mouse": dict(dir=f"{ES}/mus_musculus_split_taxonomy/{SUB}"),
}
CFG = dict(method="scvi_rf", reference="whole cortex", subsample_ref=500, cutoff=0.0, key="subclass")
MIN_TEST, MIN_N_LABEL = 3, 3  # test only when both groups have >= 3 samples
# studies being rescored with new relabel tables (2026-11-20)
PENDING = {"GSE144136", "GSE174332", "GSE180928.1"}

# Control vs perturbation per study. field: sample column holding the perturbation;
# control: its control value(s); drop: values left out of every comparison (with reason).
# Human default follows Figure 2D (disease_state control vs disease, split by `disease`).
# Mouse rules follow each study's own perturbation (see README for differences from Figure 2D).
HUMAN_DEFAULT = dict(field="disease", control=["control"], drop={})
RULES = {
    # 3 untreated mice without saline injection were 3 weeks old; saline and cocaine mice 8-10 weeks
    "GSE124952": dict(field="treatment", control=["saline"], drop={"none": "untreated 3-week-old mice; compared groups 8-10 weeks"}),
    "GSE181021.2": dict(field="treatment", control=["none"], drop={}),
    "GSE185454": dict(field="treatment", control=["Veh - CFC"], drop={}),
    # Gemma `disease` disagrees with sample names (EAE1 "No disease", CTL1 "Peak of the disease"); sample names used
    "GSE199460.2": dict(field="sample_name", control=["CTL"], drop={}),
    "GSE214244.1": dict(field="genotype", control=["wild type genotype"], drop={}),
    "GSE247339.1": dict(field="treatment", control=["sham"], drop={}),
    "GSE247339.2": dict(field="treatment", control=["sham"], drop={}),
}


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()

def filt(df):
    m = np.ones(len(df), bool)
    for k, v in CFG.items(): m &= (df[k] == v).values
    return df[m]

def read(path, cols):
    out = [filt(c) for c in pd.read_csv(path, sep="\t", usecols=cols, chunksize=500_000, low_memory=False)]
    return pd.concat(out, ignore_index=True)

def field_values(d, field):
    if field == "sample_name":  # last token of the query id without trailing digits, e.g. "EAE1 CD31" -> EAE
        return d["query"].str.split().str[2].str.replace(r"\d+$", "", regex=True)
    return d[field].fillna("none").astype(str)

def test(x, y):
    r = mannwhitneyu(y, x, alternative="two-sided")
    return r.statistic, r.pvalue

base = ["query", "study", "disease", "treatment", "genotype", "disease_state", "treatment_state", "age", "query_region", *CFG]
study_rows, label_rows, excl_rows, rule_rows, sample_tabs, inputs = [], [], [], [], [], {}
for org, o in ORGS.items():
    sp, lp = f"{o['dir']}/sample_results.tsv.gz", f"{o['dir']}/label_results.tsv.gz"
    for p in (sp, lp):
        inputs[p] = dict(sha256=sha(p), mtime=datetime.datetime.fromtimestamp(os.path.getmtime(p)).isoformat())
    hdr = pd.read_csv(sp, sep="\t", nrows=0).columns
    cols = [c for c in base if c in hdr]
    s = read(sp, cols + ["macro_f1"])
    assert s["query"].is_unique, "one row per sample expected"
    s["organism"] = org
    tabs = []
    for study, d in s.groupby("study"):
        rule = RULES.get(study, HUMAN_DEFAULT if org == "human" else None)
        assert rule is not None, f"no rule for mouse study {study}"
        v = field_values(d, rule["field"])
        d = d.assign(field_value=v.values, condition=np.where(v.isin(rule["control"]), "control", v),
                     control_definition=f"{rule['field']} in {rule['control']}")
        for val, why in rule["drop"].items():
            m = d.field_value == val
            if m.any():
                excl_rows.append(dict(organism=org, study=study, n_samples=int(m.sum()), reason=f"{rule['field']} = {val}: {why}"))
                d = d[~m]
        counts = d.condition.value_counts()
        rule_rows.append(dict(organism=org, study=study, field=rule["field"], control_value="; ".join(rule["control"]),
            group_values="; ".join(g for g in counts.index if g != "control"),
            n_per_group="; ".join(f"{k}: {n}" for k, n in counts.items()),
            dropped="; ".join(rule["drop"]) or ""))
        tabs.append(d)
    s = pd.concat(tabs, ignore_index=True)
    sample_tabs.append(s)
    lab = read(lp, cols + ["label", "f1_score", "support"])
    lab = lab[lab.support > 0].merge(s[["query", "condition"]], on="query")
    for study, d in s.groupby("study"):
        counts = d.condition.value_counts()
        desc = "; ".join(f"{k}: {v}" for k, v in counts.items())
        if "control" not in counts or len(counts) < 2:
            excl_rows.append(dict(organism=org, study=study, n_samples=len(d), reason=f"no control vs perturbation contrast ({desc})")); continue
        if d.query_region.nunique() > 1 and (d.groupby("condition").query_region.nunique() == 1).all():
            excl_rows.append(dict(organism=org, study=study, n_samples=len(d), reason=f"condition confounded with region ({desc})")); continue
        ctrl = d.loc[d.condition == "control", "macro_f1"].values
        for g in [g for g in counts.index if g != "control"]:
            x = d.loc[d.condition == g, "macro_f1"].values
            if len(ctrl) == 1:
                status = "descriptive (single control)"
            elif min(len(ctrl), len(x)) < MIN_TEST:
                status = "effect size only"
            else:
                status = "tested"
            W, p = test(ctrl, x) if status == "tested" else (np.nan, np.nan)
            study_rows.append(dict(organism=org, study=study, group=g, n_control=len(ctrl), n_group=len(x),
                mean_f1_control=ctrl.mean(), mean_f1_group=x.mean(), diff_control_minus_group=ctrl.mean() - x.mean(),
                median_f1_control=np.median(ctrl), median_f1_group=np.median(x), W=W, p=p, status=status,
                control_definition=d.control_definition.iloc[0], pending_rescore=study in PENDING))
            dl = lab[(lab.study == study) & lab.condition.isin(["control", g])]
            for label, dd in dl.groupby("label"):
                a = dd.loc[dd.condition == "control", "f1_score"].values
                b = dd.loc[dd.condition == g, "f1_score"].values
                # tested contrasts: >= 3 samples per group; untested contrasts: descriptive, >= 1 per group
                need = MIN_N_LABEL if status == "tested" else 1
                if len(a) < need or len(b) < need: continue
                W, p = test(a, b) if status == "tested" else (np.nan, np.nan)
                label_rows.append(dict(organism=org, study=study, group=g, label=label,
                    n_control=len(a), n_group=len(b), mean_f1_control=a.mean(), mean_f1_group=b.mean(),
                    diff_control_minus_group=a.mean() - b.mean(), W=W, p=p,
                    status="tested" if status == "tested" else "descriptive", pending_rescore=study in PENDING))

st, lb = pd.DataFrame(study_rows), pd.DataFrame(label_rows)
# two BH families: tested study-level comparisons, and study x cell type tests
st["p_adj"] = np.nan
t = st.status == "tested"
st.loc[t, "p_adj"] = multipletests(st.loc[t, "p"], method="fdr_bh")[1]
lb["p_adj"] = np.nan
t = lb.status == "tested"
lb.loc[t, "p_adj"] = multipletests(lb.loc[t, "p"], method="fdr_bh")[1]
samples = pd.concat(sample_tabs, ignore_index=True)
samples = samples[samples.study.isin(st.study)][["organism", "study", "query", "field_value", "condition", "control_definition", "macro_f1"]]
outs = {f"{HERE}/study_condition_effects.tsv": st, f"{HERE}/celltype_condition_effects.tsv": lb,
        f"{HERE}/sample_f1.tsv": samples, f"{HERE}/excluded.tsv": pd.DataFrame(excl_rows),
        f"{HERE}/condition_rules.tsv": pd.DataFrame(rule_rows)}
for p, df in outs.items(): df.to_csv(p, sep="\t", index=False, float_format="%.5g")

try:
    commit = subprocess.check_output(["git", "-C", HERE, "rev-parse", "HEAD"], text=True).strip()
except Exception:
    commit = None
json.dump(dict(script=os.path.abspath(__file__), git_commit=commit, data_version="census 2024-07-01",
    run_at=datetime.datetime.now().astimezone().isoformat(timespec="seconds"), config=CFG,
    condition_rules={"human_default": HUMAN_DEFAULT, **RULES},
    min_samples_per_group_test=MIN_TEST, min_samples_per_group_celltype=MIN_N_LABEL,
    bh_families=["study-level", "study x cell type"], pending_rescore=sorted(PENDING),
    inputs=inputs, outputs={p: sha(p) for p in outs}),
    open(f"{HERE}/manifest.json", "w"), indent=1)
print(pd.DataFrame(rule_rows).to_string()); print(pd.DataFrame(excl_rows).to_string()); print(st.to_string()); print(lb.sort_values("p").head(25).to_string()); print(lb[lb.status == "descriptive"].groupby(["study", "group"]).size())
