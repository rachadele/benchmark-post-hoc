#!/usr/bin/env python
"""Within-study condition effects on per-sample subclass F1 in every configuration.

Copied from ../condition_effects_per_study/condition_effects.py (Figure S8), same condition rules and tests,
repeated per classifier x reference x reference size x cutoff. Existing per-sample outputs only.
Usage: condition_effects_all_configs.py CACHE_DIR   (label-table cache, any new or existing folder)
Writes a_* (three classifiers, aggregated reference, 500, cutoff 0) first, then b_* (whole grid).

BH, per configuration, separately for study-level and cell-type tests. The aggregated reference exists in both
species, so its human and mouse tests share one family, as in Figure S8. Single references belong to one
species, so their families hold that species only.
"""
import datetime, hashlib, json, os, subprocess, sys
from concurrent.futures import ProcessPoolExecutor
import numpy as np, pandas as pd, pyarrow as pa, pyarrow.csv as pc, pyarrow.compute as pcp
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests

HERE = os.path.dirname(os.path.abspath(__file__))
CUR = os.path.join(os.path.dirname(os.path.dirname(HERE)), "note09_condition_effects/condition_effects_per_study")
CACHE = os.path.abspath(sys.argv[1])
CM = json.load(open(f"{CUR}/manifest.json"))          # inputs, hashes and rules of the current Figure S8 run
RULES = {k: v for k, v in CM["condition_rules"].items() if k != "human_default"}
HUMAN_DEFAULT = CM["condition_rules"]["human_default"]
DIRS = {"human": "homo_sapiens_three_classifier_cmc_only_relabel_2026-11-20", "mouse": "mus_musculus_split_taxonomy"}
CFG = ["method", "reference", "subsample_ref", "cutoff"]
AGG, MIN_N, ALPHA, WORKERS = "whole cortex", 3, 0.05, 12
META = ["query", "study", "disease", "treatment", "genotype", "query_region"]


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()

def find(org, name):
    hit = [p for p in CM["inputs"] if DIRS[org] in p and p.endswith(f"/{name}")]
    if len(hit) != 1: sys.exit(f"ERROR: {name} for {org} not found once in {CUR}/manifest.json")
    if not os.path.exists(hit[0]): sys.exit(f"ERROR: missing input {hit[0]}")
    return hit[0]

def check(p):
    got = sha(p)
    if got != CM["inputs"][p]["sha256"]: sys.exit(f"ERROR: {p} differs from the Figure S8 input ({got})")
    return p, dict(sha256=got, mtime=datetime.datetime.fromtimestamp(os.path.getmtime(p)).isoformat())

def read(p, cols):
    """Subclass rows of a results table; streamed, cached as parquet under its sha256."""
    c = f"{CACHE}/{CM['inputs'][p]['sha256']}.parquet"
    if not os.path.exists(c):
        types = {"subsample_ref": pa.int64(), "cutoff": pa.float64(), "f1_score": pa.float64(),
                 "macro_f1": pa.float64(), "support": pa.float64()}
        rd = pc.open_csv(p, parse_options=pc.ParseOptions(delimiter="\t"),
            read_options=pc.ReadOptions(block_size=1 << 25),
            convert_options=pc.ConvertOptions(include_columns=cols + ["key"],
                column_types={k: types.get(k, pa.string()) for k in cols + ["key"]}, strings_can_be_null=False))
        t = pa.Table.from_batches([b.filter(pcp.equal(b["key"], "subclass")) for b in rd])
        d = t.drop(["key"]).to_pandas()
        for k in d.select_dtypes(["object", "string"]): d[k] = d[k].astype("category")
        d.to_parquet(c + ".part"); os.replace(c + ".part", c)
    return pd.read_parquet(c)

def field_values(d, field):
    if field == "sample_name":  # e.g. "EAE1 CD31" -> EAE
        return d["query"].astype(str).str.split().str[2].str.replace(r"\d+$", "", regex=True)
    return d[field].astype(str).replace("", "none").replace("None", "none")

def load(org):
    s = read(find(org, "sample_results.tsv.gz"), META + CFG + ["macro_f1"])
    lab = read(find(org, "label_results.tsv.gz"), ["query", "study", "label", "f1_score", "support"] + CFG)
    if s.duplicated(CFG + ["query"]).any() or lab.duplicated(CFG + ["query", "label"]).any():
        sys.exit(f"ERROR: duplicate rows in {org}")
    if s.macro_f1.isna().any() or lab.f1_score.isna().any(): sys.exit(f"ERROR: missing F1 in {org}")
    # condition is a property of the sample: define it once, then join
    m = s[META].drop_duplicates()
    if m["query"].duplicated().any(): sys.exit(f"ERROR: sample metadata differ among configurations in {org}")
    parts = []
    for study, d in m.groupby("study", observed=True):
        rule = RULES.get(study, HUMAN_DEFAULT if org == "human" else None)
        if rule is None: sys.exit(f"ERROR: no rule for mouse study {study}")
        v = field_values(d, rule["field"])
        d = d.assign(condition=np.where(v.isin(rule["control"]), "control", v))[~v.isin(list(rule["drop"])).values]
        n = d.condition.value_counts()
        if "control" not in n or len(n) < 2: continue
        if d.query_region.nunique() > 1 and (d.groupby("condition").query_region.nunique() == 1).all(): continue
        parts.append(d[["query", "condition"]])
    m = pd.concat(parts)
    for d in (s, lab): d["query"] = d["query"].astype(str); d["study"] = d["study"].astype(str)
    lab = lab[lab.support > 0]
    s = s[["query", "study", "macro_f1"] + CFG].merge(m, on="query"); lab = lab.merge(m, on="query")
    s["organism"] = org; lab["organism"] = org
    return s, lab

def config_tests(job):
    cfg, s, lab = job
    st, lb = [], []
    for (org, study), d in s.groupby(["organism", "study"]):
        c = d.loc[d.condition == "control", "macro_f1"].values
        for g in sorted(set(d.condition) - {"control"}):
            x = d.loc[d.condition == g, "macro_f1"].values
            tested = min(len(c), len(x)) >= MIN_N
            r = mannwhitneyu(x, c, alternative="two-sided") if tested else None
            st.append(dict(organism=org, study=study, group=g, n_control=len(c), n_group=len(x), mean_f1_control=c.mean(),
                mean_f1_group=x.mean(), diff_control_minus_group=c.mean() - x.mean(),
                W=r.statistic if tested else np.nan, p=r.pvalue if tested else np.nan,
                status="tested" if tested else "too few samples"))
            if not tested: continue
            for label, dd in lab[(lab.study == study) & lab.condition.isin(["control", g])].groupby("label", observed=True):
                a, b = (dd.loc[dd.condition == k, "f1_score"].values for k in ("control", g))
                if min(len(a), len(b)) < MIN_N: continue
                r = mannwhitneyu(b, a, alternative="two-sided")
                lb.append(dict(organism=org, study=study, group=g, label=label, n_control=len(a), n_group=len(b),
                    mean_f1_control=a.mean(), mean_f1_group=b.mean(), diff_control_minus_group=a.mean() - b.mean(),
                    W=r.statistic, p=r.pvalue))
    out = []
    for df in (pd.DataFrame(st), pd.DataFrame(lb)):
        for i, (k, v) in enumerate(zip(CFG, cfg)): df.insert(i, k, v)
        t = df.p.notna()
        if "status" in df: assert (t == (df.status == "tested")).all()
        else: assert t.all()
        df["p_adj"] = np.nan
        df.loc[t, "p_adj"] = multipletests(df.loc[t, "p"], method="fdr_bh")[1]
        df["n_tests_in_family"] = int(t.sum())
        out.append(df)
    return out

def run(s, lab, prefix, pool):
    ls = dict(list(lab.groupby(CFG, observed=True)))
    jobs = [(k, d, ls[k]) for k, d in s.groupby(CFG, observed=True)]
    res = list(pool.map(config_tests, jobs, chunksize=4))
    st, lb = (pd.concat([r[i] for r in res], ignore_index=True) for i in (0, 1))
    for df in (st, lb):  # sensitivity: one BH family over every test of the scope
        t = df.p.notna(); df["p_adj_all_configs"] = np.nan
        df.loc[t, "p_adj_all_configs"] = multipletests(df.loc[t, "p"], method="fdr_bh")[1]
    st.to_csv(f"{HERE}/{prefix}_study_tests.tsv", sep="\t", index=False, float_format="%.5g")
    lb.to_csv(f"{HERE}/{prefix}_celltype_tests.tsv.gz", sep="\t", index=False, float_format="%.5g",
              compression=dict(method="gzip", mtime=0))
    return st, lb

def summarise(st, lb, prefix):
    t = st[st.status == "tested"]
    def agg(d, by):
        return d.groupby(by).agg(n_configs=("p", "size"), n_raw_p_lt_05=("p", lambda x: (x < ALPHA).sum()),
            n_adj_lt_05=("p_adj", lambda x: (x < ALPHA).sum()),
            n_adj_all_configs_lt_05=("p_adj_all_configs", lambda x: (x < ALPHA).sum()), min_p=("p", "min"),
            min_p_adj=("p_adj", "min"), diff_min=("diff_control_minus_group", "min"),
            diff_median=("diff_control_minus_group", "median"), diff_max=("diff_control_minus_group", "max"),
            n_lower_in_group=("diff_control_minus_group", lambda x: (x > 0).sum())).reset_index()
    out = {"study_summary": agg(t, ["organism", "study", "group"]),
           "study_summary_by_classifier": agg(t, ["organism", "study", "group", "method"]),
           "celltype_summary": agg(lb, ["organism", "study", "group", "label"]).sort_values("min_p_adj")}
    for k, d in out.items(): d.to_csv(f"{HERE}/{prefix}_{k}.tsv", sep="\t", index=False, float_format="%.5g")
    cf = st.groupby(CFG).size().index
    sig_s, sig_l = (d[d.p_adj < ALPHA].groupby(CFG).size() for d in (t, lb))
    hum = t[t.organism == "human"].groupby(CFG).size().index
    n = dict(n_configs=len(cf), n_human_configs=len(hum), n_study_tests=len(t), n_celltype_tests=len(lb),
        n_configs_with_significant_study=len(sig_s), n_configs_with_significant_celltype=len(sig_l),
        n_configs_with_either=len(sig_s.index.union(sig_l.index)),
        n_significant_study_tests=int(sig_s.sum()), n_significant_celltype_tests=int(sig_l.sum()),
        min_study_p_adj=t.p_adj.min(), min_celltype_p_adj=lb.p_adj.min(),
        n_study_all_configs_bh=int((t.p_adj_all_configs < ALPHA).sum()), n_celltype_all_configs_bh=int((lb.p_adj_all_configs < ALPHA).sum()))
    json.dump(n, open(f"{HERE}/{prefix}_numbers.json", "w"), indent=1, default=float)
    print(prefix, json.dumps(n, indent=1, default=float)); return n


if __name__ == "__main__":
    os.makedirs(CACHE, exist_ok=True)
    paths = [find(o, f) for o in DIRS for f in ("sample_results.tsv.gz", "label_results.tsv.gz")]
    with ProcessPoolExecutor(WORKERS) as pool:
        chk = pool.map(check, paths); parts = list(pool.map(load, DIRS)); inputs = dict(chk)
        s, lab = (pd.concat([p[i] for p in parts], ignore_index=True) for i in (0, 1))
        s["reference"] = s.reference.astype(str); lab["reference"] = lab.reference.astype(str)
        s["method"] = s.method.astype(str); lab["method"] = lab.method.astype(str)
        pick = lambda d: d[(d.reference == AGG) & (d.subsample_ref == 500) & (d.cutoff == 0)]
        sa, la = run(pick(s), pick(lab), "a", pool)
        pick(s).drop(columns=["reference", "subsample_ref", "cutoff"]).to_csv(f"{HERE}/a_sample_f1.tsv", sep="\t", index=False, float_format="%.5g")
        # the scVI RF rows must reproduce the current Figure S8 tables
        for new, f, k in ((sa, "study", ["study", "group"]), (la, "celltype", ["study", "group", "label"])):
            old = pd.read_csv(f"{CUR}/{f}_condition_effects.tsv", sep="\t")
            old = old[old.status == "tested"]
            j = new[(new.method == "scvi_rf") & new.p.notna()].merge(old, on=k, how="outer", suffixes=("", "_old"), indicator=True)
            ok = (j._merge == "both").all() and all(np.allclose(j[c], j[c + "_old"], rtol=1e-3, atol=1e-5)
                for c in ("diff_control_minus_group", "W", "p", "p_adj"))
            if not ok: sys.exit(f"ERROR: scVI RF {f} tests do not reproduce {CUR}")
            print(f"reproduced {len(j)} current {f} tests")
        summarise(sa, la, "a")
        sb, lb = run(s, lab, "b", pool)
        summarise(sb, lb, "b")
    outs = sorted(f"{HERE}/{f}" for f in os.listdir(HERE) if f[:2] in ("a_", "b_") and f.endswith((".tsv", ".tsv.gz", ".json")))
    commit = subprocess.run(["git", "-C", HERE, "rev-parse", "HEAD"], text=True, capture_output=True, check=True).stdout.strip()
    json.dump(dict(script=os.path.abspath(__file__), script_sha256=sha(os.path.abspath(__file__)), git_commit=commit,
        note="script not committed at run time", copied_from=f"{CUR}/condition_effects.py", data_version=CM["data_version"],
        run_at=datetime.datetime.now().astimezone().isoformat(timespec="seconds"), grid=CFG, key="subclass",
        condition_rules=CM["condition_rules"], min_samples_per_group=MIN_N, alpha=ALPHA,
        bh_families="per configuration, study-level and cell-type tests apart; p_adj_all_configs is one family per scope",
        inputs=inputs, outputs={p: sha(p) for p in outs}), open(f"{HERE}/manifest.json", "w"), indent=1)
