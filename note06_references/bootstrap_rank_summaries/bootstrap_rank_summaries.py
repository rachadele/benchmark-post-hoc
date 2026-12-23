#!/usr/bin/env python3
"""
Bootstrap rank summaries for the study-weighted ranking (sc-manuscript Supplementary Note 6).

The existing ranking (reference_coverage/reference_coverage.py, which calls evaluation_summary.nf/bin/plot_config_ranking.py)
calls a configuration "indistinguishable from the best" when the paired-difference interval against the observed top
configuration includes 0. That test conditions on a top configuration picked from the same data. Here we report, from the
SAME 2,000 study resamples, how often each configuration ranks first and the spread of its rank.

Inputs and definitions are copied from reference_coverage.py: per-label F1 at cutoff 0, 500 reference cells per type,
subclass; per-sample macro F1 under "baseline" (labels with query support > 0 that the reference contains; reproduces the
stored macro F1) and "penalized" (coverage penalty: labels with query support > 0 present in at least one reference,
F1 = 0 where this reference lacks it). Study value = mean over its samples; studies with a value for every configuration;
resamples from np.random.default_rng(42).integers(0, n_studies, size=(2000, n_studies)), as in plot_config_ranking.py.
The script checks that it reproduces mean_macro_f1, ci_lo, ci_hi and indistinguishable_from_best in ranking.tsv.

Levels (within each resample):
  config      classifier x reference
  classifier  best reference per classifier (max over references of the resampled mean)
  reference   mean over the three classifiers
Ties: resampled means are rounded to 12 decimals; tied units share the average rank; P(rank 1) splits one resample's
credit equally among units tied for first (p_rank1), p_rank1_strict counts only resamples with a unique first, and
n_resamples_tied_first counts resamples where the unit shared first place. Rank intervals are np.percentile (linear) of
the average ranks at 2.5 and 97.5, as in plot_config_ranking.py.

Outputs (--out_dir, default this folder): config_rank_summary.tsv, classifier_rank_summary.tsv,
classifier_best_reference.tsv, reference_rank_summary.tsv, per_study_top_configs.tsv (per study: top and runner-up
configuration, gap, rank of the species' overall top configuration), per_species_study_consistency.tsv (overall top-two gap,
pairwise Spearman correlation of per-study configuration rankings), missing_type_coverage.tsv (proportion of query cells in
author types each reference lacks), manifest.json
"""
import sys as _sys, pathlib as _pl; _sys.path.insert(0, str(_pl.Path(__file__).resolve().parents[2] / "lib"))
from bph_paths import REPO_ROOT, WORKSPACE  # noqa: E402  (config/paths.env)
import argparse, hashlib, json, sys
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata, spearmanr

ROOT = Path(WORKSPACE)
SUMMARY = ROOT / "evaluation_summary.nf/2024-07-01"
BPH = Path(REPO_ROOT)
# pre-relabel results used by the manuscript (not homo_sapiens_three_classifier_cmc_only_relabel_2026-11-20)
ORGS = {
    "homo_sapiens": (SUMMARY / "homo_sapiens_three_classifier_cmc_only/100/dataset_id/SCT/gap_false",
                     BPH / "note06_references/reference_coverage/ranking.tsv"),
    "mus_musculus": (SUMMARY / "mus_musculus_split_taxonomy/100/dataset_id/SCT/gap_false",
                     BPH / "note06_references/reference_coverage/mouse_split_taxonomy/ranking.tsv"),
}
PRODUCER = BPH / "note06_references/reference_coverage/reference_coverage.py"
RANKER = ROOT / "evaluation_summary.nf/bin/plot_config_ranking.py"
SUB, KEY, CUTOFF, N_BOOT, SEED = 500, "subclass", 0, 2000, 42
SCHEMES = ["baseline", "penalized"]
DATA_VERSION = ("census 2024-07-01; subclass, 500 reference cells per type, threshold 0; human "
                "homo_sapiens_three_classifier_cmc_only (pre-relabel), mouse mus_musculus_split_taxonomy")


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def per_sample(base):
    """Per-sample macro F1 under baseline and penalized, exactly as reference_coverage.py computes it."""
    sr = base / "aggregated_results/files/sample_results.tsv.gz"
    acr = pd.read_csv(sr, sep="\t", usecols=["study", "reference", "reference_acronym"]).drop_duplicates()
    studies = set(acr.study)
    acronym = dict(zip(acr.reference.str.replace(" ", "_"), acr.reference_acronym))
    f = base / f"params_added/ref_{SUB}_cutoff_{CUTOFF}_f1_results.tsv.gz"
    d0 = pd.read_csv(f, sep="\t", usecols=["study", "query", "reference", "label", "f1_score", "support",
                                           "ref_support", "method", "key", "macro_f1", "cutoff"])
    d0 = d0[d0.study.isin(studies) & (d0.cutoff == 0)]
    dk = d0[d0.key == KEY]
    rs = {r: set(g.label[g.ref_support > 0]) for r, g in dk.groupby("reference")}
    union = set.union(*rs.values())
    d = dk[dk.support > 0].copy()
    d["in_ref"] = d.ref_support > 0
    d["in_union"] = d.label.isin(union)
    g = ["study", "query", "reference", "method"]
    per = {"baseline": d[d.in_ref].groupby(g).f1_score.mean(),
           "penalized": d[d.in_union].assign(f=lambda x: x.f1_score.where(x.in_ref, 0.0)).groupby(g).f.mean()}
    stored = d.groupby(g).macro_f1.first()
    assert np.allclose(per["baseline"], stored.loc[per["baseline"].index], equal_nan=True)
    out = {}
    for scheme, s in per.items():
        t = s.rename("macro_f1").reset_index()
        t["reference_acronym"] = t.reference.map(acronym)
        out[scheme] = t
    return out, [sr, f], d, rs, acronym


def study_matrix(t):
    """Study x config matrix as plot_config_ranking.py builds it (config = method|ref|cutoff, sorted columns)."""
    t = t.dropna(subset=["macro_f1"]).copy()
    t["ref"] = t.reference_acronym.fillna(t.reference)
    t["config"] = t.method + "|" + t.ref + "|" + "0"
    return t.groupby(["study", "config"]).macro_f1.mean().unstack("config")


def coverage(d, rs, acronym, org):
    """Proportion of evaluated query cells (labels with support > 0) in author types a reference lacks (ref_support == 0 for
    that reference, but present in at least one reference, as in the coverage penalty). Per sample, then mean per study,
    then mean over studies (study_weighted); pooled = summed cells over all samples, as reference_coverage.py's
    coverage.tsv study == ALL rows (the source of the manuscript's mouse 11%, which used 100 reference cells per type).
    'ANY' = types missing from at least one reference; 'NONE' = author types in no reference (excluded from the penalty)."""
    q = d.drop_duplicates(["study", "query", "label"])[["study", "query", "label", "support"]]
    union, inter = set.union(*rs.values()), set.intersection(*rs.values())
    sets = {acronym.get(r, r): union - labs for r, labs in rs.items()}
    sets["ANY"] = union - inter
    sets["NONE"] = set(q.label) - union
    rows = []
    tot = q.groupby(["study", "query"]).support.sum()
    for ref, miss in sets.items():
        m = q[q.label.isin(miss)].groupby(["study", "query"]).support.sum().reindex(tot.index, fill_value=0)
        frac = (m / tot).groupby("study").mean()
        by_type = q[q.label.isin(miss)].groupby("label").support.sum().sort_values(ascending=False)
        rows.append(dict(organism=org, subsample_ref=SUB, key=KEY, reference=ref, n_missing_types_in_queries=len(by_type),
                         missing_types_cells=";".join(f"{k} ({int(v)})" for k, v in by_type.items()),
                         frac_study_weighted=frac.mean(), frac_pooled=m.sum() / tot.sum(),
                         frac_study_min=frac.min(), frac_study_max=frac.max(), n_studies=len(frac),
                         n_cells=int(tot.sum()), n_cells_missing=int(m.sum())))
    return rows


# configurations followed per study (the observed overall top configuration of each species, baseline scheme)
FOCUS = {"homo_sapiens": "scvi_rf|WT-DSADAS|0", "mus_musculus": "seurat|SRFACHR1|0"}


def per_study_tables(full, S, tag, org):
    """Per study: top and runner-up configuration, their gap, the rank of FOCUS[org]; per species: overall top-two gap and
    pairwise Spearman correlation of configuration rankings between studies (configurations present in both; spearmanr
    gives tied values their average rank). Ties use values rounded to 12 decimals."""
    rows = []
    for study, v in full.iterrows():
        v = v.dropna().sort_values(ascending=False)
        r = rankdata(-np.round(v.to_numpy(), 12), method="average")
        f = FOCUS[org]
        vr = np.round(v.to_numpy(), 12)
        tied = list(v.index[vr == vr[0]])  # ties at the top: top_config is then the first of these in sort order
        rows.append(dict(**tag, study=study, n_configs=len(v), n_tied_top=len(tied), tied_top_configs=";".join(tied),
                         focus_tied_top=f in tied, top_config=v.index[0], top_f1=v.iloc[0],
                         runner_up_config=v.index[1], runner_up_f1=v.iloc[1], top_gap=v.iloc[0] - v.iloc[1],
                         focus_config=f, focus_f1=v.get(f, np.nan),
                         focus_rank=r[list(v.index).index(f)] if f in v.index else np.nan,
                         in_overall_ranking=study in S.index))
    m = S.mean().sort_values(ascending=False)
    rho, shared = [], []
    st = list(full.index)
    for i in range(len(st)):
        for j in range(i + 1, len(st)):
            b = full.loc[[st[i], st[j]]].dropna(axis=1)
            rho.append(spearmanr(b.iloc[0], b.iloc[1]).statistic)
            shared.append(b.shape[1])
    summ = dict(**tag, overall_top_config=m.index[0], overall_top_f1=m.iloc[0], overall_runner_up_config=m.index[1],
                overall_runner_up_f1=m.iloc[1], overall_top_gap=m.iloc[0] - m.iloc[1],
                n_studies_won_by_overall_top=sum(r["top_config"] == m.index[0] and r["n_tied_top"] == 1 for r in rows),
                n_studies_tied_top_incl_overall_top=sum(m.index[0] in r["tied_top_configs"].split(";") and r["n_tied_top"] > 1
                                                       for r in rows),
                n_study_pairs=len(rho), spearman_mean=np.mean(rho), spearman_min=np.min(rho), spearman_max=np.max(rho),
                shared_configs_min=min(shared), shared_configs_max=max(shared))
    return rows, summ


def rank_summary(boot, obs, names):
    """boot: n_boot x n_units resampled scores (higher is better); obs: observed scores."""
    b = np.round(boot, 12)
    r = rankdata(-b, method="average", axis=1)
    top = b == b.max(axis=1, keepdims=True)
    n_top = top.sum(axis=1, keepdims=True)
    o = np.round(obs, 12)
    return pd.DataFrame({
        "unit": names, "observed_score": obs,
        "observed_rank": rankdata(-o, method="average"),
        "score_ci_lo": np.percentile(boot, 2.5, axis=0), "score_ci_hi": np.percentile(boot, 97.5, axis=0),
        "p_rank1": (top / n_top).mean(axis=0),
        "p_rank1_strict": (top & (n_top == 1)).mean(axis=0),
        "n_resamples_tied_first": (top & (n_top > 1)).sum(axis=0),
        "median_rank": np.median(r, axis=0),
        "rank_lo": np.percentile(r, 2.5, axis=0), "rank_hi": np.percentile(r, 97.5, axis=0),
        "n_units": len(names),
    })


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--out_dir", type=Path, default=Path(__file__).resolve().parent)
    p.add_argument("--human_summary", type=Path, default=None,
                   help="other human evaluation_summary gap_false dir (e.g. the relabel rescore); no ranking.tsv exists "
                        "for it, so the reproduction check is skipped")
    p.add_argument("--mouse_summary", type=Path, default=None,
                   help="other mouse evaluation_summary gap_false dir (e.g. mus_musculus_wmb_labels); reproduction check skipped")
    p.add_argument("--organisms", default="homo_sapiens,mus_musculus")
    p.add_argument("--data_version", default=None, help="replaces the default data_version string in manifest.json")
    a = p.parse_args()
    global DATA_VERSION
    orgs = {k: v for k, v in ORGS.items() if k in a.organisms.split(",")}
    if a.human_summary is not None:
        orgs["homo_sapiens"] = (a.human_summary, None)
    if a.mouse_summary is not None:
        orgs["mus_musculus"] = (a.mouse_summary, None)
    if a.data_version:
        DATA_VERSION = a.data_version
    a.out_dir.mkdir(parents=True, exist_ok=True)
    cfg_rows, cls_rows, best_rows, ref_rows, inputs, checks = [], [], [], [], [], {}
    study_rows, summ_rows, cov_rows = [], [], []
    for org, (base, ranking) in orgs.items():
        per, files, d, rs, acronym = per_sample(base)
        cov_rows += coverage(d, rs, acronym, org)
        inputs += files + ([ranking] if ranking else [])
        if ranking:
            old = pd.read_csv(ranking, sep="\t")
            old = old[(old.organism == org) & (old.subsample_ref == SUB) & (old.key == KEY)]
        for scheme in SCHEMES:
            full = study_matrix(per[scheme])
            S = full.dropna()  # studies with a result in every config, as in plot_config_ranking.py
            configs = list(S.columns)
            X = S.to_numpy()
            n_st = X.shape[0]
            rng = np.random.default_rng(SEED)
            idx = rng.integers(0, n_st, size=(N_BOOT, n_st))
            boot = np.stack([X[i].mean(axis=0) for i in idx])
            mean = X.mean(axis=0)
            meth = np.array([c.split("|")[0] for c in configs])
            ref = np.array([c.split("|")[1] for c in configs])
            tag = dict(organism=org, scheme=scheme, n_studies=n_st, n_resamples=N_BOOT)

            # reproduce the existing ranking (same inputs, same resamples)
            best = int(np.argmax(mean))
            lo, hi = np.percentile(boot[:, [best]] - boot, [2.5, 97.5], axis=0)
            ind = (lo <= 0) & (hi >= 0)
            ok = None
            if ranking:
                o = old[old.scheme == scheme].set_index(["method", "reference"]).loc[list(zip(meth, ref))]
                ok = bool(np.allclose(o.mean_macro_f1, mean) and np.allclose(o.ci_lo, np.percentile(boot, 2.5, axis=0))
                          and np.allclose(o.ci_hi, np.percentile(boot, 97.5, axis=0))
                          and (o.indistinguishable_from_best.to_numpy() == ind).all())
                assert ok, f"{org} {scheme}: does not reproduce {ranking}"
            checks[f"{org}/{scheme}"] = dict(reproduces_ranking_tsv=ok, n_configs=len(configs), n_studies=n_st,
                                             studies=list(S.index), n_indistinguishable_from_best=int(ind.sum()))

            c = rank_summary(boot, mean, configs)
            c.insert(1, "method", meth)
            c.insert(2, "reference", ref)
            c["old_indistinguishable_from_best"] = ind
            cfg_rows.append(c.drop(columns="unit").assign(**tag))

            # classifier level: best reference per classifier within each resample
            ms = sorted(set(meth))
            cb = np.stack([boot[:, meth == m].max(axis=1) for m in ms], axis=1)
            co = np.array([mean[meth == m].max() for m in ms])
            cs = rank_summary(cb, co, ms).rename(columns={"unit": "method"})
            cs["observed_best_reference"] = [ref[meth == m][np.argmax(mean[meth == m])] for m in ms]
            cls_rows.append(cs.assign(**tag))
            for m in ms:
                sub = boot[:, meth == m]
                rr = ref[meth == m]
                win = rank_summary(sub, mean[meth == m], list(rr))
                best_rows.append(win[["unit", "observed_score", "observed_rank", "p_rank1", "p_rank1_strict",
                                      "median_rank", "rank_lo", "rank_hi"]]
                                 .rename(columns={"unit": "reference"}).assign(method=m, **tag))

            # reference level: mean over classifiers
            rs_ = sorted(set(ref))
            assert all((ref == r).sum() == len(ms) for r in rs_), "reference missing a classifier"
            rb = np.stack([boot[:, ref == r].mean(axis=1) for r in rs_], axis=1)
            ro = np.array([mean[ref == r].mean() for r in rs_])
            ref_rows.append(rank_summary(rb, ro, rs_).rename(columns={"unit": "reference"}).assign(**tag))

            ps, sm = per_study_tables(full, S, dict(organism=org, scheme=scheme), org)
            study_rows += ps
            summ_rows.append(sm)

    def write(rows, name, lead, by=("observed_rank",)):
        t = pd.concat(rows, ignore_index=True)
        t = t[lead + [c for c in t.columns if c not in lead]].sort_values(["organism", "scheme", *by])
        t.to_csv(a.out_dir / name, sep="\t", index=False, float_format="%.6g")
        return a.out_dir / name

    outs = [write(cfg_rows, "config_rank_summary.tsv", ["organism", "scheme", "method", "reference"]),
            write(cls_rows, "classifier_rank_summary.tsv", ["organism", "scheme", "method"]),
            write(best_rows, "classifier_best_reference.tsv", ["organism", "scheme", "method", "reference"],
                  by=("method", "observed_rank")),
            write(ref_rows, "reference_rank_summary.tsv", ["organism", "scheme", "reference"])]
    me = Path(__file__).resolve()
    for rows, name in [(study_rows, "per_study_top_configs.tsv"), (cov_rows, "missing_type_coverage.tsv"), (summ_rows, "per_species_study_consistency.tsv")]:
        pd.DataFrame(rows).to_csv(a.out_dir / name, sep="\t", index=False, float_format="%.6g")
        outs.append(a.out_dir / name)
    allin = inputs + [PRODUCER, RANKER]
    json.dump({
        "script": str(me), "script_sha256": sha256(me), "command": " ".join(sys.argv),
        "timestamp": datetime.now().astimezone().isoformat(timespec="seconds"), "data_version": DATA_VERSION,
        "settings": dict(subsample_ref=SUB, key=KEY, cutoff=CUTOFF, n_resamples=N_BOOT, seed=SEED, schemes=SCHEMES,
                         numpy=np.__version__, pandas=pd.__version__),
        "inputs": {str(f): {"sha256": sha256(f),
                            "ingested": datetime.fromtimestamp(f.stat().st_mtime).astimezone().isoformat(timespec="seconds")}
                   for f in allin},
        "reproduction_checks": checks,
        "outputs": {str(f): sha256(f) for f in outs},
    }, open(a.out_dir / "manifest.json", "w"), indent=1)
    print(json.dumps(checks, indent=1))


if __name__ == "__main__":
    main()
