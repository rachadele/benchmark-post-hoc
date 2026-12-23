#!/usr/bin/env python3
"""Bootstrap interval of the F1 gain from merging, per same-family candidate pair (Rachel, 2026-12-11).

Rule: a pair merges if (1) its confusion is above the noise floor in >= 2 studies (column from candidates.tsv:
human above_floor_2plus, mouse above_floor) and (2) the 95% interval of (merged F1 - own F1) lies above 0 for both
members. Replaces the fixed 0.02 gain cutoff.

Per-sample F1 as in the producers (noise_floor_cross_only.f1_per_group, merge_rule_mouse.f1_per_group):
deployed reference only, F1 = 2 TP / (n author + n predicted) per sample, kept only where the sample has author
cells of the group; mean per study, then mean across studies.
Paired difference vs A: merged F1 minus A's F1 in each sample with author A cells (merged F1 is always defined
there); samples without author A cells do not enter the difference vs A (same for B). Mean per study, then across
studies. A member with no author cells in any sample has no difference and fails the rule.
Intervals (2000 resamples, seed 1 per pair, percentile 2.5/97.5):
  main: resample studies with replacement, then samples within each drawn study;
  sensitivity: studies fixed, resample samples within each study (the unit used by the noise-floor producers).
Reads cached count tables only.

Run: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python -I f1_gain_ci.py
"""
import datetime as dt
import hashlib
import json
import os

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
BPH = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
DEPLOYED = "whole_cortex"
NBOOT, SEED = 2000, 1
SETS = {
    "human": dict(counts=f"{BPH}/results_de_merge_level/merge_rule/counts_scvi_rf_500.tsv.gz",
                  cand=f"{BPH}/results_de_merge_level/merge_rule/noise_floor_family/candidates.tsv",
                  kind="candidate (same family)", conf="above_floor_2plus"),
    "mouse": dict(counts=f"{BPH}/results_de_merge_level/merge_rule_mouse/counts_mouse_scvi_rf_500.tsv.gz",
                  cand=f"{BPH}/results_de_merge_level/merge_rule_mouse/candidates.tsv",
                  kind="same family", conf="above_floor"),
}


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def per_sample_f1(c, group, samples):
    """F1 per (study, query); NaN where the sample has no author cells of the group."""
    gs = set(group)
    yt, yp = c.author_subclass.isin(gs), c.predicted_subclass.isin(gs)
    d = c.assign(tp=c.n * (yt & yp), nt=c.n * yt, npd=c.n * yp)
    s = d.groupby(["study", "query"])[["tp", "nt", "npd"]].sum().reindex(samples, fill_value=0)
    f = 2 * s.tp / (s.nt + s.npd)
    return f.where(s.nt > 0)


def hier_mean(v, st):
    """mean per study, then across studies (NaN samples dropped)."""
    s = pd.Series(v).groupby(st).mean().dropna()
    return s.mean() if len(s) else np.nan


def boot(v, st, rng, studies_too):
    """percentile 95% interval of the per-study-then-across-study mean of v."""
    ok = ~np.isnan(v)
    v, st = v[ok], st[ok]
    groups = [v[st == u] for u in np.unique(st)]
    k = len(groups)
    if k == 0:
        return np.nan, np.nan
    out = np.empty(NBOOT)
    for b in range(NBOOT):
        pick = rng.integers(0, k, k) if studies_too else np.arange(k)
        out[b] = np.mean([groups[i][rng.integers(0, len(groups[i]), len(groups[i]))].mean() for i in pick])
    return tuple(np.percentile(out, [2.5, 97.5]))


def run(org, cfg):
    c = pd.read_csv(cfg["counts"], sep="\t", dtype={"n": int})
    c = c[c.reference == DEPLOYED]
    samples = pd.MultiIndex.from_frame(c[["study", "query"]].drop_duplicates().sort_values(["study", "query"]))
    st = samples.get_level_values("study").to_numpy()
    cand = pd.read_csv(cfg["cand"], sep="\t")
    cand = cand[cand.kind == cfg["kind"]]
    rows, dev = [], 0.0
    for r in cand.itertuples():
        a, b = r.A, r.B
        fa, fb, fm = (per_sample_f1(c, g, samples).to_numpy() for g in ((a,), (b,), (a, b)))
        means = [hier_mean(x, st) for x in (fa, fb, fm)]
        for m, ref in zip(means, (r.f1_A, r.f1_B, r.f1_merged)):
            if not (np.isnan(m) and pd.isna(ref)):
                dev = max(dev, abs(m - ref))
        row = dict(organism=org, A=a, B=b, f1_A=means[0], f1_B=means[1], f1_merged=means[2])
        for lab, own in (("A", fa), ("B", fb)):
            d = fm - own  # NaN where the sample has no author cells of this member
            ok = ~np.isnan(d)
            row[f"n_samples_{lab}"] = int(ok.sum())
            row[f"n_studies_{lab}"] = len(np.unique(st[ok]))
            row[f"diff_vs_{lab}"] = hier_mean(d, st)
            row[f"lo_{lab}"], row[f"hi_{lab}"] = boot(d, st, np.random.default_rng(SEED), True)
            row[f"lo_{lab}_samples"], row[f"hi_{lab}_samples"] = boot(d, st, np.random.default_rng(SEED), False)
        row["studies_above_floor"] = int(r.studies_above_floor)
        row["confusion_pass"] = bool(getattr(r, cfg["conf"]))
        row["merge_by_rule"] = bool(row["confusion_pass"] and row["lo_A"] > 0 and row["lo_B"] > 0)
        row["merge_by_rule_samples"] = bool(row["confusion_pass"] and row["lo_A_samples"] > 0
                                            and row["lo_B_samples"] > 0)
        row["old_rule_gain_ge_0.02"] = bool(r.f1_gain >= 0.02) if pd.notna(r.f1_gain) else False
        rows.append(row)
    assert dev < 1e-3, f"{org}: F1 does not reproduce candidates.tsv (max abs diff {dev})"
    return pd.DataFrame(rows), dev, int(len(samples)), int(len(np.unique(st)))


def main():
    started = dt.datetime.now().astimezone().isoformat(timespec="seconds")
    out, meta = [], {}
    for org, cfg in SETS.items():
        t, dev, ns, nst = run(org, cfg)
        out.append(t)
        meta[org] = dict(f1_check_max_abs_diff=dev, n_samples_deployed=ns, n_studies_deployed=nst,
                         n_pairs=len(t), n_confusion_pass=int(t.confusion_pass.sum()),
                         n_merge=int(t.merge_by_rule.sum()), n_merge_samples=int(t.merge_by_rule_samples.sum()))
    t = pd.concat(out)
    tsv = f"{HERE}/f1_gain_ci.tsv"
    t.to_csv(tsv, sep="\t", index=False, float_format="%.4f")
    inputs = [v[k] for v in SETS.values() for k in ("counts", "cand")]
    man = dict(script=__file__, script_sha256=sha(__file__), started=started,
               finished=dt.datetime.now().astimezone().isoformat(timespec="seconds"),
               data_version="census 2024-07-01; scvi_rf; ref_500; cutoff 0; deployed whole_cortex",
               n_boot=NBOOT, seed=SEED, summary=meta,
               inputs={p: sha(p) for p in inputs}, outputs={tsv: sha(tsv)})
    json.dump(man, open(f"{HERE}/manifest.json", "w"), indent=1)
    cols = ["organism", "A", "B", "f1_A", "f1_B", "f1_merged", "diff_vs_A", "lo_A", "hi_A", "diff_vs_B", "lo_B",
            "hi_B", "studies_above_floor", "confusion_pass", "merge_by_rule", "merge_by_rule_samples"]
    with pd.option_context("display.width", 250, "display.max_columns", 30):
        print(t[t.confusion_pass][cols].round(3).to_string(index=False))
    print(json.dumps(meta, indent=1))


if __name__ == "__main__":
    main()
