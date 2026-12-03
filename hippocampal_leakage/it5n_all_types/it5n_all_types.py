#!/usr/bin/env python3
"""Does the it5n reference scheme (L2/3-6 IT 5N, every other merged label N) hurt cell types other than IT?

Read-only over the fine_type_pilot_2026-11-09 outputs; no new predictions and no new metric.
Schemes: baseline (paper run score_split_allcutoffs) and it5n (pilot score/it5n), resolved with the pilot's own
analyze.root(). N = 50, 100, 500; scvi_knn, scvi_rf, seurat; references whole_cortex, Yao 10x, Yao SMART-Seq v4;
queries GSE124952 (PFC, 15 samples) and GSE185454 (hippocampus, 4 samples); cutoff 0.

Metrics: precision, recall and F1 rows of the pipeline's label_transfer_metrics *.summary.scores.tsv.gz (written by
annotation-benchmark score/bin/classify_all.py), keys subclass and class, author labels with support > 0.
Per reference: mean over samples. Reference-averaged: mean over references within sample, then over samples
(as the pilot's all_celltypes.py). No cell pooling, no weighting.

Destinations: raw reference label = argmax of probs.tsv.gz (what classify_all does at cutoff 0), row-aligned with
<query>.obs.relabel.tsv, joined on cell_id to predicted_meta (which drops author-unlabeled cells). Per sample, the
share of each author subclass's cells sent to each raw label; then mean over samples.

Run: PYTHONNOUSERSITE=1 /home/rschwartz/anaconda3/envs/scanpyenv/bin/python it5n_all_types.py
"""
import sys as _sys, pathlib as _pl; _sys.path.insert(0, str(_pl.Path(__file__).resolve().parents[2] / "lib"))
from bph_paths import NF_RESULTS  # noqa: E402  (config/paths.env)
import hashlib
import json
import sys
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

PILOT = Path(f"{NF_RESULTS}/fine_type_pilot_2026-11-09")
sys.path.insert(0, str(PILOT / "scripts"))
from analyze import METHODS, PAPER, REFS, root  # noqa: E402

HERE = Path(__file__).resolve().parent
SCHEMES = ["baseline", "it5n"]
NS = [50, 100, 500]
STUDIES = {"GSE124952": 15, "GSE185454": 4}
REF_SHORT = {REFS[0]: "whole_cortex", REFS[1]: "Yao_10x", REFS[2]: "Yao_SSv4"}


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def probs_dir(scheme, n, m, study, r, q):
    if scheme == "baseline":
        return PAPER / f"predict_split/ref_{n}/predictions/{m}/{study}/{r}/{q}"
    return PILOT / f"predict/it5n/ref_{n}/predictions/{m}/{study}/{r}/{q}"


def one(job):
    scheme, n, m, study, r, d = job
    q = d.name
    base = dict(scheme=scheme, N=n, method=m, study=study, reference=REF_SHORT[r], query=q)
    sc, = d.glob("label_transfer_metrics/*.summary.scores.tsv.gz")
    pm, = d.glob("predicted_meta/*.tsv.gz")
    f = pd.read_csv(sc, sep="\t", usecols=["label", "key", "precision", "recall", "f1_score", "support"])
    f = f[f.key.isin(["subclass", "class"]) & (f.support > 0)].drop_duplicates(["key", "label"])
    met = [dict(base, key=x.key, cell_type=x.label, support=int(x.support), precision=x.precision,
                recall=x.recall, f1=x.f1_score) for x in f.itertuples()]

    pdir = probs_dir(scheme, n, m, study, r, q)
    pr = pd.read_csv(pdir / "probs.tsv.gz", sep="\t")
    obs = pd.read_csv(pdir / f"{q}.obs.relabel.tsv", sep="\t", usecols=["cell_id"])
    assert len(pr) == len(obs), (pdir, len(pr), len(obs))
    raw = pd.DataFrame({"cell_id": obs.cell_id.values, "raw_label": pr.columns.values[pr.values.argmax(1)],
                        "maxp": pr.values.max(1)})
    p = pd.read_csv(pm, sep="\t", usecols=["cell_id", "subclass", "class", "predicted_subclass", "confidence"])
    assert p.cell_id.is_unique and raw.cell_id.is_unique, pm
    p = p.merge(raw, on="cell_id", how="left", validate="1:1")
    assert p.raw_label.notna().all() and np.allclose(p.confidence, p.maxp, atol=1e-6), f"probs/predicted_meta mismatch {pm}"
    cnt = p.groupby(["subclass", "raw_label"]).size().rename("n").reset_index()
    tot = p.groupby("subclass").size().rename("n_author")
    cnt = cnt.join(tot, on="subclass")
    conf = [dict(base, author_subclass=x.subclass, raw_label=x.raw_label, n=int(x.n), n_author=int(x.n_author),
                 share=x.n / x.n_author) for x in cnt.itertuples()]
    inputs = {str(sc): sha256(sc), str(pm): sha256(pm), str(pdir / "probs.tsv.gz"): sha256(pdir / "probs.tsv.gz")}
    return met, conf, inputs


def main():
    jobs = []
    for scheme in SCHEMES:
        for n in NS:
            for m in METHODS:
                for study, ns in STUDIES.items():
                    for r in REFS:
                        qs = sorted((root(scheme, n, r) / f"{m}/{study}/{r}").glob("*"))
                        assert len(qs) == ns, (scheme, n, m, study, r, len(qs))
                        jobs += [(scheme, n, m, study, r, d) for d in qs]
    print(len(jobs), "scored samples", flush=True)
    with ThreadPoolExecutor(16) as ex:
        res = list(ex.map(one, jobs))
    met = pd.DataFrame([x for a, _, _ in res for x in a])
    conf = pd.DataFrame([x for _, b, _ in res for x in b])
    inputs = {k: v for _, _, c in res for k, v in c.items()}

    met.to_csv(HERE / "per_sample_metrics.tsv.gz", sep="\t", index=False, float_format="%.6g")
    conf.to_csv(HERE / "per_sample_destinations.tsv.gz", sep="\t", index=False, float_format="%.6g")

    g = ["study", "key", "cell_type", "N", "method"]
    # per reference: mean over samples
    byref = met.groupby(g + ["reference", "scheme"])[["precision", "recall", "f1"]].mean().unstack("scheme")
    byref.columns = [f"{a}_{b}" for a, b in byref.columns]
    byref["n_samples"] = met[met.scheme == "baseline"].groupby(g + ["reference"]).size()
    # reference-averaged: mean over refs within sample, then over samples
    ps = met.groupby(g + ["scheme", "query"])[["precision", "recall", "f1"]].mean()
    rm = ps.groupby(g + ["scheme"]).mean().unstack("scheme")
    rm.columns = [f"{a}_{b}" for a, b in rm.columns]
    rm["n_samples"] = ps.xs("baseline", level="scheme").groupby(g).size()
    rm = rm.reset_index().assign(reference="mean_of_refs")
    out = pd.concat([byref.reset_index(), rm], ignore_index=True)
    for k in ["precision", "recall", "f1"]:
        out[f"d_{k}"] = out[f"{k}_it5n"] - out[f"{k}_baseline"]
    cols = g + ["reference", "n_samples"] + [f"{k}_{s}" for k in ["f1", "precision", "recall"] for s in SCHEMES] + ["d_f1", "d_precision", "d_recall"]
    out = out[cols].sort_values(g + ["reference"])
    out.to_csv(HERE / "metrics_base_vs_it5n.tsv", sep="\t", index=False, float_format="%.4f")
    big = out[out.d_f1.abs() >= 0.05].assign(direction=lambda d: np.where(d.d_f1 > 0, "up", "down"))
    big.to_csv(HERE / "f1_changes_ge005.tsv", sep="\t", index=False, float_format="%.4f")

    # destinations: mean share over samples (per reference, then reference-averaged within sample)
    full = conf.pivot_table(index=["scheme", "N", "method", "study", "reference", "query", "author_subclass"],
                            columns="raw_label", values="share", fill_value=0)
    full = full.stack().rename("share").reset_index()
    dg = ["study", "N", "method", "author_subclass", "raw_label"]
    d1 = full.groupby(dg + ["reference", "scheme"]).share.mean().unstack("scheme").reset_index()
    d2 = (full.groupby(dg + ["scheme", "query"]).share.mean().groupby(dg + ["scheme"]).mean()
          .unstack("scheme").reset_index().assign(reference="mean_of_refs"))
    dest = pd.concat([d1, d2], ignore_index=True).fillna(0)
    dest["d_share"] = dest["it5n"] - dest["baseline"]
    dest = dest[(dest.baseline > 0) | (dest.it5n > 0)].rename(columns={"baseline": "share_baseline", "it5n": "share_it5n"})
    dest.sort_values(dg[:-1] + ["reference", "d_share"]).to_csv(HERE / "destinations_base_vs_it5n.tsv", sep="\t",
                                                                index=False, float_format="%.4f")

    pd.set_option("display.width", 250)
    print(big[big.reference == "mean_of_refs"][g + ["f1_baseline", "f1_it5n", "d_f1", "d_precision", "d_recall"]]
          .to_string(index=False, float_format="%.2f"))

    outs = ["per_sample_metrics.tsv.gz", "per_sample_destinations.tsv.gz", "metrics_base_vs_it5n.tsv",
            "f1_changes_ge005.tsv", "destinations_base_vs_it5n.tsv"]
    pilot_man = PILOT / "manifest.json"
    manifest = {
        "generated": datetime.now(timezone.utc).isoformat(),
        "script": {str(Path(__file__).resolve()): sha256(Path(__file__).resolve()),
                   str(PILOT / "scripts/analyze.py"): sha256(PILOT / "scripts/analyze.py")},
        "data_version": {"census_version": "2024-07-01", "baseline_run": str(PAPER), "it5n_run": str(PILOT / "score/it5n"),
                         "baseline_predict_code": "annotation-benchmark 7f62bc6",
                         "pilot_manifest": str(pilot_man), "pilot_manifest_sha256": sha256(pilot_man)},
        "ingest_timestamps": {str(p): datetime.fromtimestamp(p.stat().st_mtime, timezone.utc).isoformat()
                              for p in [PAPER / f"score_split_allcutoffs/ref_{n}/score_trace.txt" for n in NS]
                              + [PILOT / "predict/.complete_it5n", PILOT / "score/.complete_it5n"] if p.exists()},
        "outputs": {str(HERE / o): sha256(HERE / o) for o in outs},
        "n_scored_samples": len(jobs),
        "scored_inputs": inputs,
    }
    (HERE / "manifest.json").write_text(json.dumps(manifest, indent=1))


if __name__ == "__main__":
    main()
