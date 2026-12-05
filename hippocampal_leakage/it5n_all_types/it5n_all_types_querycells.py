#!/usr/bin/env python3
"""it5n_all_types.py over the 500-query-cells rerun (it5n_query_cells_2026-11-10) instead of the 100-cell pilot.

Same per-sample metrics and destinations: this script imports it5n_all_types.one() unchanged and only points its
input paths at the rerun. N = 100 and 500 (the rerun has no N = 50). Writes *_querycells files next to the originals
and manifest_querycells.json; the 100-cell files are not touched.

Run: PYTHONNOUSERSITE=1 /home/rschwartz/anaconda3/envs/scanpyenv/bin/python it5n_all_types_querycells.py
"""
import sys as _sys, pathlib as _pl; _sys.path.insert(0, str(_pl.Path(__file__).resolve().parents[2] / "lib"))
from bph_paths import NF_RESULTS  # noqa: E402  (config/paths.env)
import json
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd

import it5n_all_types as base
from it5n_all_types import METHODS, REFS, SCHEMES, STUDIES, sha256

RUN = Path(f"{NF_RESULTS}/it5n_query_cells_2026-11-10")
HERE = Path(__file__).resolve().parent
NS = [100, 500]
SFX = "_querycells"


def probs_dir(scheme, n, m, study, r, q):
    return RUN / f"predict/{scheme}/ref_{n}/predictions/{m}/{study}/{r}/{q}"


def score_dir(scheme, n, m, study, r):
    return RUN / f"score/{scheme}/ref_{n}/cutoff_0/{m}/{study}/{r}"


base.probs_dir = probs_dir  # one() resolves probs_dir from its module globals


def main():
    jobs = []
    for scheme in SCHEMES:
        for n in NS:
            for m in METHODS:
                for study, ns in STUDIES.items():
                    for r in REFS:
                        qs = sorted(score_dir(scheme, n, m, study, r).glob("*"))
                        assert len(qs) == ns, (scheme, n, m, study, r, len(qs))
                        jobs += [(scheme, n, m, study, r, d) for d in qs]
    print(len(jobs), "scored samples", flush=True)
    with ThreadPoolExecutor(16) as ex:
        res = list(ex.map(base.one, jobs))
    met = pd.DataFrame([x for a, _, _ in res for x in a])
    conf = pd.DataFrame([x for _, b, _ in res for x in b])
    inputs = {k: v for _, _, c in res for k, v in c.items()}
    outs = {"met": HERE / f"per_sample_metrics{SFX}.tsv.gz", "conf": HERE / f"per_sample_destinations{SFX}.tsv.gz",
            "tab": HERE / f"metrics_base_vs_it5n{SFX}.tsv"}
    met.to_csv(outs["met"], sep="\t", index=False, float_format="%.6g")
    conf.to_csv(outs["conf"], sep="\t", index=False, float_format="%.6g")

    # reference-averaged table, as it5n_all_types.py (mean over refs within sample, then over samples)
    g = ["study", "key", "cell_type", "N", "method"]
    ps = met.groupby(g + ["scheme", "query"])[["precision", "recall", "f1"]].mean()
    rm = ps.groupby(g + ["scheme"]).mean().unstack("scheme")
    rm.columns = [f"{a}_{b}" for a, b in rm.columns]
    rm["n_samples"] = ps.xs("baseline", level="scheme").groupby(g).size()
    rm = rm.reset_index().assign(reference="mean_of_refs")
    for k in ["precision", "recall", "f1"]:
        rm[f"d_{k}"] = rm[f"{k}_it5n"] - rm[f"{k}_baseline"]
    cols = g + ["reference", "n_samples"] + [f"{k}_{s}" for k in ["f1", "precision", "recall"] for s in SCHEMES] + ["d_f1", "d_precision", "d_recall"]
    rm[cols].sort_values(g).to_csv(outs["tab"], sep="\t", index=False, float_format="%.4f")

    man = {
        "generated": datetime.now(timezone.utc).isoformat(),
        "script": {str(Path(__file__).resolve()): sha256(Path(__file__).resolve()),
                   str(HERE / "it5n_all_types.py"): sha256(HERE / "it5n_all_types.py")},
        "data_version": {"census_version": "2024-07-01", "run": str(RUN), "subsample_query": 500,
                         "run_manifest": str(RUN / "manifest.json"), "run_manifest_sha256": sha256(RUN / "manifest.json"),
                         "predict_code": "annotation-benchmark c7422c6 (bin scripts, unmodified)"},
        "ingest_timestamps": {str(p): datetime.fromtimestamp(p.stat().st_mtime, timezone.utc).isoformat()
                              for p in [RUN / "predict/.complete", RUN / "score/.complete"]},
        "outputs": {str(p): sha256(p) for p in outs.values()},
        "n_scored_samples": len(jobs),
        "scored_inputs": inputs,
    }
    (HERE / f"manifest{SFX}.json").write_text(json.dumps(man, indent=1))
    print("DONE")


if __name__ == "__main__":
    main()
