#!/usr/bin/env python
"""Summarise sc-annotation-pipeline compute cost per run from Nextflow traces.

Reads runs/<study>/<rf|knn|seurat>/<study|sample>/ref_<n>[_capped]/trace.txt for
every run whose all_done file starts with "exit 0". ref_<n> = --subsample_ref n.
ref_100_capped = the first per-sample ref_100 runs, made with executor.queueSize=2
(compute.config), kept for comparison; their wall time is inflated by the cap. Writes, in this folder:
  compute_summary.tsv   one row per run (totals and classification-only cost)
  compute_by_stage.tsv  one row per run x stage
  manifest_compute.json input sha256, run list, missing runs, timestamp

CPU hours per task = realtime (h) x %cpu / 100. CACHED tasks are excluded (their
cost belongs to an earlier launch) and counted in n_cached so a run that reused
work is visible. FAILED/ABORTED attempts are kept in the totals (they used the
cluster) and counted in n_failed. Wall time = first submit to last
(submit + duration) over non-cached tasks.

Cells per run = rows of the QC mask TSV(s) in out/<study>/qc (one row per input
barcode); samples = number of MEX sample dirs in the input study path.

Rerun: python compute_summary.py   (scanpyenv or any env with pandas)
"""
import sys as _sys, pathlib as _pl; _sys.path.insert(0, str(_pl.Path(__file__).resolve().parents[1] / "lib"))
from bph_paths import WORKSPACE  # noqa: E402  (config/paths.env)
import glob, hashlib, json, os, re, datetime
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
RUNS = os.path.join(HERE, "runs")
STUDIES = {"GSE124952": "mouse", "GSE185454": "mouse", "GSE214244.1": "mouse",
           "GSE247339.1": "mouse", "GSE211870": "human", "GSE144136": "human",
           "PTSDBrainomics": "human"}
CLASSIFIERS = ["rf", "knn", "seurat"]
MODES = ["study", "sample"]
# expected run dirs per mode: (dir, ref_n, queue_capped)
REFDIRS = {"study": [("ref_50", 50, False), ("ref_100", 100, False), ("ref_500", 500, False)],
           "sample": [("ref_50", 50, False), ("ref_100", 100, False), ("ref_500", 500, False),
                      ("ref_100_capped", 100, True)]}

# Process -> stage. Reference setup is built inside every run (nothing is shared
# across runs: no CACHED reference tasks in any finished run), so it is reported
# as its own stage and "classification-only" = the classification stage alone.
STAGE = {
    "SETUP_SCVI": "reference", "GET_CENSUS_ADATA": "reference",
    "REF_PROCESS_SEURAT": "reference",
    "PROCESS_QUERY_SAMPLE": "query", "PROCESS_QUERY_COMBINED": "query",
    "CLASSIFY_SCVI": "classification", "QUERY_PROCESS_SEURAT": "classification",
    "CLASSIFY_SEURAT": "classification", "PREDICT_SEURAT": "classification",
    "COMBINE_CTA": "classification",
    "GET_META": "qc_report", "PROCESS_QC": "qc_report", "COMBINE_QC": "qc_report",
    "COMBINE_CLC": "qc_report", "COMBINE_MASK": "qc_report",
    "RUN_MULTIQC": "qc_report",
}
STAGES = ["reference", "query", "classification", "qc_report"]
MEM = {"B": 1, "KB": 2**10, "MB": 2**20, "GB": 2**30, "TB": 2**40}
TUNIT = {"ms": 1e-3, "s": 1, "m": 60, "h": 3600, "d": 86400}


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def secs(s):
    if s in ("-", "", None) or pd.isna(s):
        return 0.0
    return sum(float(v) * TUNIT[u] for v, u in re.findall(r"([\d.]+)(ms|s|m|h|d)", s))


def gb(s):
    if s in ("-", "", None) or pd.isna(s):
        return float("nan")
    if " " not in s:
        return float(s) / 2**30
    v, u = s.split()
    return float(v) * MEM[u] / 2**30


def pct(s):
    return float("nan") if s in ("-", "") or pd.isna(s) else float(s.rstrip("%"))


def input_dir(study):
    org = STUDIES[study]
    base = (f"{WORKSPACE}/get_gemma_data.nf/"
            + ("study_names_mouse.txt_author_true_process_samples_true" if org == "mouse"
               else "all_homo_sapiens_samples"))
    return os.path.join(base, "mex", study)


def count_cells(rdir, study):
    files = glob.glob(os.path.join(rdir, "out", study, "qc", "*_mask.tsv"))
    n = 0
    for f in files:
        with open(f) as fh:
            n += sum(1 for _ in fh) - 1
    return n, files


def main():
    rows, stage_rows, missing, inputs = [], [], [], {}
    for study in STUDIES:
        n_samples = len([d for d in os.listdir(input_dir(study))
                         if os.path.isdir(os.path.join(input_dir(study), d))])
        for clf in CLASSIFIERS:
            for mode, (rd, nref, capped) in [(m, r) for m in MODES for r in REFDIRS[m]]:
                rdir = os.path.join(RUNS, study, clf, mode, rd)
                done = os.path.join(rdir, "all_done")
                status = open(done).read().strip() if os.path.exists(done) else "not finished"
                if not status.startswith("exit 0"):
                    missing.append({"study": study, "classifier": clf, "mode": mode,
                                    "run_dir": rd, "status": status})
                    continue
                cf = os.path.join(rdir, "pipeline_commit")
                commit = (open(cf).read().strip() if os.path.exists(cf)
                          else ("d985985" if study == "GSE214244.1" else "465552e"))
                key = {"study": study, "classifier": clf, "mode": mode, "ref_n": nref,
                       "queue_capped": capped, "run_dir": rd}
                tpath = os.path.join(rdir, "trace.txt")
                inputs[tpath] = sha256(tpath)
                t = pd.read_csv(tpath, sep="\t", dtype=str)
                t["process"] = t["name"].str.split(" ").str[0].str.split(":").str[-1]
                unk = set(t["process"]) - set(STAGE)
                if unk:
                    raise SystemExit(f"unmapped processes in {tpath}: {unk}")
                n_cached = int((t["status"] == "CACHED").sum())
                n_failed = int(t["status"].isin(["FAILED", "ABORTED"]).sum())
                t = t[t["status"] != "CACHED"].copy()
                t["stage"] = t["process"].map(STAGE)
                t["real_h"] = t["realtime"].map(secs) / 3600
                t["cpu_h"] = t["real_h"] * t["%cpu"].map(pct).fillna(0) / 100
                t["rss_gb"] = t["peak_rss"].map(gb)
                sub = pd.to_datetime(t["submit"])
                end = sub + pd.to_timedelta(t["duration"].map(secs), unit="s")
                cells, mfiles = count_cells(rdir, study)
                for f in mfiles:
                    inputs[f] = sha256(f)
                big = t.loc[t["rss_gb"].idxmax()]
                st = t.groupby("stage").agg(cpu_h=("cpu_h", "sum"),
                                            real_h=("real_h", "sum"),
                                            peak_rss_gb=("rss_gb", "max"),
                                            n_tasks=("cpu_h", "size"))
                st = st.reindex(STAGES)
                st["n_tasks"] = st["n_tasks"].fillna(0).astype(int)
                st[["cpu_h", "real_h"]] = st[["cpu_h", "real_h"]].fillna(0)
                for s, r in st.iterrows():
                    stage_rows.append({**key, "stage": s, **r.to_dict()})
                rows.append({
                    **key, "organism": STUDIES[study], "pipeline_commit": commit,
                    "n_cells": cells, "n_samples": n_samples,
                    "cpu_h": t["cpu_h"].sum(),
                    "cpu_h_classification": st.loc["classification", "cpu_h"],
                    "cpu_h_reference": st.loc["reference", "cpu_h"],
                    "task_real_h": t["real_h"].sum(),
                    "wall_h": (end.max() - sub.min()).total_seconds() / 3600,
                    "peak_rss_gb": big["rss_gb"], "peak_rss_process": big["process"],
                    "peak_rss_gb_classification": st.loc["classification", "peak_rss_gb"],
                    "n_tasks": len(t), "n_cached": n_cached, "n_failed": n_failed,
                    "all_done": status,
                })
    summ = pd.DataFrame(rows)
    summ.to_csv(os.path.join(HERE, "compute_summary.tsv"), sep="\t", index=False,
                float_format="%.5g")
    pd.DataFrame(stage_rows).to_csv(os.path.join(HERE, "compute_by_stage.tsv"),
                                    sep="\t", index=False, float_format="%.5g")
    man = {"inputs": inputs,
           "data_version": "sc-annotation-pipeline v2.2.0 frozen worktree "
                           "(465552e for the first 36 ref_100 runs, d985985 for the rest; see "
                           "pipeline_commit column); census 2024-07-01, subsample_ref 50/100/500, "
                           "cutoff 0, seed 42",
           "runs_used": len(summ), "missing_runs": missing,
           "outputs": {f: sha256(os.path.join(HERE, f))
                       for f in ["compute_summary.tsv", "compute_by_stage.tsv"]},
           "run_at": datetime.datetime.now(datetime.timezone.utc).isoformat()}
    with open(os.path.join(HERE, "manifest_compute.json"), "w") as f:
        json.dump(man, f, indent=1)
    print(f"{len(summ)} runs summarised; missing: "
          + ", ".join(f"{m['study']}/{m['classifier']}/{m['mode']}/{m['run_dir']}" for m in missing))


if __name__ == "__main__":
    main()
