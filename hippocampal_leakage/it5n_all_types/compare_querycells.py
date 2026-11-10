#!/usr/bin/env python3
"""100 vs 500 query cells per sample: per author cell type, classifier and N (100, 500), the median over samples of
per-sample subclass F1 (it5n minus baseline), and the RF/kNN/Seurat share of DG cells sent to L2/3-6 IT.

Per-sample values are means over the three references within sample (as it5n_vs_base_by_type.py); destination
shares are reference-averaged within sample, then the mean over samples (as destinations_base_vs_it5n.tsv), with
zero filled where a sample sent no DG cell to L2/3-6 IT. Reads per_sample_metrics{,_querycells}.tsv.gz and
per_sample_destinations{,_querycells}.tsv.gz. Writes compare_querycells.tsv, compare_querycells_dg_it.tsv and adds
both to manifest_querycells.json.

Run: PYTHONNOUSERSITE=1 /home/rschwartz/anaconda3/envs/scanpyenv/bin/python compare_querycells.py
"""
import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
RUNS = {"q100": "", "q500": "_querycells"}
NS = [100, 500]


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def f1_delta(sfx):
    ps = pd.read_csv(HERE / f"per_sample_metrics{sfx}.tsv.gz", sep="\t")
    ps = ps[(ps.key == "subclass") & ps.N.isin(NS)]
    s = ps.groupby(["scheme", "N", "method", "study", "query", "cell_type"]).f1.mean().unstack("scheme").dropna()
    s["d"] = s.it5n - s.baseline
    return s.groupby(["N", "method", "study", "cell_type"]).agg(median_base=("baseline", "median"),
                                                                median_it5n=("it5n", "median"),
                                                                median_diff=("d", "median"), n=("d", "size"))


def dg_it(sfx):
    c = pd.read_csv(HERE / f"per_sample_destinations{sfx}.tsv.gz", sep="\t")
    c = c[(c.author_subclass == "DG") & c.N.isin(NS)]
    full = c.pivot_table(index=["scheme", "N", "method", "reference", "query"], columns="raw_label", values="share",
                         fill_value=0)["L2/3-6 IT"].rename("share").reset_index()
    return full.groupby(["N", "method", "scheme", "query"]).share.mean().groupby(["N", "method", "scheme"]).mean().unstack("scheme")


def main():
    f = pd.concat({k: f1_delta(v) for k, v in RUNS.items()}, axis=1)
    f.columns = [f"{b}_{a}" for a, b in f.columns]
    f["change_in_median_diff"] = f.median_diff_q500 - f.median_diff_q100
    f = f.reset_index()
    f.to_csv(HERE / "compare_querycells.tsv", sep="\t", index=False, float_format="%.4f")
    d = pd.concat({k: dg_it(v) for k, v in RUNS.items()}, axis=1)
    d.columns = [f"dg_to_it_{b}_{a}" for a, b in d.columns]
    d = d.reset_index()
    d.to_csv(HERE / "compare_querycells_dg_it.tsv", sep="\t", index=False, float_format="%.4f")
    pd.set_option("display.width", 250)
    print(f.to_string(index=False, float_format="%.2f"))
    print(d.to_string(index=False, float_format="%.2f"))

    mf = HERE / "manifest_querycells.json"
    man = json.loads(mf.read_text())
    man["script"][str(Path(__file__).resolve())] = sha(Path(__file__).resolve())
    for p in ["compare_querycells.tsv", "compare_querycells_dg_it.tsv"]:
        man["outputs"][str(HERE / p)] = sha(HERE / p)
    man["compare_inputs_sha256"] = {str(HERE / f"{a}{v}.tsv.gz"): sha(HERE / f"{a}{v}.tsv.gz")
                                    for a in ["per_sample_metrics", "per_sample_destinations"] for v in RUNS.values()}
    man["compare_generated"] = datetime.now(timezone.utc).isoformat()
    mf.write_text(json.dumps(man, indent=1))


if __name__ == "__main__":
    main()
