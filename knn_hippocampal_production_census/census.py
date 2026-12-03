#!/usr/bin/env python3
"""Census of hippocampal calls among predicted excitatory neurons in production
mouse sc-annotation-pipeline runs (read-only; stdlib only).

Inputs: the batch-advance run dirs under /home/amaximo/batch_advance (the only
production mouse launches found on disk). Per dataset and per sample, counts
predicted neurons (family glutamatergic + GABAergic), predicted excitatory
neurons (family glutamatergic neuron) and the fraction of those whose class is
"hippocampal neuron". Writes per_dataset.tsv, per_sample.tsv, manifest.json.
Usage: census.py [--out DIR RUN_DIR...] (defaults: this folder, the batch-advance runs).
"""
import sys as _sys, pathlib as _pl; _sys.path.insert(0, str(_pl.Path(__file__).resolve().parents[1] / "lib"))
from bph_paths import BATCH_ADVANCE  # noqa: E402  (config/paths.env)
import csv, hashlib, json, os, re, sys
from collections import defaultdict
from datetime import datetime, timezone

OUT = os.path.dirname(os.path.abspath(__file__))
RUNS = [
    f"{BATCH_ADVANCE}/sc_pipeline_canary/run_mm_20261019T212718Z",
    f"{BATCH_ADVANCE}/sc_pipeline/run_mm_20261020T175829Z",
]
HIPPO_CLASS = "hippocampal neuron"
EXC_FAMILY = "glutamatergic neuron"
NEURON_FAMILIES = {"glutamatergic neuron", "GABAergic interneuron"}
FLAG = 0.20
HIPPO_TISSUE = re.compile(r"hippocamp|ammon|dentate|CA1|CA3", re.I)


if len(sys.argv) > 2 and sys.argv[1] == "--out":
    OUT, RUNS = os.path.abspath(sys.argv[2]), sys.argv[3:]


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def read(path):
    with open(path) as f:
        return list(csv.DictReader(f, delimiter="\t"))


def run_info(run):
    nfout = open(os.path.join(run, "nextflow.out")).read()
    hist = open(os.path.join(run, ".nextflow", "history")).read().strip().splitlines()[-1]
    m = re.search(r"Version\s+: (\d+\.\d+\.\d+)", nfout)
    upload = "--upload_gemma false" not in hist
    params = dict(classifier="NA", subsample_ref="NA")
    # LOAD_CTA results: task logs carry "SUCCESS <study> Loaded cell type assignments [... Id=N Name=...]"
    cta = defaultdict(list)
    work = os.path.join(run, "work")
    for root, _, files in os.walk(work):
        if ".command.log" in files and os.path.exists(os.path.join(root, ".command.sh")):
            txt = open(os.path.join(root, ".command.log"), errors="replace").read()
            # classifier and reference size as run, from the task scripts (params files may have changed since)
            sh = open(os.path.join(root, ".command.sh"), errors="replace").read()
            for k, pat in (("classifier", r"--classifier (\w+)"), ("subsample_ref", r"--subsample (\d+)")):
                m2 = re.search(pat, sh)
                if m2:
                    params[k] = m2.group(1) if k == "classifier" else int(m2.group(1))
            for s, i, n in re.findall(r"SUCCESS\t(\S+)\tLoaded cell type assignments \[CellTypeAssignment Id=(\d+) Name=(\S+)", txt):
                cta[s].append(f"{n}:{i}")
    return (m.group(1) if m else "NA"), upload, cta, params


def main():
    ds_rows, s_rows, inputs = [], [], {}
    for run in RUNS:
        version, upload, cta, params = run_info(run)
        res = os.path.join(run, "results")
        studies = [l.strip() for l in open(os.path.join(run, "study_names.txt")) if l.strip()]
        for st in studies:
            pc = os.path.join(res, st, "predicted_celltypes")
            fam_p = os.path.join(pc, f"{st}_family_cell_type.tsv")
            cls_p = os.path.join(pc, f"{st}_class_cell_type.tsv")
            meta_p = os.path.join(res, "get", f"{st}_sample_meta.tsv")
            mask_p = os.path.join(res, st, "qc", f"{st}_mask.tsv")
            for p in (fam_p, cls_p, meta_p, mask_p):
                inputs[p] = sha(p)
            meta = {r["sample_id"]: r for r in read(meta_p)}
            tcol = next(c for c in ("tissue", "organism part", "BioSource") if c in next(iter(meta.values())))
            fam = {(r["sample_id"], r["cell_id"]): r["cell_type"] for r in read(fam_p)}
            cls = {(r["sample_id"], r["cell_id"]): r["cell_type"] for r in read(cls_p)}
            masked = {(r["sample_id"], r["cell_id"]) for r in read(mask_p) if r["value"].lower() == "true"}
            agg = defaultdict(lambda: [0, 0, 0, 0, 0])  # cells, neurons, exc, exc_hippo, exc_hippo_unmasked/exc_unmasked
            agg_u = defaultdict(lambda: [0, 0])
            for k, f in fam.items():
                a = agg[k[0]]
                a[0] += 1
                if f in NEURON_FAMILIES:
                    a[1] += 1
                if f == EXC_FAMILY:
                    a[2] += 1
                    h = cls.get(k) == HIPPO_CLASS
                    a[3] += h
                    if k not in masked:
                        agg_u[k[0]][0] += 1
                        agg_u[k[0]][1] += h
            tissues = sorted({meta[s][tcol] for s in meta})
            hippo_tissue = all(HIPPO_TISSUE.search(t) for t in tissues)
            tot = [0, 0, 0, 0]; totu = [0, 0]
            for s in sorted(agg):
                a, u = agg[s], agg_u[s]
                tot = [x + y for x, y in zip(tot, a[:4])]; totu = [x + y for x, y in zip(totu, u)]
                s_rows.append(dict(dataset=st, sample_id=s, sample_name=meta.get(s, {}).get("sample_name", "NA"),
                                   tissue=meta.get(s, {}).get(tcol, "NA"), n_cells=a[0], n_pred_neurons=a[1],
                                   n_pred_excitatory=a[2], n_exc_hippocampal=a[3],
                                   frac_exc_hippocampal=round(a[3] / a[2], 3) if a[2] else "NA",
                                   frac_exc_hippocampal_unmasked=round(u[1] / u[0], 3) if u[0] else "NA"))
            frac = tot[3] / tot[2] if tot[2] else float("nan")
            ds_rows.append(dict(dataset=st, run_dir=run, pipeline_version=version, classifier=params.get("classifier", "NA"),
                                subsample_ref=params.get("subsample_ref", "NA"),
                                per_subclass_subsampling="yes" if version >= "2.1.1" else "no",
                                tissue="; ".join(tissues), hippocampal_tissue="yes" if hippo_tissue else "no",
                                n_samples=len(agg), n_cells=tot[0], n_pred_neurons=tot[1], n_pred_excitatory=tot[2],
                                n_exc_hippocampal=tot[3], frac_exc_hippocampal=round(frac, 3),
                                frac_exc_hippocampal_unmasked=round(totu[1] / totu[0], 3) if totu[0] else "NA",
                                flag_nonhippo_gt20="yes" if (not hippo_tissue and frac > FLAG) else "no",
                                upload_gemma="yes" if upload else "no",
                                gemma_cta=",".join(sorted(cta.get(st, []))) or "none"))
    for name, rows in (("per_dataset.tsv", ds_rows), ("per_sample.tsv", s_rows)):
        with open(os.path.join(OUT, name), "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t")
            w.writeheader(); w.writerows(rows)
    json.dump(dict(script=os.path.abspath(__file__), script_sha256=sha(os.path.abspath(__file__)),
                   data_version="runs " + ", ".join(os.path.basename(r) for r in RUNS),
                   generated=datetime.now(timezone.utc).isoformat(), inputs=inputs,
                   definitions=dict(excitatory=f"family == '{EXC_FAMILY}'", hippocampal=f"class == '{HIPPO_CLASS}'",
                                    neurons=sorted(NEURON_FAMILIES), flag_threshold=FLAG)),
              open(os.path.join(OUT, "manifest.json"), "w"), indent=1)


if __name__ == "__main__":
    sys.exit(main())
