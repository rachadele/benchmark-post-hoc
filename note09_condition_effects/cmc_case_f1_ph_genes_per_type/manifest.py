"""Write manifest.json: sha256 and modification times of inputs and outputs."""
import hashlib, json, datetime as dt
from pathlib import Path
HERE = Path(__file__).resolve().parent; ROOT = Path("/space/grp/rschwartz/rschwartz")
def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()
ts = lambda p: dt.datetime.fromtimestamp(p.stat().st_mtime).astimezone().isoformat(timespec="seconds")
ins = [ROOT/"psychENCODE-reanalysis/results/author_submitted_true/class/experiment_pseudobulks/gemma/CMC/CMC_aggregated_gemma.tsv.gz",
       ROOT/"unfiltered-nuclei-celltype-loss/data/axes/axis_weights_pooled.tsv",
       ROOT/"benchmark-post-hoc/note09_condition_effects/cmc_case_f1_ph/per_sample_model_input.tsv", ROOT/"benchmark-post-hoc/note09_condition_effects/cmc_case_f1_ph/ph_tests.tsv",
       ROOT/"benchmark-post-hoc/note09_condition_effects/cmc_case_f1_ph/linear_models_ph.tsv", ROOT/"benchmark-post-hoc/note09_condition_effects/cmc_case_f1/gap_decomposition.tsv", ROOT/"benchmark-post-hoc/note09_condition_effects/cmc_case_f1/per_sample_celltype_metrics.tsv", ROOT/"benchmark-post-hoc/note09_condition_effects/cmc_case_f1_ph_genes/linear_models_signature.tsv", ROOT/"benchmark-post-hoc/note09_condition_effects/cmc_case_f1_ph_genes/signature_tests.tsv",
       ROOT/"annotation-benchmark/meta/relabel_homo_sapiens/CMC_relabel.tsv", ROOT/"annotation-benchmark/meta/census_map/subclass_hierarchy_human.tsv"]
outs = ["analysis_units.tsv", "glia_reconciliation.tsv", "composition_checks.tsv", "units.py", "gene_sets.tsv", "signature_tests_per_type.tsv", "linear_models_per_type.tsv", "per_type_gap_targets.tsv", "per_type_f1_gap_models.tsv", "report_numbers.json", "per_sample_signature_per_type.tsv",
        "cmc_case_f1_ph_genes_per_type.png", "analyze.py", "fig.py", "manifest.py", "run.sh", "README.md", ".gitignore"]
outs += ["previous/"+q.name for q in sorted((HERE/"previous").iterdir())]
man = dict(created=dt.datetime.now().astimezone().isoformat(timespec="seconds"),
           data_version="Gemma CMC author-label pseudobulk (Gemma 1.32.6-SNAPSHOT, exported 2026-01-11); axis weights v2 (2026-10-22); F1 tables from cmc_case_f1_ph (relabel-author-markers-2026-11-20 deployed setting; condition_effects_all_configs means)",
           python="/home/rschwartz/anaconda3/envs/scanpyenv/bin/python -I",
           inputs={str(p): dict(sha256=sha(p), modified=ts(p)) for p in ins},
           outputs={n: dict(sha256=sha(HERE/n), modified=ts(HERE/n)) for n in outs if (HERE/n).exists()})
json.dump(man, open(HERE/"manifest.json", "w"), indent=1)
