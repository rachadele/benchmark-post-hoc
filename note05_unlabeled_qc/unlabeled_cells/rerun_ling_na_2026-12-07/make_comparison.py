#!/usr/bin/env python
"""Write COMPARISON.md and manifest.json for the Ling-2024 NA rerun from note5_old_vs_new.tsv and the run outputs.

Run: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python -I make_comparison.py (after run_downstream.sh)
"""
import datetime, glob, hashlib, json, os, subprocess
import pandas as pd

N = os.path.dirname(os.path.abspath(__file__))
NF = "/cosmos/data/nextflow-eval-pipeline"
TAG = "ling_na_2026-12-07"
RES = f"{NF}/results/human_unlabeled_paper_studies_{TAG}/gap_false/ref_500"
PRED = f"{NF}/predictions/human_unlabeled_paper_studies_{TAG}/ref_500"
QDIR = f"{NF}/unlabeled_queries/human_ratio_native_{TAG}"
WT = "/space/grp/rschwartz/rschwartz/annotation-benchmark-fix-unlabeled-na"
OLD = "/space/grp/rschwartz/rschwartz/benchmark-post-hoc/note05_unlabeled_qc/unlabeled_cells"


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()


t = pd.read_csv(f"{N}/note5_old_vs_new.tsv", sep="\t", dtype=str)
ch = t[t.changed == "True"]
get = lambda item, col: t.loc[t.item == item, col].iloc[0]
fig = f"{N}/cutoff_eval/results/manuscript_figure/unlabeled_cutoff_v4_ling_na.png"
commit = subprocess.run(["git", "-C", WT, "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()

rows = "\n".join(f"| {r.item} | {r.text} | {r.value_old} | {r.value_new} | `{r.source_new}` |" for r in ch.itertuples())
same = ", ".join(t[t.changed != "True"].item)
md = f"""# Ling-2024 author-unlabeled cells: rerun and comparison

## Phase 1

The 10,485 Ling-2024 cells with the Gemma label "NA" carried cellclass, subclass and subtype "NA" in the authors' own
metadata (`/cosmos/data/downloaded-data/AD-meta/ling-2024/data/origianlData/BA46.jointMetadata.txt`, 1,228,450 rows,
every barcode matched one to one). Labeled cells agreed with the authors' cellclass in 100% of cells, so no label was lost
on import or by a join. The paper reports 1,217,965 nuclei (1,228,450 - 10,485), and its Methods describe discarding
doublet clusters after the scPred pass. Per donor (median over 191 donors), NA cells had fewer UMIs (3,391 vs 10,061),
fewer genes (1,958 vs 3,967) and more mitochondrial reads (4.5% vs 1.8%) than labeled cells.

## Phase 2

We fixed `scripts/build_unlabeled_queries.py` on branch fix-unlabeled-na (commit {commit[:7]}, worktree `{WT}`): CTA rows
with an empty or "NA" label count as unlabeled. Unlabeled barcodes of the other 4 human and 7 mouse studies were unchanged.
The rebuilt Ling-2024 queries (`{QDIR}`) held 10,485 unlabeled and 1,217,965 labeled cells; the benchmark queries gained
195 unlabeled cells. scVI probabilities of labeled cells matched the earlier run (maximum difference 8.6e-8). Predict, score
(cutoffs 0 and 0.25) and the cutoff rebuild wrote to `{PRED}` and `{RES}`; the rebuild reproduced cutoff 0.25 exactly.
Figure S4 / Note 5 producers ran on path-patched copies of the unlabeled-cells scripts in `{N}`.

## Values that change (old -> new)

| Quantity | Text | Old | New | Source (new) |
|---|---|---|---|---|
{rows}

Unchanged: {same}. Old sources are the same paths under `{OLD}`.

## NUM-005, NUM-006, NUM-007

NUM-005: human studies analysed {get('human studies in classifier AUC', 'value_old')} -> {get('human studies in classifier AUC', 'value_new')}, so ten -> eleven studies (12 deposit unlabeled cells; GSE180670 is not a query).
NUM-006: mean AUC over studies {get('classifier AUC, min of mean over studies', 'value_old')}-{get('classifier AUC, max of mean over studies', 'value_old')} -> {get('classifier AUC, min of mean over studies', 'value_new')}-{get('classifier AUC, max of mean over studies', 'value_new')}.
NUM-007: classifier optimum {get('median % unlabeled unknown at optimum (all rows)', 'value_new')}% / {get('median % labeled unknown at optimum (all rows)', 'value_new')}%; combined MAD (human) {get('human combined MAD optimum: median % unlabeled flagged', 'value_new')}% / {get('human combined MAD optimum: median % labeled flagged', 'value_new')}%.

## Caveats

Ling-2024's Gemma matrices contain no chrM genes, so it has no % mito value. By Rachel's decision of 2026-12-08 we left
Ling-2024 out of the mito and combined MAD filters (its combined distance would otherwise omit mito without notice) and kept
it in the classifier panels and the count, gene and residual MAD filters (`CHANGES_ling_mito.md`). The
Seurat whole_cortex reference cache was rewritten on 2026-11-06, after the original run. AUCs pool cells within a study
before the mean over studies, as in the producers. Scrublet doublet AUROC was not rerun.

Figure: `{fig}`. Manifest: `{N}/manifest.json`.
"""
open(f"{N}/COMPARISON.md", "w").write(md)

outs = [fig, f"{N}/note5_old_vs_new.tsv", f"{N}/COMPARISON.md"] + sorted(
    glob.glob(f"{N}/*/results/homo_sapiens/**/*.tsv*", recursive=True) + glob.glob(f"{N}/cutoff_eval/results/manuscript_figure/*")
    + glob.glob(f"{N}/qc_mask_overlap/results/mad_optimal_k/*") + glob.glob(f"{N}/confidence_qc/results/*.tsv"))
outs = [p for p in dict.fromkeys(outs) if os.path.isfile(p)]
json.dump({
    "timestamp": datetime.datetime.now().isoformat(timespec="seconds"),
    "data_version": {"queries": QDIR, "predict": PRED, "results": RES, "annotation_benchmark_branch": "fix-unlabeled-na",
                     "annotation_benchmark_commit": commit, "gemma_cta": "/space/grp/rschwartz/rschwartz/get_gemma_data.nf/all_homo_sapiens_samples/cell_type_assignments/Ling-2024.celltypes.tsv"},
    "change_manifest": {"prior_run": f"{NF}/results/human_unlabeled_paper_studies/gap_false/ref_500",
                        "changed": ["Ling-2024 queries rebuilt with 10,485 NA-label cells as author_unlabeled",
                                    "Ling-2024 predict + score rerun; other three studies linked from the prior run",
                                    "producers: Ling-2024 added to human study lists, NA rule in mad_sweep and qc_labeled_vs_unlabeled copies",
                                    "Ling-2024 excluded from mito and combined MAD summaries (CHANGES_ling_mito.md, 2026-12-08)",
                                    "predict code: annotation-benchmark main (path refactors since e2b1089, no logic change)"],
                        "n_values_changed": int(len(ch)), "n_values_checked": int(len(t))},
    "inputs_sha256": {p: sha(p) for p in [f"{QDIR}/manifest.json", f"{PRED}/params.yaml", f"{RES}/cutoff_0/rebuilt_cutoffs/manifest.json"] if os.path.exists(p)},
    "outputs_sha256": {p: sha(p) for p in outs},
}, open(f"{N}/manifest.json", "w"), indent=1)
print(f"COMPARISON.md: {len(ch)} changed of {len(t)}")
