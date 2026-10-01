# mask-annotation-overlap

What to do with the cells the authors left unannotated in the seven mouse benchmarking studies? Most are cells the authors filtered out. We test whether the sc-annotation QC mask, a QC floor or the classifiers' probability cutoff catches them without losing labeled cells.

![results flow](docs/results_flow.svg)

Blue boxes are inputs made elsewhere, green boxes are `main.nf` processes (one script each in `bin/`), and yellow boxes are result sets. Dotted arrows were made by hand or by another agent. The source is `docs/results_flow.mmd`; re-render it with `npx @mermaid-js/mermaid-cli -i docs/results_flow.mmd -o docs/results_flow.svg -b white`.

## Results

- `results/gemma_qc/`: built from raw Gemma counts, author labels and QC masks (quality of unlabeled cells, QC mask overlap, threshold sweep, paper counts). See its README.
- `results/eval_cutoff/`: built from eval-pipeline runs that include the unlabeled cells (unknown rates, cutoff trade-offs). See its README.

Each analysis folder holds its tables, a `figures/` folder and a `manifest.json` (input sha256s, git commit, data version).

## Run

`nextflow run main.nf` (add `-profile slurm` for SLURM). Commit `bin/` first, then commit `results/`. `qc_counts/` comes from a separate SLURM job (`qc_counts/qc_counts_local.py`). The paper numbers in `assets/` and `docs/mouse_study_qc_from_papers.md` are curated by hand (see `docs/paper_extraction_provenance.md`). The GSE199460.2 label fix lives in `/space/grp/rschwartz/rschwartz/gemma-curation-agents/runs/GemmaCuration-651_GSE199460`.

## Findings

- Most unannotated cells are cells the authors filtered out. The papers' final counts match the labeled counts on disk: exactly for GSE181021.2, within 4% for GSE185454, within 7% for adult-only GSE124952, and within 2% for GSE199460.2 after the label fix (`gemma_qc/paper_counts/paper_vs_disk.tsv`). GSE214244.1 and GSE247339 can't be compared, because their papers pool samples across Gemma splits.
- The current QC mask (two-sided MAD, nmads 5) catches 3% to 14% of unannotated cells.
- A gene floor separates unannotated cells in four queries: 200 genes for GSE247339.1/.2, and about 750 for GSE181021.2 and GSE214244.1 (`gemma_qc/threshold_sweep/`). These match the papers' own minimums (200 and 800). In GSE124952, GSE185454 and GSE199460.2 the unannotated cells look like labeled cells in quality, and no floor separates them. A 200-gene floor is safe for every study.
- The classifier cutoff catches unannotated cells in every study, but costs labeled cells. Seurat keeps F1 best as the cutoff rises (`eval_cutoff/`).

