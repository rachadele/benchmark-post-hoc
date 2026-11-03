# mask-annotation-overlap

What to do with the cells the authors left unannotated in the seven mouse benchmarking studies? Most are cells the authors filtered out. We test whether the sc-annotation QC mask or a QC floor catches them without losing labeled cells. Whether the classifiers' probability cutoff catches them is in `/space/grp/rschwartz/rschwartz/unlabeled-cutoff-eval`, which uses this repo's unlabeled ratios.

![results flow](docs/results_flow.svg)

Blue boxes are inputs made elsewhere, green boxes are `main.nf` processes (one script each in `bin/`), and yellow boxes are result sets. Dotted arrows were made by hand or by another agent. The source is `docs/results_flow.mmd`; re-render it with `npx @mermaid-js/mermaid-cli -i docs/results_flow.mmd -o docs/results_flow.svg -b white`.

## Results

Results live in `results/<organism>/<analysis>/`, all built from raw Gemma counts (get_gemma_data mex), author labels and QC masks from `results/<organism>/qc_counts/` (QC_COUNTS). The analyses are `qc_counts/` (QC masks), `label_coverage/` (share of barcodes with labels), `qc_labeled_vs_unlabeled/` (quality of unlabeled cells), `unannotated/` (QC mask overlap), `threshold_sweep/`, `mad_sweep/` (MAD QC flags of unlabeled vs labeled cells), `mito_fix_delta/` (old vs new mito rule) and, for mouse only, `paper_counts/`. Each folder holds its tables, a `figures/` folder and a `manifest.json` (input sha256s, git commit, data version). Study sets are in `bin/studies.py`: the seven mouse benchmark studies, and the four human benchmark studies with unlabeled barcodes. `results/mus_musculus/README.md` has the inputs per analysis and the figure captions.

## Mitochondrial genes

Gemma uses bare symbols for chrM genes (COX1, ND4), so the old MT/mt/Mt prefix rule found none. We computed % mito from every chrM gene in the pipeline's `assets/mito_genes_{hs,mm}.tsv` present in a sample, matched by Ensembl ID. Most studies have the 13 protein-coding genes. GSE247339.1/.2 have only mt-Rnr1/2, so their % mito is rRNA-only (genes per study in each manifest). Within-study comparisons and the per-sample MAD sweep hold, whereas pooled % mito mixes gene sets.

## Run

`nextflow run main.nf --organism mus_musculus` or `--organism homo_sapiens` (add `-profile slurm` for SLURM). Commit `bin/` first, then commit `results/`. QC_COUNTS runs each study as a SLURM job in the scanpyenv container; its outputs in `results/<organism>/qc_counts/` are cached, so a study reruns only if they are missing. The paper numbers in `assets/` and `docs/mouse_study_qc_from_papers.md` are curated by hand (see `docs/paper_extraction_provenance.md`). The GSE199460.2 label fix lives in `/space/grp/rschwartz/rschwartz/gemma-curation-agents/runs/GemmaCuration-651_GSE199460`.

## Findings (mouse)

- Most unannotated cells are cells the authors filtered out. The papers' final counts match the labeled counts on disk: exactly for GSE181021.2, within 4% for GSE185454, within 7% for adult-only GSE124952, and within 2% for GSE199460.2 after the label fix (`results/mus_musculus/paper_counts/paper_vs_disk.tsv`). GSE214244.1 and GSE247339 can't be compared, because their papers pool samples across Gemma splits.
- The current QC mask (two-sided MAD, nmads 5) catches 3% to 14% of unannotated cells.
- A gene floor separates unannotated cells in four queries: 200 genes for GSE247339.1/.2, and about 750 for GSE181021.2 and GSE214244.1 (`results/mus_musculus/threshold_sweep/`). These match the papers' own minimums (200 and 800). In GSE124952, GSE185454 and GSE199460.2 the unannotated cells look like labeled cells in quality, and no floor separates them. A 200-gene floor is safe for every study.

