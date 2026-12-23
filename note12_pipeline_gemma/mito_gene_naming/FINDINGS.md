# Mitochondrial gene naming in Gemma single-cell data

## Cause
NCBI Gene stores mitochondrial genes under a bare Symbol (4512 "COX1", 17708 "COX1") and keeps the nomenclature symbol ("MT-CO1", "mt-Co1") separately (gene_symbols/ncbi_esummary.json). Gemma imports the NCBI Symbol as officialSymbol, without MT-CO1 among the aliases (gene_symbols/gemma_gene_4512.json, build 2.0.1). Gemma MEX features.tsv and gemma_genes.tsv carry the same bare names for all 13 protein-coding genes in both species; only mouse mt-Rnr1/2 keep the prefix. get_gemma_data.nf/bin/process_query.py copies the symbol into var["feature_name"], which qc_utils.py:118 reads.

## Impact
We compared the name rule with an Ensembl-ID rule on eight query samples (mito_rule_comparison.tsv, check_mito_rule.py). The name rule matched 77 to 95 nuclear genes and no chrM gene. Median pct_counts_mito was 0.30 to 0.66% by name and 0.50 to 8.30% by ID. At nmads 20, mito_outlier changed for 0 to 121 cells per sample (GSE185454: 110 of 4,147; GSE199460.2: 121 of 5,166). Ling-2024 held no chrM genes. CellxGene census references use MT- symbols, so name rules, including the Seurat ^MT-|^mt- grep, work on references and fail on Gemma queries.

## Proposed fix
Flag mito genes by Ensembl ID against a shipped list of the 15 chrM genes per organism, with the name rule as fallback only when no Ensembl IDs exist. This touches qc_utils.py:118 and its copies (annotation-benchmark lib/utils.py:843, nextflow_eval_pipeline bin/utils.py:832, aim2 nf-annotation-grid bin/utils.py:813, plus downsampling-experiment, eval-references and two cell-type-heterogeneity repos), seurat_functions.R lines 457 and 467, and unlabeled-cells/qc_mask_overlap/bin/qc_labeled_vs_unlabeled.py:55.
