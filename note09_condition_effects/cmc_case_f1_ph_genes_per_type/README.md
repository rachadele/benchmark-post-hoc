# Per-cell-type pH and agonal signatures and the CMC case F1 gap

## Aim

The first per-type run dropped ten sparse author types, including microglia and PAX6 (`previous/`). We repeated it with every type in an analysis unit and tested whether the glial agonal link of `../cmc_case_f1_ph_genes` survives.

## Methods

`units.py` defined units from pseudobulk counts and the `annotation-benchmark/meta` hierarchy (`CMC_relabel.tsv`, `subclass_hierarchy_human.tsv`) before any signature or F1 value was computed. Types with ≥ 20 cases and ≥ 20 controls at ≥ 100,000 counts stayed alone (17). Sparse types were pooled with other sparse types at the lowest level of the hierarchy that met the threshold. This gave "sparse GABAergic" (Chandelier, Pax6, Sst Chodl) and "sparse non-neuron" (microglia, Immune, Endo, PC, SMC, VLMC; median microglia count proportion 0.28). L5 ET had no sparse peer and joined its full class with L5/6 NP, L6 CT and L6b, overlapping three standalone units (`analysis_units.tsv`).

Signatures and OLS (HC3) models matched the first run. Per-unit F1 was the support-weighted F1 of the unit's labels (`per_type_gap_targets.tsv`); 8 of 60 unit × classifier pairs with fewer than five samples at F1 < 1 were skipped. P-values were adjusted (Benjamini-Hochberg) across units within signature × outcome × classifier × model. We ran 648 tests.

For the glia reconciliation we rebuilt the prior glial composite (astrocytes, oligodendrocytes, OPCs, microglia), dropped each member in turn and added neuron proportion (from evaluated cells; count proportion as a check) to the models (400 tests, `glia_reconciliation.tsv`).

## Results

No unit signature differed between groups (smallest adjusted p = 0.80) or tracked recorded pH after adjustment (`signature_tests_per_type.tsv`). Unit signatures removed a median 0% of the macro F1 gap (Figure B). The only adjusted hit was again the L4 IT pH signature for scVI kNN (adjusted p = 0.04). The merged deep non-IT pH signature predicted lower deep non-IT F1 for all three classifiers (raw p ≤ 0.02) but did not survive adjustment (≥ 0.08). The earlier VIP hit became adjusted p = 0.11 in the larger family.

The composite reproduced the prior result (scVI RF p = 0.002, kNN p = 0.003). Neuron proportion did not differ between groups and adjusting for it left the link intact (p < 0.001; `composition_checks.tsv`). No single glial unit carried it. Dropping microglia weakened it most (RF p = 0.03, kNN p = 0.06), then astrocytes. Astrocytes alone predicted RF F1; microglia alone (15 samples) and the sparse non-neuron unit did not (Figure C). The link likely depends on microglial and astrocytic genes summed together rather than on composition.

## Figure

`cmc_case_f1_ph_genes_per_type.png`. (A) Spearman ρ between unit signatures and recorded pH; dashed, all-cell values; *, raw p < 0.05; †, merged unit. (B) Percentage of the case macro F1 gap removed by the unit signature (88-sample set); filled, pH; open, agonal. (C) −log10 p of the agonal term on scVI RF and kNN macro F1 for glial composites and units; dotted, p = 0.05; ‡, below the count threshold.

## Files

`run.sh` regenerates all outputs and `manifest.json`. Donor values (`per_sample_signature_per_type.tsv`) are git-ignored.
