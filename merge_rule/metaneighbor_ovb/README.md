# MetaNeighborUS one-vs-best

We reran MetaNeighborUS (MetaNeighbor 1.22.0) with `one_vs_best = TRUE, symmetric_output = FALSE` on harmonized subclass labels (`bin/run_metaneighbor.R --one_vs_best`, metaneighbor-analysis commit a7b9e3e). For each training type and test study, it scored the best against the second-best match; 0.5 means the two were indistinguishable. We used four inputs: human queries (17 studies, frac 0.7), human queries plus ten Census references (27 studies, new input, frac 0.7), mouse queries (6 studies, frac 1.0) and mouse queries plus three references (9 studies, frac 0.7). The gene-filter fractions reproduced the existing one-vs-all AUROCs exactly for mouse and within 0.013 for human; human `variableGenes` was not deterministic (1945 to 1948 genes).

`summarize_ovb.py` wrote `ovb_events.tsv` (one row per training study, type and test study), `ovb_pairs.tsv` (type A, partner B, family, study pairs, mean A-vs-B AUROC oriented so values below 0.5 favour B, rate at which B beat A) and `ovb_types.tsv` (mean AUROC against the runner-up, usual runner-up, query and reference study counts). Studies named `REF_` were references. Raw matrices stay in `metaneighbor-analysis/{human/main,mouse}/results/*_one_vs_best/output/`. Hashes are in `MANIFEST.sha256` and `manifest.json`.

## Reference labels mapped to our taxonomy (2026-12-11)

The with-reference inputs first took reference labels from a local census map that kept labels outside our taxonomy. We rebuilt both with `build_input.py --ref_label_map` (metaneighbor-analysis `bin/make_ref_label_map.py`): each reference cell's benchmark key (human `cell_type`, mouse `author_cell_type`) went through the pipeline rename table to `subclass_cell_type`, then to the benchmark short label. We dropped 416 human cells (SMART-seq "glutamatergic neuron") and 163 mouse cells (Meis2 150, L4 RSP-ACA 13); 500 human dlPFC ADARB2 KCNG1 cells moved from PAX6 to SNCG (`dropped_ref_cells.tsv` beside each input). Human was rebuilt in place (query cells identical); mouse went to the new `harmonized_cell_type_with_ref_mapped/` (query cells resampled, same counts per label). Mean AUROCs against the runner-up moved by at most 0.04, except mouse VLMC (0.94 vs Endothelial to 0.81 vs SMC).

## Types without deployed F1 (`f1_gaps.py`, `f1_gaps.tsv`)

F1 needs author cells of the type in the deployed (whole_cortex) counts. No row with author cells lacked an F1.

| Organism | Types without F1 | Why |
|---|---|---|
| human | B Cell, Macrophage, Myeloid | query authors used only Immune (37 cells) |
| human | Erythroid | query authors used only Vascular (175 cells) |
| mouse | L2/3-6 IT, L5 ET, CT, NP, L6b, SUB-ProS, CA2-IG-FC | authors used only Cortical glutamatergic, Hippocampal glutamatergic or Neuron (1397 cells) |
| mouse | VIP, SNCG, LAMP5, PVALB, SST | authors used only GABAergic or Neuron (414 cells) |
| mouse | SMC, VLMC | authors used only Vascular (445 cells) |

Mouse Pericyte F1 (0.50) rests on six author cells in one study.
