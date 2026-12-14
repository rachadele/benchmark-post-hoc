# Leukocyte markers

We chose marker genes for the pipeline label leukocyte (CL:0000738), which pools B cell, T cell, macrophage and myeloid cell and must separate from microglia. Following the October marker check (branch fix-markers, marker_check/scripts/marker_eval.py), `leukocyte_markers.py` computed per sample the fraction of nuclei with any count in author leukocytes (CMC Immune; Mathys-2023 T cells and CAMs; GSE174332 T_Cell), author microglia, and every other author type (>=10 nuclei per group), then averaged over samples per study and over the three studies (593 Gemma h5ads, all deposited cells).

Leukocytes split into T cells and macrophages with no shared specific gene. PTPRC was detected in 0.76 of leukocytes but 0.66 of microglia. SKAP1 (0.43 in leukocytes, 0.00 microglia, 0.14 max other) and ITK (0.24, 0.00, 0.05) marked T cells; CD163 (0.31, 0.16, 0.02) and MRC1 (0.26, 0.17, 0.06) marked CAMs and CMC Immune. We recommended SKAP1, ITK, CD163 and MRC1 (`candidates_by_study.tsv`; genome scan in `genome_scan_top.tsv`; sha256 in `manifest.json`).

## PsychENCODE check (MultiomeBrain)

`psychencode_check.py` tested the four genes on MultiomeBrain with pipeline leukocyte-merge labels (672 leukocytes; per sample, labels with >=10 nuclei, then mean over samples; `MultiomeBrain_summary.tsv`). SKAP1, ITK and CD163 were higher in leukocytes than in microglia and every other label, by detection and log-normalised mean. MRC1 failed: microglia exceeded leukocytes (detection 0.25 vs 0.21; mean 0.62 vs 0.61). `marker_heatmap.py` drew the MultiQC-style heatmap (`marker_heatmap_MultiomeBrain.png`).
