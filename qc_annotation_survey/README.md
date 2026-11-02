# QC and annotation survey grid

## Methods

qc_annotation_survey.py parsed Tables S1 to S4 of sc-manuscript/supplement.md (Supplementary Note 1, checked against the paper PDFs in sc-manuscript/documents/survey_table_verification*.tsv; we added the Ma et al. 2022 dlPFC reference row on 2026-11-02) and wrote one row per study and item to survey_long.tsv. Values "yes", "no" and "not reported" passed through unchanged. Any other text was mapped to "yes" (it names a method or threshold the study used) unless it began with "no" or "not reported", and the original text stayed in the original_text column with mapping = "free text". The current tables held no free text (manifest.json). Row labels drop experiment names that repeat author and year and shorten three long ones.

## Results

The 20 studies made 16 distinct combinations of the ten choices (manifest.json). Every study used marker genes, seven each used a hierarchy or spatial data, and six removed ambient RNA (survey_long.tsv).

![](fig_qc_annotation_survey.png)

Figure. QC and annotation steps (columns) reported by each surveyed study (rows; blue yes, red no, grey not reported), with the number of studies using each step below.
