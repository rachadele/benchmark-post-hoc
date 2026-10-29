# QC and annotation survey grid

## Methods

qc_annotation_survey.py parsed Tables S1 to S4 of sc-manuscript/supplement.md (Supplementary Note 1, checked against the paper PDFs in sc-manuscript/documents/survey_table_verification*.tsv) and wrote one row per study and item to survey_long.tsv. Values "yes", "no" and "not reported" passed through unchanged. Any other text was mapped to "yes" (it names a method or threshold the study used) unless it began with "no" or "not reported", and the original text stayed in the original_text column with mapping = "free text". The current tables held no free text (manifest.json). Row labels drop experiment names that repeat author and year and shorten three long ones.

## Results

The 19 studies made 16 distinct combinations of the ten choices (manifest.json). Only marker genes were used by every study; ambient RNA removal, hierarchy and spatial data were used by six each.

![](fig_qc_annotation_survey.png)

Figure. QC and annotation steps (columns) reported by each surveyed study (rows; blue yes, red no, grey not reported), with the number of studies using each step below.
