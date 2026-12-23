# Mouse marker audit

We audited the 100 mouse marker entries (subclass, class, family) of the pipeline marker table on branch subclassmerged-default (current_markers_table.tsv). Scope was audit only; we proposed no replacements. We used the mouse reference the pipeline built in run npc_rename_test (26 subclasses, up to 500 cells each, cells pooled) and query GSE214244.1 with its pipeline predictions (per-sample means over three samples). label_stats.py computed detection and mean log-normalised expression per label. evaluate.py flagged a gene when another label matched its target or exceeded half its detection.

We flagged 66 of 100 entries (42 of 53 subclass, 18 of 25 class, 6 of 22 family; flagged_markers.tsv, current_markers_scored.tsv). Eleven marker rows matched no pipeline label, yet their genes still became heatmap columns (marker_rows_without_label.tsv). GSE214244.1 showed no dentate gyrus signal, so its predicted hippocampal, Cajal-Retzius and progenitor cells could not test those markers.

marker_heatmap.py reproduced the pipeline heatmap (mean raw count, z-scored per gene; maximum difference 5e-5 from the run's MultiQC table). We loaded the scientific-figure-making skill before drawing. run.sh regenerates everything; manifest.json holds sha256 values.
