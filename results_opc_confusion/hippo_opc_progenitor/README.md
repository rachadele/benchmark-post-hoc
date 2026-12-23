# Mouse author OPCs called neural progenitor

## Aim

We tested whether author OPCs that the pipeline called neural progenitor (Neural stem cell) express progenitor markers, and whether the reference progenitors (Prog/IP, Motor Cortex Atlas) express OPC markers.

## Methods

Existing predictions and query expression came from the 20-study mouse run (manifest.json): scVI random forest, Aggregated reference, size 500, threshold 0. Counts per 10,000 (CP10k) and detection were averaged within sample, then study, then across studies. Reference nuclei were averaged within donor. Five samples without an assigned region were excluded. `sensitivity.tsv` covers three classifiers and two references.

## Results

OPCs made up most progenitor calls in only one hippocampal study, GSE247339.1 (45 of 66), and at most 8% in the others. Cortical studies had them too (`progenitor_calls_by_author_label.tsv`).

Hippocampal OPCs called progenitor retained OPC markers (mean Pdgfra 10.9 CP10k, against 11.8 in cortical OPCs called OPC). Author progenitors had almost none (0.03). Mean progenitor marker expression was higher than in cortical OPCs called OPC (1.5 against 0.4), mainly from Top2a and Dcx in few cells (`summary.tsv`). Within GSE247339.1 samples, called-progenitor OPCs had more progenitor and less Pdgfra signal than those called OPC (13 samples, unadjusted p = 0.02 and 0.01; `paired_within_sample.tsv`).

Reference Prog/IP nuclei did not express OPC markers (Pdgfra detected in 1%, against 94% of OPCs; `reference_summary.tsv`).

![Markers](hippo_opc_progenitor.png)

Mean expression of progenitor and OPC markers in (a) author OPCs, one dot per study, and (b) reference nuclei, one dot per donor with at least five cells. Boxes show median and quartiles. Called-progenitor OPCs retain OPC markers, which reference Prog/IP nuclei lack.

## Limitations

Only three hippocampal studies had such cells, two with seven or fewer. Counts were low, so detection is depth dependent.
