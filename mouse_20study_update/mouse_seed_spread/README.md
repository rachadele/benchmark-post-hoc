# Mouse old-7 subclass F1: spread from redrawing reference cells

## Aim
We tested whether the decrease in deployed subclass macro F1 after the L4 RSP-ACA reference rebuild lies within the spread from redrawing reference cells.

## Methods
`run_seed_chain.sh` built the old label-set reference (census map a40d84a7, annotation-benchmark c7422c6, no L4 RSP-ACA) with seeds 1 to 5 using annotation-benchmark 4918778, then ran predict (seed 42, identical query cells) and score (cutoff 0) on the seven old studies. `summarize_seed_spread.py` read the score tables per sample, then study, then over studies.

## Results
Seed ranges were 0.79 to 0.82 (RF), 0.81 to 0.83 (kNN) and 0.87 to 0.89 (Seurat) (`old7_macro_f1_seed_spread.tsv`). Old values lay inside all three ranges. The new RF and Seurat values lay below them. OPC and Pericyte F1 are in `old7_label_f1_seed_spread.tsv`; checks are in `ref_draw_check.tsv` and `query_identity_check.tsv`.
