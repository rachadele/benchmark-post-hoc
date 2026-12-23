# Mouse old-7 subclass F1: seed spread with the L4 RSP-ACA label set

## Aim
We tested whether the new label set (with L4 RSP-ACA) lowers deployed subclass macro F1 on the seven old studies.

## Methods
`run_seed_chain.sh` (copied from mouse_seed_spread, with only the meta, run tags and date changed) built the new label-set reference (meta_e18b729, census map cf9d7ebf) with seeds 1 to 5 using annotation-benchmark 4918778. It then ran predict (seed 42) and score (cutoff 0). `summarize_seed_spread.py` (same copy, new paths) averaged F1 per sample, then per study, then over the seven studies.

## Results
Seed ranges were 0.78 to 0.82 (RF), 0.81 to 0.82 (kNN) and 0.87 to 0.89 (Seurat) (`old7_macro_f1_seed_spread.tsv`). Per-label F1 is in `old7_label_f1_seed_spread.tsv`. Query cells and truth were identical to the 2026-12-17 run in 68 of 68 samples.
