# Mouse subclass F1 after the L4 RSP-ACA reference rebuild

## Methods
`analyze.py` compared per-cell predictions of the old (annotation-benchmark-mm-probs-2026-10-28) and new (mus_musculus_l4rspaca_refs_20studies_cap100_2026-12-17) runs for the seven shared studies at cutoff 0, per sample, then study, then over studies. `rf_control.py` refit RF and kNN on four whole-cortex 500 references (old, new, old plus L4 cells, new minus L4 cells); `rf_seed_noise.py` repeated RF with ten seeds.

## Results
Query cells were identical. Unchanged references gave identical predictions. At whole cortex 500 only Macrophage, OPC, Pericyte and VLMC reference cells were redrawn (ref_overlap_by_subclass.tsv). No old-study cell was called L4 RSP-ACA. RF without L4 reproduced the decrease (0.81 to 0.78 over seeds; rf_seed_noise_summary.tsv), mainly through OPC. Seurat was not refit.
