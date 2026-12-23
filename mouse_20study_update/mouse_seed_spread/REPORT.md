# Seed spread report

All five seed runs passed (`run_counts.tsv`).

| | old | new | seeds 1 to 5 | range |
|---|---|---|---|---|
| RF | 0.81 | 0.77 | 0.79, 0.82, 0.79, 0.81, 0.81 | 0.04 |
| kNN | 0.82 | 0.82 | 0.82, 0.83, 0.81, 0.82, 0.82 | 0.02 |
| Seurat | 0.88 | 0.84 | 0.87, 0.87, 0.88, 0.88, 0.89 | 0.02 |

Source: `old7_macro_f1_seed_spread.tsv`.

The RF decrease (0.04) equals the RF seed range, although the new value is 0.01 below the lowest seed. The Seurat decrease (0.04) is 2.5 times the Seurat seed range. Seurat OPC F1 was 0.62 in the new run vs. 0.84 to 0.90 across seeds (`old7_label_f1_seed_spread.tsv`). Redrawing can explain most of the RF decrease but does not explain the Seurat decrease. Five seeds cannot exclude a rare draw, and the test does not identify the cause for Seurat.
