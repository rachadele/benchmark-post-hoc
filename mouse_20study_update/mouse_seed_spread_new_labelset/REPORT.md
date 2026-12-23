# Report: new label-set seed spread (2026-12-19)

All 15 Nextflow runs passed. Seed 5's reference build hit a transient missing-output error and passed on `-resume`.

Old-7 macro F1 (RF/kNN/Seurat): old 0.81/0.82/0.88; new (2026-12-17) 0.77/0.82/0.84; seeds 1 to 5: RF 0.78, 0.82, 0.80, 0.80, 0.79; kNN 0.82, 0.82, 0.81, 0.81, 0.82; Seurat 0.88, 0.89, 0.89, 0.87, 0.88.

With L4 RSP-ACA, Seurat stayed at 0.87 to 0.89, so the label set does not explain the 0.04 decrease. The 0.84 lies 0.03 below the lowest seed. The RF value of 0.77 also lies below its range (0.78 to 0.82). Seurat OPC F1 was 0.86 to 0.92 over the seeds (new 0.62), so the OPC decrease did not recur. Pericyte (one study) varied from 0.27 to 0.60, which covers the new 0.27.

The 2026-12-17 reference came from the older subsampler (7f62bc6). Five seeds cannot tell an unusual draw from that code change.
