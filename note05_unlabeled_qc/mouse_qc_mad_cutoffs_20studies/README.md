# Mouse QC MAD cutoffs on 20 studies (2026-12-22)

We recomputed the mouse cutoffs with the rule of `sc-manuscript/documents/qc_audit/data_driven_thresholds/`. MADs were computed per sample from the raw Gemma MEX, over all cells with counts. The benchmark query h5ad files hold labeled cells only and were not used. For each metric, the cutoff was the smallest k flagging at most 1% of labeled cells (per sample, median within study, median over studies), rounded to 0.5. No cells were pooled.

`logs/run_all.sh` wrote `qc_counts/` and `mad_sweep_full/`; `data_driven_thresholds.py` wrote `results/`; `make_figure.py` drew `data_driven_thresholds.png` (`caption.md`). The seven earlier studies reproduced their published distances and cutoffs exactly. In GSE247339.2, 369 cells labeled "Unknown" counted as labeled, as before. Hashes, data versions and timestamps are in `manifest.json`.
