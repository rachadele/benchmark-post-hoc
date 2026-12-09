# Ling-2024 mito and combined MAD exclusion (2026-12-08)

Rachel approved on 2026-12-08: drop Ling-2024 from the mito and combined MAD filters only; keep it in the classifier panels and the count, gene and residual MAD filters. Reason: Ling-2024's Gemma matrices hold none of the 13 chrM genes, so `d_mito` is NA for all 191 samples (`qc_mask_overlap/results/homo_sapiens/mad_sweep_full/manifest.json`, `samples_without_mito_genes`). `d_combined` is `max(d_umi, d_genes, d_mito, d_resid)` with pandas `skipna`, so for Ling it silently omitted mito (`qc_mask_overlap/bin/mad_sweep.py:127`, `confidence_qc/bin/cell_qc.py:80`). We therefore excluded Ling from combined explicitly. The rule is general: any study (or, in cell_qc, sample) with no finite `d_mito` is excluded from mito and combined. It is a no-op for every other human and mouse study (no other sample lacks chrM genes). Pre-edit copies: `logs/pre_ling_mito_edit_2026-12-08/`. Originals in `unlabeled-cells/{cutoff_eval,qc_mask_overlap,confidence_qc}` were not touched. `mad_sweep.py` was not rerun; its outputs keep Ling combined rows, and readers drop them.

| Script | Change |
|---|---|
| `qc_mask_overlap/bin/mad_optimal_k.py` | Skips a study x metric with no finite distance, and skips combined for a study with no finite `d_mito`; prints `SKIP ...` and records skips in `results/mad_optimal_k/manifest.json` (`skipped`). Fixed the IndexError in `youden_upper`. |
| `confidence_qc/bin/cell_qc.py` | `d_combined` = NA for a sample with no chrM genes. |
| `confidence_qc/bin/confidence_qc.py` | Logs study x metric with no finite rho (`SKIP`); Ling `d_mito`/`d_combined` rho is NA and drops from medians. Sibling predicted_meta file found by name, not by glob on /cosmos. |
| `confidence_qc/bin/sources.py` | `pred_files` no longer globs /cosmos: human unlabeled run from `cutoff_eval/bin/fastlist.py` (rebuild manifest); deployed runs and mouse unlabeled run (unchanged) from the inputs of the original `unlabeled-cells/confidence_qc/results/manifest.json`. Counts match the original (81 human unlabeled samples per method) plus 191 Ling. |
| `cutoff_eval/bin/fig_s4_v4.py` | Panel B: mito and combined curves, default points and combined mean AUC drop studies with no mito rows; counts, genes and residual keep all studies. |
| `note5_numbers.py` | MAD AUC means drop no-mito studies from mito and combined; adds per-metric study counts, the excluded-study list and the study count behind the combined optimum. |
| `make_comparison.py` | Caveat and change manifest describe the exclusion. |
| `qc_mask_overlap/bin/doublet_fractions.py` | No change: it summarizes Scrublet calls only, not mito or combined MAD. |
- 2026-12-09: reverted the cell_qc.py d_combined NA rule (Rachel). d_combined = max of available distances; Ling exclusion kept only in the MAD AUC panels (mad_optimal_k, fig_s4_v4). Pre-revert copy: confidence_qc/bin/cell_qc.py.pre_revert_2026-12-09.
