# F1 gain interval for merge candidates

We tested whether merging a same-family pair raised F1 for both members beyond sampling noise (deployed whole-cortex reference, scVI RF, 500 cells per type, cutoff 0). `f1_gain_ci.py` read only the cached count tables and `candidates.tsv` (human `../noise_floor_family/`, mouse `../../merge_rule_mouse/`).

Per-sample F1 followed the producers (samples with author cells of the group; mean per study, then across studies); means matched `candidates.tsv` within 5e-5. The paired difference vs A used samples with author A cells only. We drew 2000 resamples (seed 1): studies, then samples within studies (`lo_*`, `hi_*`), and, as a sensitivity check, samples within fixed studies (`*_samples`). A pair merged if `confusion_pass` held and both lower bounds were above 0.

Of six human pairs that passed confusion, two merged (Pericyte + VLMC, L6 CT + L6b); LAMP5 + SNCG also merged under sample resampling. In mouse, Microglia + Macrophage merged. Several members had data in one to three studies, so the study-level interval was coarse. Results: `f1_gain_ci.tsv`; hashes: `manifest.json`, `MANIFEST.sha256`.
