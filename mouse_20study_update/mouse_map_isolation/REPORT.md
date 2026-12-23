# Census map isolation, 7 old mouse studies

We rescored the stored predictions (annotation-benchmark-mm-probs-2026-10-28/predict/ref_500; the /predictions/ path holds no probabilities) with `scripts/make_split_predict_dir.py` and `score/main.nf` at cutoff 0, gap false.

Run A (map 7f62bc6) passed. Run B (map e18b729) failed: make_split stopped because the Ependymal relabel (Vascular to Non-neuron) changes subclass truth in GSE247339.1, which its check forbids (laneB_make_split_failure.log). Scoring B needs a code change, so we did not score it.

Subclass macro F1 (RF/kNN/Seurat, per sample, then study mean, study_mean_macro_f1_wide.tsv): A 0.82/0.84/0.89; stored 0.81/0.82/0.88, which we reproduced exactly. Subclass F1 decreased by 0.01 to 0.02 with the family split, mostly in GSE124952 and GSE185454.

Open: should make_split allow the Ependymal change?
