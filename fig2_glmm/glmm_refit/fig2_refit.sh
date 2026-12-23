#!/usr/bin/env bash
# Redraw Figure 2 (print composite) from the refits H2 (human) and M1 (mouse) with the published producer.
# 1. Check: the unpatched producer copy (bin_published/plot_combined_figures.R, evaluation_summary.nf f35e5ed3)
#    on the published model tables reproduces sc-manuscript figure2_combined.png (sha256 compared).
# 2. Recode region_match in the human sample_results (raw boxplots of 2D) as in H1/H2 (pfc_as_dlpfc).
# 3. Run plot_combined_figures_refit.R (threshold and sample rows in 2C) on fits/H2 and fits/M1.
# Writes fig2_refit_preview.png. Intermediates go to $WORK (default: a tmp dir under this folder's .work/).
set -euo pipefail
D=$(cd "$(dirname "$0")" && pwd)
ESN=/space/grp/rschwartz/rschwartz/evaluation_summary.nf
HS_DIR=$ESN/2024-07-01/homo_sapiens_three_classifier_cmc_only_relabel_2026-11-20/100/dataset_id/SCT/gap_false
MM_DIR=$ESN/2024-07-01/mus_musculus_split_taxonomy/100/dataset_id/SCT/gap_false
HS_MODELS=$(ls -d "$HS_DIR"/aggregated_models/macro_f1_*/files)
MM_MODELS=$(ls -d "$MM_DIR"/aggregated_models/macro_f1_*/files)
HS_S=$HS_DIR/aggregated_results/files/sample_results.tsv.gz
MM_S=$MM_DIR/aggregated_results/files/sample_results.tsv.gz
PUB=/space/grp/rschwartz/rschwartz/sc-manuscript/assets/images/three_classifier/figure2_combined.png
R=/home/rschwartz/anaconda3/envs/r4.3/bin/Rscript
PY=/home/rschwartz/anaconda3/envs/scanpyenv/bin/python
W=${WORK:-$D/.work}; mkdir -p "$W/check" "$W/refit"

run() {  # producer, hs files, mm files, hs samples, outdir
  (cd "$5" && "$R" "$1" --hs_model_dir "$2" --mm_model_dir "$3" --hs_sample_results "$4" \
     --mm_sample_results "$MM_S" --outdir "$5" --composite --print >"$5/log.txt" 2>&1)
}

run "$D/bin_published/plot_combined_figures.R" "$HS_MODELS" "$MM_MODELS" "$HS_S" "$W/check"
echo "check: published $(sha256sum "$PUB" | cut -c1-12)  reproduced $(sha256sum "$W/check/combined_figure_combined.png" | cut -c1-12)"

[ -f "$W/hs_sample_results_recoded.tsv.gz" ] || "$PY" -I - "$HS_S" "$D/region_recode_pairs.tsv" "$W/hs_sample_results_recoded.tsv.gz" <<'PY'
import sys, pandas as pd
src, pairs, out = sys.argv[1:4]
d = pd.read_csv(src, sep="\t", dtype=str, keep_default_na=False)
p = pd.read_csv(pairs, sep="\t", dtype=str)[["study", "reference", "pfc_as_dlpfc"]]
n = len(d); d = d.merge(p, on=["study", "reference"], how="left")
assert len(d) == n and d.pfc_as_dlpfc.notna().all()
d["region_match"] = d.pop("pfc_as_dlpfc")
d.to_csv(out, sep="\t", index=False, compression="gzip")
print("recoded rows", n, "true", (d.region_match == "True").sum())
PY

run "$D/plot_combined_figures_refit.R" "$D/fits/H2/files" "$D/fits/M1/files" "$W/hs_sample_results_recoded.tsv.gz" "$W/refit"
cp "$W/refit/combined_figure_combined.png" "$D/fig2_refit_preview.png"
echo "wrote $D/fig2_refit_preview.png"
