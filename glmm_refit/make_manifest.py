"""Write manifest.json: sha256, size and mtime of every input and output of the refit.
Usage: python -I make_manifest.py"""
import os, glob, json, hashlib, datetime

HERE = os.path.dirname(os.path.abspath(__file__))
ESN = "/space/grp/rschwartz/rschwartz/evaluation_summary.nf"
HS_RUN = f"{ESN}/2024-07-01/homo_sapiens_three_classifier_cmc_only_relabel_2026-11-20"
MM_RUN = f"{ESN}/2024-07-01/mus_musculus_split_taxonomy"
GF = "100/dataset_id/SCT/gap_false"


def rec(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    st = os.stat(p)
    return {"path": p, "sha256": h.hexdigest(), "bytes": st.st_size,
            "mtime": datetime.datetime.fromtimestamp(st.st_mtime).isoformat(timespec="seconds")}


inputs = ["/space/grp/rschwartz/rschwartz/sc-manuscript/documents/scvi_vs_seurat_species/glmm_contrasts_hs.tsv",
          "/space/grp/rschwartz/rschwartz/sc-manuscript/documents/scvi_vs_seurat_species/glmm_contrasts_mm.tsv",
          f"{HS_RUN}/{GF}/aggregated_results/files/sample_results.tsv.gz",
          f"{MM_RUN}/{GF}/aggregated_results/files/sample_results_meta.tsv",
          f"{HS_RUN}/params.hs.cmc_only_relabel.json",
          "/space/grp/rschwartz/rschwartz/benchmark-tracking/docs/preflight_2026-12-07/preflight_2026-12-14_round3/"
          "data/region_recode/region_recode_pairs.tsv"]
published = sorted(glob.glob(f"{HS_RUN}/{GF}/aggregated_models/macro_f1_*/files/*.tsv") +
                   glob.glob(f"{MM_RUN}/{GF}/aggregated_models/macro_f1_*/files/*.tsv"))
code = [f"{HERE}/{f}" for f in ("refit.R", "compare.py", "contrasts_compare.py", "fig2c_refit.R", "fig_sample_re_compare.py", "fig2_refit.sh",
                                "plot_combined_figures_refit.R", "bin_published/plot_combined_figures.R", "make_manifest.py", "region_recode_pairs.tsv",
                                "bin_published/model_performance_aggregated.R", "bin_published/model_functions.R")]
outputs = sorted(glob.glob(f"{HERE}/fits/*/files/*.tsv") + glob.glob(f"{HERE}/fits/*/fit_info.json") +
                 [f"{HERE}/{f}" for f in ("fixed_effects_human.tsv", "fixed_effects_mouse.tsv", "contrasts_human.tsv",
                                          "contrasts_mouse.tsv", "star_changes.tsv", "tables.md",
                                          "contrasts_compare.tsv", "species_difference.tsv",
                                          "fig2c_refit_values.tsv", "fig2c_refit.png",
                                          "fig_sample_re_compare.png", "fig2_refit_preview.png")
                  if os.path.exists(f"{HERE}/{f}")])
fits = {os.path.basename(os.path.dirname(f)): json.load(open(f)) for f in glob.glob(f"{HERE}/fits/*/fit_info.json")}
m = {"data_version": {"human": "evaluation_summary.nf census 2024-07-01, homo_sapiens_three_classifier_cmc_only_relabel_2026-11-20 "
                               "(relabel-author-markers-2026-11-20 merged_input)",
                      "mouse": "evaluation_summary.nf census 2024-07-01, mus_musculus_split_taxonomy"},
     "source_commit_evaluation_summary_nf": open(f"{HERE}/bin_published/SOURCE_COMMIT").read().strip(),
     "written": datetime.datetime.now().astimezone().isoformat(timespec="seconds"),
     "fits": {k: {x: v.get(x) for x in ("formula", "rows", "studies", "samples", "sample_frac", "convergence",
                                        "pdHess", "seconds_fit_and_emmeans", "re_sd", "recode", "finished")}
              for k, v in sorted(fits.items())},
     "inputs": [rec(p) for p in inputs], "published_tables": [rec(p) for p in published],
     "code": [rec(p) for p in code], "outputs": [rec(p) for p in outputs]}
json.dump(m, open(f"{HERE}/manifest.json", "w"), indent=1)
print(len(m["inputs"]), len(m["published_tables"]), len(m["outputs"]))
