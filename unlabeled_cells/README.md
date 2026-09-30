# mask-annotation-overlap

This repo asks whether cells the author left un-annotated overlap with cells the sc-annotation pipeline QC masks (MAD outliers on mito, umi, genes and counts, with nmads 20, 5, 5 and 5). It covers the seven mouse benchmarking studies.

## Inputs

Author labels come from `get_gemma_data.nf/study_names_mouse.txt_author_true_process_samples_true/cell_type_assignments/<study>.celltypes.tsv`. These files list annotated cells only. The full cell universe comes from the barcodes in the `mex` folders of the same directory. Masks come from `results/*/<study>/qc/<study>_mask.tsv` in the pipeline repo.

A cell counts as un-annotated if it is absent from the author file or has an empty, NA or "unknown" label (case insensitive). Only one such label occurred: "Unknown" in GSE247339.2 (369 rows). Cells are keyed by sample id (the folder prefix before the underscore) and barcode.

## Result

Only GSE124952 has a mask on disk. In that study all 41,615 barcodes matched between the mex files, the author file and the mask (zero failed to match). The author left 7,956 cells un-annotated (19.1%) and the pipeline masked 2,186 (5.3%). The overlap is 1,133 cells, so 14.2% of un-annotated cells are masked and 51.8% of masked cells are un-annotated. The odds ratio is 5.14 and Fisher p is below 1e-300. Cells are not independent, so read the p value as descriptive.

The other six studies have no mask. The pipeline QC step (`process_QC.py`) takes the query h5ad, the assigned cell types from classification and the sample metadata, so producing masks means running the pipeline through classification for each study. `overlap_per_study.tsv` still reports each study's un-annotated count from the author files. GSE199460.2 stands out: the author file covers only 283 of 40,969 cells, so nearly all cells count as un-annotated.

## Reproduce

Run `/home/rschwartz/anaconda3/envs/scanpyenv/bin/python analyze_overlap.py`. It writes `overlap_per_study.tsv`, `manifest.json` (sha256 of each input, the script and a timestamp) and `fraction_masked.png`. Once masks exist under the pipeline results, rerunning fills in the other studies.

## Figure

`fraction_masked.png` shows, per study, the fraction of all cells that are masked (grey) and the fraction of un-annotated cells that are masked (orange). Read it by comparing the two bars: orange above grey means masked cells are enriched among un-annotated cells. Only GSE124952 has bars, and there the orange bar (0.14) is well above the grey bar (0.05). Studies marked "no mask" lack pipeline QC output.
