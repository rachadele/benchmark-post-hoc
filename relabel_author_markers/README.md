# Author-marker relabel draft

We drafted a mapping of 18 author clusters (GSE144136, GSE174332, GSE180928.1, mouse GSE152715.2) to benchmark subclasses using only markers the authors reported: genes or layers in the cluster name and marker statements in the papers. No relabel table was changed.

**What "author markers" means here.** The `author_markers` column lists genes the authors named in their papers or cluster names. We did not derive markers from the clusters' own expression data (no differential expression of each cluster against the rest), and the proposed labels do not depend on query expression. The only query-side numbers are detection fractions of a few fixed genes: THEMIS, SEMA3E and NXPH4 in GSE180928.1 (`markers_GSE180928.1_extra_mean_over_samples.tsv`; CTGF is absent from the Gemma h5ads), and 13 fixed layer markers measured earlier in `../gse144136_labels/` and `../relabel_marker_check/`. Mouse GSE152715.2 was not checked in the data.

## Methods

`relabel_author_markers.py` (scanpyenv) computed detection fractions (counts > 0) of CCN2/CTGF, SEMA3E and NXPH4 per subclass in the Census 2024-07-01 ref_500 references (`markers_reference_extra.tsv`) and in the GSE180928.1 Gemma h5ads, per sample then the mean (`markers_GSE180928.1_extra_mean_over_samples.tsv`). Other detection fractions came from `../gse144136_labels/markers_reference.tsv` (SEA-AD MTG author release, layer-split IT) and `../relabel_marker_check/`. The script wrote `mapping_draft.tsv` and `manifest.json` (sha256 of inputs and outputs).

Each deep-layer marker-to-subclass link needed a published source (`marker_source_doi`, `marker_source_location`); detection fractions supported a link but did not replace one. Without a source we used the coarse label (Glutamatergic; Cortical glutamatergic for mouse). Labels naming only layers 2 to 4 mapped to L2/3-6 IT without a citation.

## Sources

Nagy et al.: bioRxiv text (Zotero VYQLV2B9); the published version was paywalled. Pineda et al. 2024 used cluster names that differ from GEO, and Table S2 was not local. Lim et al. 2022 did not describe the Glut_* clusters, and Supplementary Data 7 was not local. GSE152715 came from Dugger et al. 2023 (PLoS Genet), found with one Europe PMC search. Hodge et al. 2019 was not local; we read it once on PMC.

## Results

Four of 18 proposed labels matched the current label. Only Ex.L5b_UMN_PT (L5 ET, POU3F1), Ex.L6b, Glut_CTGF (L6b, mouse source only) and Glut_THEMIS (L2/3-6 IT) got a specific subclass. Most Nagy and Pineda deep-layer clusters carried layer markers only and fell back to Glutamatergic. Ex_1_L5_6 matched NP by HTR2C detection (99%), but we found no published source for that link.

## Supplementary tables checked (2026-11-20)

Copies sit in /space/grp/rschwartz/rschwartz/zotero_pdfs/supplements/ (from sc-manuscript branch relabel-supplements, d908192). Dugger et al. S2 Table listed Bcl11b as the marker of "L5/6 excitatory neurons" and Satb2 for L2-4. Lim et al. MOESM3 to MOESM14 held DE, WGCNA, footprinting and oligodendrocyte-lineage cluster markers (MOESM9) but no marker table for the Glut_* clusters deposited in GEO; their excitatory clusters were named "Excitatory neuron N", which did not match the GEO names. Pineda et al. Table S2 was not open access and was not checked. None of these changed a proposed label.
