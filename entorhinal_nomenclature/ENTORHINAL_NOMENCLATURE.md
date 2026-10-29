# Entorhinal cortex cell type nomenclature

## Question

Can GSE287652 (entorhinal cortex, ten samples) use the neocortical classes of the cortex run?

## Methods

We tabulated the local Siletti whole-brain metadata (Allen Brain Cell Atlas copy) for the lateral and medial entorhinal dissections, and queried CELLxGENE Census (release 2025-11-08, metadata only) for human cells with tissue entorhinal cortex (UBERON:0002728) and for datasets titled by entorhinal region.

## Results

Siletti et al. (https://doi.org/10.1126/science.add7046) profiled 83,107 entorhinal nuclei from three donors. Interneurons fell into the usual cortical superclusters (CGE, MGE, LAMP5-LHX6 and Chandelier) and glia into the shared glial superclusters. Excitatory neurons did not: of 42,111 nuclei in excitatory superclusters, 21,711 (52%) sat in the "Amygdala excitatory" supercluster, and the rest in deep-layer corticothalamic and 6b (8,674), deep-layer intratelencephalic (7,792) and upper-layer intratelencephalic (3,857). Several clusters were 60 to 91% entorhinal (two amygdala-excitatory, three corticothalamic, one deep intratelencephalic and two glutamatergic "Miscellaneous" clusters), so the region has its own excitatory types. In Census these dissections carry only "neuron" as cell type.

Census held two other adult entorhinal datasets. Leng et al. (https://doi.org/10.1038/s41593-020-00764-7) labelled excitatory neurons only as "glutamatergic neuron". A developmental study (https://doi.org/10.1038/s41586-023-06981-x) labelled entorhinal interneurons with the neocortical terms VIP, PVALB, SST, LAMP5, SNCG and chandelier. SEA-AD (https://doi.org/10.1038/s41593-024-01774-5) contained middle temporal gyrus and prefrontal datasets only, so its taxonomy has no entorhinal data in Census. Franjic et al. 2022 and Grubman et al. 2019 were not in Census by their DOIs; we did not read their annotations (unverified).

The human sc-annotation pipeline references (Jorstad et al., https://doi.org/10.1126/science.adf6812, eight neocortical areas; SEA-AD; Ma et al. prefrontal) contain no entorhinal tissue.

## Conclusion

Glia and interneuron classes (PVALB, SST, VIP, LAMP5, PAX6, OPC, astrocyte, oligodendrocyte, microglia) apply to entorhinal cortex as they are. Excitatory classes do not: about half of entorhinal excitatory neurons lack a neocortical counterpart, and the layer II stellate and island cells have no class in our taxonomy (not checked by marker). GSE287652 already labels excitatory neurons as one class, so it fits the cortex run only at the glutamatergic family level; L2/3-6 IT and deep layer non-IT should not be assigned there. A neocortical reference would force entorhinal-specific excitatory neurons into IT or corticothalamic classes. Interneuron and glial labels from the pipeline should be sensible; excitatory subclass labels would not be, and need a Siletti-based reference or should stay at family level.

## Mouse (added 2026-10-28)

For the mouse benchmark, the reference taxonomy is Yao et al. 2021 (isocortex and hippocampal formation; PDF in Zotero storage E6QKMVYS). Anatomically, Yao et al. place the entorhinal cortex in the hippocampal formation (retrohippocampal region, with ENTl and ENTm), and they define entorhinal-specific excitatory subclasses (L2 IT ENTl, L2 IT ENTm, L2/3 IT ENTl, L3 IT ENT, L6 IT ENTl, L5/6 IT TPE-ENT). Transcriptomically, these resemble isocortical types: "CTX NP, CT, and L6b subclasses have the greatest similarity with their counterparts in ENT, PPP, and SUB, as do CTX L2/3, L4/5, and L6 IT subclasses", and "L3 IT ENT, L2 IT ENTl, and some L2/3 IT PPP clusters were mapped to L4/5 IT CTX" (Figure 3A). Our hierarchy (annotation-benchmark/meta/census_map_mouse_author.tsv) accordingly maps the ENT IT subclasses to L2/3-6 IT and L6b/CT ENT to L6b (deep layer non-IT). We therefore map entorhinal excitatory neurons in mouse queries (GSE214244.1, author label "Exc. neuron") to the cortical glutamatergic family when splitting cortical from hippocampal (CA and DG) excitatory types. This is a choice based on transcriptomic similarity, not a statement by Yao et al. that entorhinal neurons are cortical. No mouse whole-brain atlas was checked.
