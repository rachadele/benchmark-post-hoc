# Siletti whole human brain taxonomy as a shared taxonomy

## Question

The relabel taxonomy used for the cortex run (`/space/grp/rschwartz/rschwartz/nextflow_eval_pipeline/meta/relabel_homo_sapiens/`) names cortical cell types only. Author labels from other brain regions, such as the choroid plexus and medulla labels of GSE164485, had no name in it and became unknown. We checked whether the whole human brain atlas of Siletti et al. could serve as a shared taxonomy across regions.

## Data

We downloaded the metadata of the Allen Brain Cell Atlas whole human brain dataset (10x v3) from the public bucket, with sizes and checksums verified against its manifest. The files are in `/space/grp/rschwartz/rschwartz/unfiltered-nuclei-celltype-loss/data/taxonomy/whb_abc/`, with a manifest in the same folder and the download script at `/space/grp/rschwartz/rschwartz/unfiltered-nuclei-celltype-loss/scripts/author_labels/whb_download.sh`. The name and count tables are in `/space/grp/rschwartz/rschwartz/unfiltered-nuclei-celltype-loss/data/taxonomy/whb_name_counts.tsv`. The CELLxGENE Census copy of the dataset carries only the curated labels of CELLxGENE, not the author labels, so we did not use it.

## Results

The dataset held 3,369,219 nuclei from 4 donors. Cell types come in three levels: 31 superclusters, 461 clusters and 3,313 subclusters. Neurotransmitter type is a fourth term set. Regions are given by 14 anatomical divisions (for example cerebral cortex 1,305,075 nuclei, hippocampus 347,947, thalamus 343,320 and cerebellum 151,947) and by 109 regions of interest.

Our relabel names with an atlas counterpart were Astrocyte, Oligodendrocyte, OPC, Microglia and Vascular, upper- and deep-layer intratelencephalic neurons (L2/3-6 IT), deep-layer near-projecting neurons (L5 ET and L5/6 NP), and corticothalamic and 6b neurons (L6 CT and L6b). The interneuron subclasses (VIP, SST, PVALB, LAMP5, SNCG, PAX6 and Chandelier) probably map through the cluster level, but we did not check this.

Our T Cell, B Cell, Erythroid and Macrophage names and the unknown label had no atlas counterpart. The atlas adds subcortical and cerebellar groups (for example medium spiny neurons, thalamic excitatory neurons and upper rhombic lip), Bergmann glia, ependymal cells and choroid plexus.

## Not checked

We did not list the names at the supercluster, cluster and subcluster levels beyond the counts table, did not count donors per region, and did not map any author label of our series to the atlas. The cluster-level interneuron mapping is open.

## Next step

Map the author labels of the non-cortical series, such as the GSE164485 medulla and choroid plexus labels, to atlas superclusters, and decide whether the atlas or the relabel taxonomy is the shared taxonomy for pipeline runs outside cortex.
