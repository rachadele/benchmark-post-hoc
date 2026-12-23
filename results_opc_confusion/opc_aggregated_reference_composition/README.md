# Yao OPC-like cells in the Aggregated mouse reference

We asked whether the Aggregated (whole_cortex) reference carries Yao 2021 OPC-like cells under Oligodendrocyte, and whether they sit near query author OPCs called Oligodendrocyte. Allen cluster medians mark Yao clusters 365_Oligo and 366_Oligo as OPCs (Pdgfra ~11, Cspg4 ~8, Plp1/Mog/Mobp 0; annotation-benchmark/validation/bloom_test/full/allen_yao2021/oligo_cluster_markers.tsv).

We joined Allen cluster labels to the cached reference (census-map-fixes, sub_50/100/500) by observation_joinid. All OPC-labelled reference cells came from MOp. Yao cells made up 24-32% of Oligodendrocyte cells, and 37-58% of those came from clusters 365/366 (11-14% of all Oligodendrocyte cells; composition_summary.tsv).

Using saved scVI embeddings, we took the 15 nearest reference cells (knn_n_neighbors) of each author OPC. A refit kNN reproduced every saved scvi_knn call (knn_refit_check.tsv). We averaged per sample, then study, then over studies (neighbours_summary.tsv). At size 500, OPC-like neighbours made up 24-25% for errors against 4-5% for correct calls. Two studies with three cells drove this; in GSE247339 (149 of 162 scvi_rf errors) the share was 4-6%. scvi_rf errors mostly had MOp OPC neighbours, and scvi_knn errors had MOp Oligodendrocyte neighbours.

opc_aggregated_reference_composition.py wrote all TSVs and manifest.json.
