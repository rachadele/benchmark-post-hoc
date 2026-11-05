# Deep layer non-IT author labels called IT

We listed every human author label that the relabel tables (annotation-benchmark/meta/relabel_homo_sapiens) map to the deep layer non-IT class (L5 ET, L5/6 NP, L6 CT, L6b; 53 rows in relabel_deep_nonit.tsv, 52 with cells). For each, deep_nonit_mislabel.py read the per-cell predictions of knn-and-ma-et-al (ref_500, cutoff 0, subclass) and reported the share of cells given each subclass, for the deployed setting (scVI RF, aggregated reference) and pooled over three classifiers and 11 references (label_predictions.tsv). The census subclass L2/3-6 IT holds every IT type, so deep IT calls appear as pct_IT. Cell counts match the F1 tables.

Pineda et al. (GSE174332) gave the clearest case. Their Ex.L5_L6 cells (n = 144) were mapped to L5/6 NP, yet scVI RF called 100% of them IT (97.0% pooled). Ex.L5 (n = 294, mapped to L5 ET) went 99.7% to IT (92.7% pooled). The study labels its ET cells separately (Ex.L5b_UMN_PT, 100% L5 ET), so both are most likely deep IT neurons. Smaller cases were GSE144136 Ex_2_L5, Ex_5_L5, Ex_4_L_6 and GSE180928.1 Glut_THEMIS (all >90% IT under scVI RF).

Inputs and hashes: manifest.json.
