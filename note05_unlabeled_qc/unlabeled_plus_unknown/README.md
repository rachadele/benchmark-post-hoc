# Author-unlabeled cells with unknown-mapped labels added

## Aim
We tested whether counting cells whose author label maps to "unknown" as author-unlabeled changes the results of Supplementary Note 5 and Figure S4.

## Methods
Unknown-mapped cells were those whose label has subclass "unknown" in the relabel tables of `/space/grp/rschwartz/rschwartz/annotation-benchmark/meta`. We added them to the unlabeled group at each sample's native ratio, then ran `/space/grp/rschwartz/rschwartz/annotation-benchmark/predict` and `/space/grp/rschwartz/rschwartz/annotation-benchmark/score` with the settings behind Figure S4. MAD distances and Scrublet calls are computed per sample over all barcodes, so only group membership changed. Aggregation followed the existing analysis: AUC and optimal thresholds pooled cells within a study, whereas QC flag fractions were computed per sample, then study, then across studies. A per-sample version of the confidence results is in `/space/grp/rschwartz/rschwartz/benchmark-post-hoc/note05_unlabeled_qc/unlabeled_plus_unknown/results/confidence_per_study.tsv`. As a control we re-predicted GSE247339.2 with the current grouping.

## Results
Three studies contained such cells (`/space/grp/rschwartz/rschwartz/benchmark-post-hoc/note05_unlabeled_qc/unlabeled_plus_unknown/results/counts.tsv`): GSE144136 (5,422, "Mix"), GSE180928.1 (4,583, "Unclassified") and GSE247339.2 (369, "Unknown"). The human group therefore increased from four to six studies. The mouse group kept its seven, and only 13 unknown-mapped mouse cells were drawn into the query samples.

All old values matched the printed text (`/space/grp/rschwartz/rschwartz/benchmark-post-hoc/note05_unlabeled_qc/unlabeled_plus_unknown/results/note5_old_vs_new.tsv`), and the control reproduced the stored confidences. In human, the mean AUC of the combined MAD filter decreased from 0.78 to 0.70, and the unlabeled cells flagged by the configuration mask decreased from 32.5% to 21.3%. The mask flagged 15% of unknown-mapped cells in GSE144136 and 3% in GSE180928.1, where the combined distance performed below chance (AUC 0.44). Classifier confidence changed less: mean AUCs ranged from 0.67 to 0.74 (previously 0.68 to 0.76). Mouse results were almost unchanged. The rule of flagging 1% of labeled cells gave the same configuration cutoffs.

## Conclusion
The conclusions of Note 5 held. One statement needs new wording under the variant: the configuration flagged about a fifth, not a third, of human unlabeled cells. These results suggest that unknown-mapped cells often pass QC and were left untyped for other reasons.

## Figure
![Human studies](figures/unlabeled_plus_unknown_human.png)

Human author-unlabeled cells with unknown-mapped cells added. (A) AUC separating unlabeled from labeled cells by classifier confidence, combined MAD distance and doublet score. (B) Median percentage of a sample's cells flagged by the configuration mask. Each point is a study; diamonds are the two added studies. Dashed lines give the mean (A) or median (B) of the current four studies and solid lines that of all six. The dotted line marks chance. The added studies lowered the QC-based separation more than the confidence-based separation.
