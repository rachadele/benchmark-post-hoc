# Mouse QC cutoffs, seven vs. 20 studies

| Metric | Old | New (exact) | Studies | Labeled cells |
|---|---|---|---|---|
| UMI | 2.5 | 3 (3.00) | 20 | 984,668 |
| Genes | 2.5 | 3 (3.04) | 20 | 984,668 |
| Counts/residual | 2 | 2.5 (2.55) | 20 | 984,668 |
| Mito | 6 | 6.5 (6.73) | 16 | 842,995 |

Source: `results/old_vs_new.tsv`; studies and cells per metric: `results/per_study_q1.tsv`.

Mito excluded four studies. GSE216146 had no chrM genes. GSE247339.1 and GSE247339.2 had only mt-Rnr1/2, as before. GSE280524 listed 13 chrM genes but held 28 mitochondrial UMIs, giving MADs of zero (our decision).

The mito change is uncertain. Including GSE280524 gave 5.93 (cutoff 6), and leaving out single studies gave 5.93 to 6.88. Per-study values ranged from 0.48 to 38.3. The other three cutoffs were stable (`results/loso_summary.tsv`).
