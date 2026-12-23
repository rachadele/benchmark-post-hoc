#!/bin/bash
# Downloads WHB ABC atlas metadata (no expression matrices). Sizes/md5 from manifest 20241115.
source "$(dirname "${BASH_SOURCE[0]}")/../../config/load_paths.sh"  # WORKSPACE, NF_RESULTS, ... (config/paths.env)
B=https://allen-brain-cell-atlas.s3.us-west-2.amazonaws.com
D=${WORKSPACE}/unfiltered-nuclei-celltype-loss/data/taxonomy/whb_abc
cd $D
L="WHB-taxonomy/20240330/cluster.csv:84820:c5648d1c646f64c590ff9c9dac53e17b
WHB-taxonomy/20240330/cluster_annotation_term.csv:546616:2533ac1498b35a1ce386a3d97137e9c3
WHB-taxonomy/20240330/cluster_annotation_term_set.csv:1330:89d131f4afabf925019e4d405c2a150d
WHB-taxonomy/20240330/cluster_to_cluster_annotation_membership.csv:1018425:ae0850e319e8a3162d72bdcc971106e1
WHB-10Xv3/20241115/anatomical_division_structure_map.csv:928:908bef716c5af7b831ed41f8aaf0bcde
WHB-10Xv3/20241115/donor.csv:300:13d555f61d45ab0273ce1baca9076ef8
WHB-10Xv3/20241115/region_of_interest_structure_map.csv:8823:0376261ba66d7ada9bad7cdc58db5e4a
WHB-10Xv3/20241115/cell_metadata.csv:829603481:7ca3c028af8ef57598d4d91710b72297"
printf "file\tbytes\tsha256\tmd5_ok\tsource_url\tdownload_time\n" > MANIFEST.tsv
for e in $L; do
 IFS=: read p sz md <<<"$e"; f=$(echo $p | tr / _); u=$B/metadata/$p
 curl -sS -C - --retry 3 -o $f $u; sleep 5
 a=$(stat -c %s $f); m=$(md5sum $f|cut -d' ' -f1); s=$(sha256sum $f|cut -d' ' -f1)
 ok=NO; [ "$a" = "$sz" ] && [ "$m" = "$md" ] && ok=YES
 printf "%s\t%s\t%s\t%s\t%s\t%s\n" $f $a $s $ok $u "$(date -Is)" >> MANIFEST.tsv
done
echo DONE
