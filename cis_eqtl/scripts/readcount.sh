#!/usr/bin/env bash
# Reads holding each pattern k-mer, one strain.
# Usage: sbatch readcount.sh <patterns.tsv: name class kmer rc> <all.list> <strain> <out_dir>
set -euo pipefail
P=$1; S=$3; O=$4; mkdir -p $O
reads=$(awk -v s=$S '$1==s{print $2}' $2 | tr , ' ')
[ -n "$reads" ] || { echo "FATAL: no reads for $S in $2"; exit 1; }
cut -f3,4 $P | tr '\t' '\n' > $O/p.$S.txt
for f in $reads; do zcat $f; done | grep -oF -f $O/p.$S.txt | sort | uniq -c > $O/hits.$S.txt
awk 'NR==FNR{c[$2]=$1; next} {n[$1" "$2]+=c[$3]+c[$4]} END{for(k in n) print k, n[k]}' $O/hits.$S.txt $P | sort > $O/count.$S.txt
[ -s $O/count.$S.txt ] || { echo "FATAL: no counts for $S"; exit 1; }
sed "s/^/$S /" $O/count.$S.txt
