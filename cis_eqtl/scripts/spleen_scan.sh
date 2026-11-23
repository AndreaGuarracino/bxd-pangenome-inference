#!/usr/bin/env bash
# Spleen cis scan of one genotype source, its best cis marker per probe set, and the single-strain flips.
# Usage (from cis_eqtl/): spleen_scan.sh <out_dir> <name> <source: geno:<file> or seg:<dir>:<src>:<method>> <markers.geno> <expr.tsv> <traits.json>
# Writes <out_dir>/spl_<name>/ (scan), <out_dir>/best/spl_<name>.tsv, <out_dir>/flips/flipall_spl_<name>.tsv
set -euxo pipefail
O=$1 N=$2 S=$3 M=$4 E=$5 J=$6
mkdir -p $O/best $O/flips
date '+%F %T start'
python3 scripts/scan.py "$S" "$M" "$E" "$J" $O/spl_$N cis
awk -F'\t' 'NR>1 && $8!="NA" { if (!($1 in b) || $8+0 > b[$1]+0) { b[$1]=$8; m[$1]=$4; mb[$1]=$6 } } END { for (p in b) print p"\t"b[p]"\t"m[p]"\t"mb[p] }' $O/spl_$N/scan.tsv | sort > $O/best/spl_$N.tsv
[ -s $O/best/spl_$N.tsv ]
echo "best cis per probe set: $(wc -l < $O/best/spl_$N.tsv)"
python3 scripts/flipall.py $O/spl_$N "$E" $O/best/spl_$N.tsv 5 $O/flips/flipall_spl_$N.tsv
date '+%F %T end'
