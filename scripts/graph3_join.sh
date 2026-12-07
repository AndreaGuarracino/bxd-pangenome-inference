#!/bin/bash
# Graph 3 run in parts (graph3.sh with [chroms], one part per job: the short partition has a 3 h limit): the final GFAs joined in one (odgi squeeze),
# every path sequence checked against the parts, matrices, VCFs and logs gathered, the normalization tables concatenated.
# Usage (ISAAC, from the repo copy): graph3_join.sh <out_dir> <part out_dir>...
set -euxo pipefail
OUT=$1; shift
export PATH=/lustre/isaac24/proj/UTHSC0007/guarracino/condatools/htslib/1.21/bin:$PATH
OB=/lustre/isaac24/proj/UTHSC0007/guarracino/condatools/pggb/0.7.4/bin
T=/lustre/isaac24/scratch/aguarra1/tmp/bxd-typer/graph3_join.$$
mkdir -p $OUT/matrix $OUT/vcf $OUT/logs $T
N=$(basename $(ls $1/*.final.gfa.gz) .final.gfa.gz)
for d in "$@"; do
    [ -s $d/$N.final.gfa.gz ] && [ -s $d/paths.md5 ] || { echo "FATAL: $d: no final GFA or paths.md5"; exit 1; }
    k=$(basename $d); zcat $d/$N.final.gfa.gz > $T/$k.gfa
    \time -v $OB/odgi build -g $T/$k.gfa -o $T/$k.og -t 16; rm $T/$k.gfa; echo $T/$k.og >> $T/og.txt
    cp $d/matrix/* $OUT/matrix/; cp $d/vcf/* $OUT/vcf/; cp $d/logs/* $OUT/logs/; cp $d/bmm10.bed $OUT/bmm10.$k.bed; cp $d/founder_sites.tsv.gz $OUT/founder_sites.$k.tsv.gz
done
[ $(ls $OUT/logs | wc -l) -eq $(for d in "$@"; do ls $d/logs; done | wc -l) ] || { echo "FATAL: two parts share a component log name"; exit 1; }
\time -v $OB/odgi squeeze -f $T/og.txt -o $T/g.og -t 16
$OB/odgi validate -i $T/g.og -t 16
$OB/odgi paths -i $T/g.og -f | python3 -c '
import sys, hashlib
for h in sys.stdin.buffer:
    assert h[:1] == b">", "FATAL: fasta not one line per sequence"
    print(h.decode().strip(), hashlib.md5(sys.stdin.buffer.readline().strip().upper()).hexdigest())' | sort > $OUT/paths.md5
for d in "$@"; do cat $d/paths.md5; done | sort | cmp - $OUT/paths.md5 || { echo "FATAL: the join changed a path or two parts share a path name"; exit 1; }
echo "paths in the joined graph, sequence unchanged: $(grep -c . $OUT/paths.md5)"
( head -n 1 $1/normalization.tsv; for d in "$@"; do tail -n +2 $d/normalization.tsv; done | sort -k2,2V ) > $OUT/normalization.tsv
awk -F'\t' 'NR > 1 {for (i = 3; i <= 12; i++) s[i] += $i} END {printf "total: bp %d -> %d, nodes %d -> %d, edges %d -> %d, paths %d\n", s[3], s[8], s[4], s[9], s[5], s[10], s[6]}' $OUT/normalization.tsv
$OB/odgi view -i $T/g.og -g | bgzip -l 9 -@ 16 > $OUT/$N.final.gfa.gz
rm -r $T
