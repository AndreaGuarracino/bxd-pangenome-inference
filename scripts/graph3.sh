#!/bin/bash
# Graph 3 and matrices 2 and 1 (user 2026-12-02/03: 1 in 2 in 3; a graph that reflects corrected GN, corrected GATK and the corrected genotypes
# of every strain and of the parents; the graph as GFA, the GBZ only for vg deconstruct): founder sequence fixed at the GATK founder SNPs
# (founder_fix.py), founder graph normalized (user 2026-12-03: odgi sort -p gYs, odgi unchop, gfaffix, odgi validate; the sequences of the
# founder paths checked unchanged), strain and parent paths from the final calls (consensus_paths.py), GFA (bgzip), GBZ, vg deconstruct on mm10, matrix 2 per
# chromosome and matrix 1 (matrix_graph.py, every GN marker cell checked against the final GN copy).
# Usage (ISAAC, from the repo copy): graph3.sh <founders.gfa> <founder.vcf.gz[,...]> <gatk sites_dir> <names.txt> <final dir/prefix> <chry.tsv>
#   <final GN copy> <out_dir> [chroms]
set -euxo pipefail
GFA=$1; FV=$2; SD=$3; NM=$4; PRE=$5; CHRY=$6; GN=$7; OUT=$8; CH=${9:-}
VG=/lustre/isaac24/proj/UTHSC0007/guarracino/tools/vg-1.76.1-SUBCHAIN-SCORE-SAMPLENAME/vg
export PATH=/lustre/isaac24/proj/UTHSC0007/guarracino/condatools/htslib/1.21/bin:$PATH
T=/lustre/isaac24/scratch/aguarra1/tmp/bxd-typer/graph3.$$; N=bxd$(grep -c . $NM)
mkdir -p $OUT $T
\time -v python3 scripts/founder_fix.py $GFA $FV $SD $PRE $NM 100000 0.5 $T/founders_fix.gfa $OUT/bmm10.bed $OUT/founder_sites.tsv.gz ${CH:+chroms=$CH}
OB=/lustre/isaac24/proj/UTHSC0007/guarracino/condatools/pggb/0.7.4/bin
\time -v $OB/odgi build -g $T/founders_fix.gfa -o $T/f.og -t 16 -O
\time -v $OB/odgi sort -i $T/f.og -p gYs -o $T/s.og -t 16
\time -v $OB/odgi unchop -i $T/s.og -o $T/u.og -t 16
$OB/odgi view -i $T/u.og -g > $T/u.gfa
\time -v $OB/gfaffix $T/u.gfa -o $T/n.gfa
$OB/odgi build -g $T/n.gfa -o $T/n.og -t 16
$OB/odgi validate -i $T/n.og -t 16
for x in f n; do $OB/odgi paths -i $T/$x.og -f | python3 -c '
import sys, hashlib
for h in sys.stdin.buffer:
    assert h[:1] == b">", "FATAL: fasta not one line per sequence"
    print(h.decode().strip(), hashlib.md5(sys.stdin.buffer.readline().strip().upper()).hexdigest())' | sort > $OUT/paths.$x.md5; done
cmp $OUT/paths.f.md5 $OUT/paths.n.md5 || { echo "FATAL: the normalization changed a path sequence"; exit 1; }
echo "founder paths unchanged by the normalization: $(grep -c . $OUT/paths.n.md5)"
rm $T/founders_fix.gfa $T/f.og $T/s.og $T/u.og $T/u.gfa $T/n.og
\time -v python3 scripts/consensus_paths.py $PRE $CHRY $NM bmm10=$OUT/bmm10.bed parents=1 ${CH:+chroms=$CH} < $T/n.gfa | tee $T/g.gfa | bgzip -l 9 -@ 8 > $OUT/$N.final.gfa.gz
rm $T/n.gfa
\time -v $VG gbwt -G $T/g.gfa --path-regex '([^#]+)#([^#]+)#([^[]+)(\[([0-9]+)-[0-9]+\])?' --path-fields _SHC_F --set-reference mm10 --gbz-format -g $OUT/$N.final.gbz
rm $T/g.gfa
\time -v $VG deconstruct -P mm10 -t 16 $OUT/$N.final.gbz | bgzip -l 9 -@ 4 > $OUT/$N.final.vcf.gz
# matrices: one process per chromosome (16 at a time), then matrix 1 in GN order (chr1-19, X)
if [ -n "$CH" ]; then CS=$(echo $CH | tr "," " "); else CS=$(echo chr{1..19} chrX chrY chrM); fi
echo $CS | tr ' ' '\n' | xargs -P 16 -I{} sh -c "python3 scripts/matrix_graph.py $OUT/$N.final.vcf.gz $GN - $PRE $CHRY $OUT/matrix chroms={} sites=$OUT/founder_sites.tsv.gz truth=$GN 2> $OUT/matrix.{}.log || { tail -n 3 $OUT/matrix.{}.log; exit 1; }"
F1=$(echo $CS | cut -d' ' -f1)
( zcat $OUT/matrix/$N.gn_markers.$F1.tsv.gz | awk 'NR == 1'; for c in $CS; do zcat $OUT/matrix/$N.gn_markers.$c.tsv.gz | awk 'NR > 1'; done ) | bgzip -l 9 > $OUT/matrix/$N.gn_markers.tsv.gz
rm $OUT/matrix/$N.gn_markers.chr*.tsv.gz
M=$(zcat $OUT/matrix/$N.gn_markers.tsv.gz | awk 'END {print NR - 1}'); G=$(zcat $GN | awk -F'\t' -v cs=" $CS " '!/^[#@]/ && $1 != "Chr" && index(cs, " chr" $1 " ")' | awk 'END {print NR}')
echo "matrix 1 rows $M, GN markers on these chromosomes $G"
[ "$M" -eq "$G" ] || { echo "FATAL: matrix 1 rows $M, GN markers $G"; exit 1; }
