#!/usr/bin/env bash
# One PGGB chromosome: extract, optional cut, indexes, coords.
# Usage: sbatch -c 4 build.sh <chr> <mm10_length> [cut]
set -euo pipefail
d=/lustre/isaac24/proj/UTHSC0007/guarracino
ODGI=$d/condatools/pggb/0.7.4/bin/odgi
VG=$d/tools/vg-1.76.1-SUBCHAIN-SCORE/vg
og=$d/t2t-mouse/pggb/mm10+C57BL_6+DBA_2J.p98.s10k/mm10+C57BL_6+DBA_2J.fa.gz.W-s10000-l50000-p98-n1-K19-F0.001-xfalse-g30-Y.k23-f0-B10M.h3-G700,1100-j0-e0-d100-I.9800-R0-pfalse-O0.001.smooth.final.og
C=$1; T=$SLURM_CPUS_PER_TASK; export TMPDIR=/tmp
w=$d/t2t-mouse/vg-haplotypes; mkdir -p $w/graphs/pggb/$C; cd $w/graphs/pggb/$C
# no -E: it pulls 20 chromosomes
if [ ! -s $C.rs.gfa ]; then
  $ODGI extract -i $og -r "mm10#1#$C:0-$2" -t $T -P -o $C.og
  # RS tag: chains named after mm10
  $ODGI view -i $C.og -g | awk 'NR==1{print $0"\tRS:Z:mm10"; next} 1' > $C.rs.gfa
  rm $C.og
fi
P=$C
[ "${3:-}" = cut ] && { P=$C.cut; python3 $w/scripts/cut_jumps.py $C.rs.gfa $P.rs.gfa; }
# node offsets cap at 1023
$VG gbwt -G $P.rs.gfa -o $P.gbwt -g $P.gbz --max-node 1024 --num-jobs 8 -p
$VG gbwt -r $P.ri -Z $P.gbz --num-threads $T -p
$VG index -j $P.dist -t $T -p $P.gbz
$VG haplotypes -H $P.hapl -d $P.dist -r $P.ri -t $T $P.gbz
test -s $P.hapl || { echo "FATAL: empty $P.hapl"; exit 1; }
$VG haplotypes -i $P.hapl --statistics mm10 $P.gbz |
  awk -v c=$C 'BEGIN{OFS="\t"} $1=="C"{h=$2; split($3,a,/[:-]/)} $1=="N"||$1=="F"{print c"_"h, $2, a[1], a[2]+$3, a[2]+$4}' > $P.coords.tsv
awk '{n++; if($5-$4>m) m=$5-$4} END{print "subchains", n, "max_bp", m; if(!n){print "FATAL: no coords"; exit 1}}' $P.coords.tsv
