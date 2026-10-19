#!/usr/bin/env bash
# PHI on one chromosome of the MC graph (mm10 + mhaESC + DBA/2J) for one strain, reads subsampled.
# Usage: sbatch phi_chr.sh <strain> <chrom> <fraction>
set -euo pipefail
q=$1; c=$2; frac=$3; drop=${4:-}   # drop: samples left out of the graph, e.g. mhaESC
g=$c${drop:+.no$drop}
out=/lustre/isaac24/proj/UTHSC0007/guarracino/t2t-mouse/vg-haplotypes/phi
VG=/lustre/isaac24/proj/UTHSC0007/guarracino/tools/vg-1.76.1-SUBCHAIN-SCORE/vg
PHI=/lustre/isaac24/proj/UTHSC0007/guarracino/tools/PHI/PHI
SEQTK=/lustre/isaac24/proj/UTHSC0007/guarracino/condatools/seqtk/1.5/bin/seqtk
G=/lustre/isaac24/proj/UTHSC0007/guarracino/t2t-mouse/mc/out/mm10-B-D.gbz
R=/lustre/isaac24/proj/UTHSC0007/data/BXD_extracted/$q
T=$SLURM_CPUS_PER_TASK
module load gurobi/11.0.3 >/dev/null 2>&1
mkdir -p $out && cd $out
# graph: the component of the mm10 chromosome, haplotypes as W lines
[ -s $g.gfa ] || python3 $out/../scripts/gfa_chrom.py /lustre/isaac24/proj/UTHSC0007/guarracino/t2t-mouse/mc/out/mm10-B-D.gfa.gz mm10 $c $g.gfa ${drop:+drop=$drop}
# PHI needs forward walks: orient nodes on mm10, cut inverted pieces
[ -s $g.fwd.gfa ] || python3 $out/../scripts/gfa_forward.py $g.gfa mm10 $g.fwd.gfa
g=$g.fwd
awk '{n[$1]++} END{for(k in n) print k, n[k]}' $g.gfa | sort
grep "^W" $g.gfa | cut -f2 | sort | uniq -c
$VG stats -A $g.gfa || echo "WARNING: vg stats -A failed"
# reads: R1 and R2 subsampled with one seed
[ -s reads.$q.$frac.fq.gz ] || for r in R1 R2; do $SEQTK sample -s11 $(ls $R/*/*_${r}_*.fastq.gz | head -1) $frac; done | gzip -1 > reads.$q.$frac.fq.gz
echo "reads $(zcat reads.$q.$frac.fq.gz | awk 'NR%4==2{n++; b+=length($0)} END{print n, b}')"
/usr/bin/time -v $PHI -t $T -g $g.gfa -r reads.$q.$frac.fq.gz -o phi.$q.$g.$frac.fa > phi.$q.$g.$frac.log 2> phi.$q.$g.$frac.err
tail -30 phi.$q.$g.$frac.log
grep -E "Elapsed|Maximum resident" phi.$q.$g.$frac.err
test -s phi.$q.$g.$frac.fa || { echo "FATAL: no PHI output"; exit 1; }
