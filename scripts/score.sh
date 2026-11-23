#!/usr/bin/env bash
# One sample: vg haplotypes evidence over graphs.
# Usage: sbatch --array=... -c 4 --mem=4G score.sh <samples> <kff_dir> <out.tsv, %s = sample> <graph_prefix>...
# A prefix P needs P.hapl and P.gbz; chains in a chrN/ directory get a chrN_ prefix.
set -euo pipefail
VG=${VG:-/lustre/isaac24/proj/UTHSC0007/guarracino/tools/vg-1.76.1-SUBCHAIN-SCORE/vg}
kmc=/lustre/isaac24/proj/UTHSC0007/guarracino/t2t-mouse/vg-haplotypes/kmers/founders
# B founder: EMIT=REF,B,D and the matching whole-genome k-mer sets (default B = mhaESC)
EMIT=${EMIT:-mm10,mhaESC,DBA2J} RK=${RK:-$kmc/R.mm10.kff} BK=${BK:-$kmc/B.kff}
S=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$1"); K=$2/$S; out=$(printf "$3" "$S"); shift 3
[ -n "$S" ] && [ -s $K.kff ] && [ -s $K.hist ] || { echo "FATAL: no sample $SLURM_ARRAY_TASK_ID in $1, or no $K.kff/.hist"; exit 1; }
[ -s "$out" ] && { echo "skip $S"; exit 0; }
# coverage: histogram peak after error valley
COV=$(awk '$1<=1000{h[$1]=$2; c[n++]=$1} END{v=c[0]; for(i=1;i<n && h[c[i]]<h[v];i++) v=c[i]
  p=v; for(i=0;i<n;i++) if(c[i]>v && h[c[i]]>h[p]) p=c[i]
  if(p>=c[n-1] || v>0.5*p){print "FATAL coverage valley "v" peak "p > "/dev/stderr"; exit 1} print p}' $K.hist)
echo "$S coverage $COV, emit $EMIT, ref kmers $RK, B kmers $BK"
: > $out.tmp
for P in "$@"; do
  $VG haplotypes -i $P.hapl -k $K.kff -g /dev/null --score-output $out.part \
    --emit-samples $EMIT --reference-kmers-mm10 $RK \
    --reference-kmers-b $BK --reference-kmers-d $kmc/D.kff \
    --preset haploid --num-haplotypes 3 --present-discount 1.0 \
    --coverage $COV -t $SLURM_CPUS_PER_TASK -v 0 $P.gbz
  [ -s $out.tmp ] || head -1 $out.part > $out.tmp
  c=$(basename $(dirname $P)); case $c in chr*) c=${c}_ ;; *) c= ;; esac
  n=$(awk -v c=$c 'BEGIN{FS=OFS="\t"} !/^#/{$2=c$2; print; n++} END{print n > "/dev/stderr"}' $out.part 2>&1 >> $out.tmp)
  echo "$P rows $n"; [ "$n" -gt 0 ] || { echo "FATAL: $P gave no rows"; exit 1; }
done
rm -f $out.part; mv $out.tmp $out
