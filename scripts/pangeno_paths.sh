#!/usr/bin/env bash
# One strain as paths of the MC founder graph: vg haplotypes diploid sampling (the best pair, so a heterozygous tract carries both alleles;
# a homozygous tract gets the same path twice), named after the strain; in a male chrX and chrY with the half-coverage model, one path
# (sex from chry.tsv of scripts/chry.py); then its GBWT without mm10 (mm10 is in the founder GBWT already). Coverage: the k-mer histogram peak after the first valley. Run from $dir_base/vg-haplotypes.
# Usage: sbatch --array=<i-j> pangeno_paths.sh <strains.txt> <kff_dir> <out_dir> <chry.tsv>
# Checks: the k-mer files exist; the strain has a sex of male or female; a clear coverage peak; the GBWT holds the strain's sample only.
set -euxo pipefail
VG=/lustre/isaac24/proj/UTHSC0007/guarracino/tools/vg-1.76.1-SUBCHAIN-SCORE-SAMPLENAME/vg
S=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$1"); K=$2/$S; O=$3; G=graphs/mc/mcdef
SEX=$(awk -F'\t' -v s="$S" '$1==s{print $3}' "$4")
case $SEX in male) HALF="--half-cov-contig chrX --half-cov-contig chrY --half-cov-num-haps 1";; female) HALF="";; *) echo "FATAL: $S has sex '$SEX' in $4"; exit 1;; esac
[ -n "$S" ] && [ -s $K.kff ] && [ -s $K.hist ] || { echo "FATAL: no sample $SLURM_ARRAY_TASK_ID or no $K.kff/.hist"; exit 1; }
COV=$(awk '$1<=1000{h[$1]=$2; c[n++]=$1} END{v=c[0]; for(i=1;i<n && h[c[i]]<h[v];i++) v=c[i]
  p=v; for(i=0;i<n;i++) if(c[i]>v && h[c[i]]>h[p]) p=c[i]
  if(p>=c[n-1] || v>0.5*p){print "FATAL coverage valley "v" peak "p > "/dev/stderr"; exit 1} print p}' $K.hist)
date '+%F %T start'; echo "$S coverage $COV, sex $SEX"
$VG haplotypes -i $G.hapl -d $G.dist -k $K.kff --preset diploid --diploid-sampling $HALF --sample-name $S --coverage $COV -t $SLURM_CPUS_PER_TASK -v 1 -g $O/$S.gbz $G.gbz
$VG gbwt -Z $O/$S.gbz -o $O/$S.gbwt.ref
$VG gbwt -R mm10 -o $O/$S.gbwt.tmp $O/$S.gbwt.ref
rm $O/$S.gbwt.ref
s=$($VG gbwt -S -L $O/$S.gbwt.tmp | tr -d " " | sort -u | tr "\n" " ")
echo "samples in the GBWT: $s"
[ "$s" = "$S " ] || { echo "FATAL: GBWT samples are $s, not $S"; exit 1; }
mv $O/$S.gbwt.tmp $O/$S.gbwt; rm $O/$S.gbz
date '+%F %T end'
