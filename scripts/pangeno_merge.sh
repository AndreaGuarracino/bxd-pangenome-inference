#!/usr/bin/env bash
# The strains' GBWTs merged with the founders' GBWT onto the MC founder graph (same nodes), one GBZ, then vg deconstruct on mm10. Run from $dir_base/vg-haplotypes.
# Usage: pangeno_merge.sh <strains.txt> <gbwt_dir> <out_prefix>
# Checks: every strain has its GBWT; samples and records are logged.
set -euxo pipefail
VG=/lustre/isaac24/proj/UTHSC0007/guarracino/tools/vg-1.76.1-SUBCHAIN-SCORE-SAMPLENAME/vg; BG=/lustre/isaac24/proj/UTHSC0007/guarracino/condatools/pggb/0.7.4/bin/bgzip
L=$1; D=$2; O=$3; G=graphs/mc/mcdef.gbz; T=${SLURM_CPUS_PER_TASK}
date '+%F %T start'
$VG gbwt -Z $G -o $D/founders.gbwt
F=(); while read s; do [ -s $D/$s.gbwt ] || { echo "FATAL: no $D/$s.gbwt"; exit 1; }; F+=($D/$s.gbwt); done < $L
echo "strains ${#F[@]}"
$VG gbwt -p -x $G -m -o $O.gbwt $D/founders.gbwt "${F[@]}"
$VG gbwt -x $G -g $O.gbz $O.gbwt
echo "samples: $($VG gbwt -S $O.gbwt)"; $VG paths -M -x $O.gbz | awk 'NR>1{print $3}' | sort | uniq -c | sort -k1nr > $O.paths_per_sample.txt
$VG deconstruct -P mm10 -t $T $O.gbz | $BG -l 9 -@ 4 > $O.vcf.gz
echo "records $(zcat $O.vcf.gz | grep -vc '^#')"
date '+%F %T end'
