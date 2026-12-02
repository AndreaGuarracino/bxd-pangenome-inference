#!/usr/bin/env bash
# driver: diploid strain paths in batches of 50 (the QOS allows 56 jobs per user), then merge, chrY by inheritance, deconstruct
set -euxo pipefail
cd /lustre/isaac24/proj/UTHSC0007/guarracino/t2t-mouse/vg-haplotypes
VG=/lustre/isaac24/proj/UTHSC0007/guarracino/tools/vg-1.76.1-SUBCHAIN-SCORE-SAMPLENAME/vg; BG=/lustre/isaac24/proj/UTHSC0007/guarracino/condatools/pggb/0.7.4/bin/bgzip
W=/lustre/isaac24/scratch/aguarra1/tmp/bxd-typer/samp2; T=/lustre/isaac24/scratch/aguarra1/tmp/bxd-typer/ygfa; mkdir -p $W pangeno/graph/logs
A="-A ACF-UTHSC0007 -p short -q short -c 8 --mem=64G -t 2:00:00"
for r in 1-50 51-100 101-150; do
  sbatch --wait $A --array=$r -J pd152 -o pangeno/graph/logs/pd152_%a.log scripts/pangeno_paths.sh smoothing/s152b/strains150.txt kmers/strains $W pangeno/samp/chry.tsv
done
sbatch --wait $A --array=1-2 -J pdbam -o pangeno/graph/logs/pdbam_%a.log scripts/pangeno_paths.sh pangeno/samp/strains_bam2.txt kmers/bam_route $W pangeno/samp/chry.tsv
ls $W/*.gbwt | wc -l
sbatch --wait -A ACF-UTHSC0007 -p campus-bigmem -q campus-bigmem -c 16 --mem=300G -t 24:00:00 -J mergeD -o pangeno/graph/logs/merge.log scripts/pangeno_merge.sh pangeno/samp/strains152.txt $W $W/bxd152d
sbatch --wait -A ACF-UTHSC0007 -p campus-bigmem -q campus-bigmem -c 16 --mem=300G -t 24:00:00 -J graphY -o pangeno/graph/logs/graphY.log --wrap "set -euxo pipefail; $VG convert -f $W/bxd152d.gbz > $T/bxd152d.gfa; python3 scripts/pangeno_y.py pangeno/samp/chry.tsv pangeno/samp/strains152.txt < $T/bxd152d.gfa > $T/bxd152dy.gfa; $VG gbwt -G $T/bxd152dy.gfa --gbz-format -g pangeno/graph/bxd152.gbz; $VG paths -M -x pangeno/graph/bxd152.gbz | cut -f3,5 | sort | uniq -c > pangeno/graph/bxd152.paths_per_sample.txt; $VG deconstruct -P mm10 -t 16 pangeno/graph/bxd152.gbz | $BG -l 9 -@ 4 > pangeno/graph/bxd152.vcf.gz"
date '+%F %T driver end'
