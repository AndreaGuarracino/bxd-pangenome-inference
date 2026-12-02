#!/usr/bin/env bash
# driver: diploid strain paths in batches of 50 (the QOS allows 56 jobs per user); merge and chrY by inheritance follow as their own jobs (code.md)
set -euxo pipefail
cd /lustre/isaac24/proj/UTHSC0007/guarracino/t2t-mouse/vg-haplotypes
W=/lustre/isaac24/scratch/aguarra1/tmp/bxd-typer/samp2; mkdir -p $W pangeno/graph/logs
A="-A ACF-UTHSC0007 -p short -q short -c 8 --mem=64G -t 2:00:00"
for r in 1-50 51-100 101-150; do
  sbatch --wait $A --array=$r -J pd152 -o pangeno/graph/logs/pd152_%a.log scripts/pangeno_paths.sh smoothing/s152b/strains150.txt kmers/strains $W pangeno/samp/chry.tsv
done
sbatch --wait $A --array=1-2 -J pdbam -o pangeno/graph/logs/pdbam_%a.log scripts/pangeno_paths.sh pangeno/samp/strains_bam2.txt kmers/bam_route $W pangeno/samp/chry.tsv
ls $W/*.gbwt | wc -l
date '+%F %T driver end'
