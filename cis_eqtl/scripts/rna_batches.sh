#!/bin/bash
# Submit all runs in batches of 48: get, then align per task.
cd /lustre/isaac24/proj/UTHSC0007/guarracino/t2t-mouse/vg-haplotypes/cis_eqtl/rna
N=$(($(wc -l < rna_runs.tsv) - 1))
A="$PWD/rna_runs.tsv $PWD $PWD/../gatk/founder.vcf.gz $PWD/rna_roi.bed"
for s in $(seq 1 48 $N) $(seq 1 48 $N); do                  # second pass redoes failed runs
  e=$((s + 47 < N ? s + 47 : N))
  while [ $(squeue -u $USER -h | wc -l) -gt 0 ]; do sleep 120; done
  j=$(sbatch --parsable -A ACF-UTHSC0007 -p campus -q campus -c 1 --mem=2G -t 12:00:00 --array=$s-$e -J rnaget -o get_%a.txt ../scripts/rna_align.sh get $A)
  k=$(sbatch --parsable -A ACF-UTHSC0007 -p campus -q campus -c 12 --mem=45G -t 8:00:00 --array=$s-$e --dependency=aftercorr:$j --kill-on-invalid-dep=yes -J rna -o log_%a.txt ../scripts/rna_align.sh align $A)
  echo "$(date '+%F %T') batch $s-$e get $j align $k"
  sleep 60
done
echo "$(date '+%F %T') all batches submitted"
