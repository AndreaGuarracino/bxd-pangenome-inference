#!/bin/bash
# Submit runs in batches of 48: get, then align per task.
# Usage: rna_batches.sh [first_row]; the second pass redoes failed runs.
cd /lustre/isaac24/proj/UTHSC0007/guarracino/t2t-mouse/vg-haplotypes/cis_eqtl/rna
N=$(($(wc -l < rna_runs.tsv) - 1))
A="$PWD/rna_runs.tsv $PWD $PWD/../gatk/founder.vcf.gz $PWD/rna_roi.bed"
wait_q() { while [ $(squeue -u $USER -h -r | wc -l) -gt $1 ]; do sleep 120; done; }
batch() {
  local s=$1 e=$(($1 + 47 < N ? $1 + 47 : N)) j k
  j=$(sbatch --parsable -A ACF-UTHSC0007 -p campus -q campus -c 1 --mem=2G -t 12:00:00 --array=$s-$e -J rnaget -o get_%a.txt ../scripts/rna_align.sh get $A)
  k=$(sbatch --parsable -A ACF-UTHSC0007 -p campus -q campus -c 12 --mem=45G -t 8:00:00 --array=$s-$e --dependency=aftercorr:$j --kill-on-invalid-dep=yes -J rna -o log_%a.txt ../scripts/rna_align.sh align $A)
  echo "$(date '+%F %T') batch $s-$e get $j align $k"
}
for s in $(seq ${1:-1} 48 $N); do wait_q 48; batch $s; sleep 60; done     # 96 submit limit
wait_q 0                                                                  # never overlap rows in flight
for s in $(seq 1 48 $N); do wait_q 48; batch $s; sleep 60; done
echo "$(date '+%F %T') all batches submitted"
