#!/bin/bash
# Submit runs in batches of 48: get, then align per task.
# Usage: rna_batches.sh [first_row|pass2] [get_job get_first_row]: first submits the align of that get job; pass2 runs only the second pass.
# The second pass redoes failed runs.
cd /lustre/isaac24/proj/UTHSC0007/guarracino/t2t-mouse/vg-haplotypes/cis_eqtl/rna
N=$(($(wc -l < rna_runs.tsv) - 1))
A="$PWD/rna_runs.tsv $PWD $PWD/../gatk/founder.vcf.gz $PWD/rna_roi.bed"
wait_q() { while [ $(squeue -u $USER -h -r -n rnaget,rna | wc -l) -gt $1 ] || [ $(squeue -u $USER -h -r | wc -l) -gt $((48 + $1)) ]; do sleep 120; done; }   # own jobs; 96 submit limit
align() {                                                                 # dependency only while get is queued
  local d=""
  squeue -h -j $1 2>/dev/null | grep -q . && d="--dependency=aftercorr:$1 --kill-on-invalid-dep=yes"
  sbatch --parsable -A ACF-UTHSC0007 -p campus -q campus -c 12 --mem=45G -t 8:00:00 --array=$2-$3 $d -J rna -o log_%a.txt ../scripts/rna_align.sh align $A
}
batch() {
  local s=$1 e=$(($1 + 47 < N ? $1 + 47 : N)) j k
  j=$(sbatch --parsable -A ACF-UTHSC0007 -p campus -q campus -c 1 --mem=2G -t 12:00:00 --array=$s-$e -J rnaget -o get_%a.txt ../scripts/rna_align.sh get $A)
  wait_q 48                                                               # align needs 48 free slots
  k=$(align $j $s $e)
  echo "$(date '+%F %T') batch $s-$e get $j align $k"
}
[ -n "${2:-}" ] && { wait_q 48; echo "$(date '+%F %T') align of get $2: $(align $2 $3 $(($3 + 47 < N ? $3 + 47 : N)))"; }
[ "${1:-}" = pass2 ] || for s in $(seq ${1:-1} 48 $N); do wait_q 48; batch $s; sleep 60; done
wait_q 0                                                                  # never overlap rows in flight
for s in $(seq 1 48 $N); do wait_q 48; batch $s; sleep 60; done
echo "$(date '+%F %T') all batches submitted"
