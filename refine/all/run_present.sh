#!/usr/bin/env bash
# One strain: its KFF k-mers among the diagnostic ones.
set -euo pipefail
out=/lustre/isaac24/proj/UTHSC0007/guarracino/t2t-mouse/vg-haplotypes
KB=/lustre/isaac24/proj/UTHSC0007/guarracino/condatools/kmc/3.2.4/bin
cd $out/refine/all; mkdir -p present
export TMPDIR=/tmp/present.$SLURM_JOB_ID.$SLURM_ARRAY_TASK_ID; mkdir -p $TMPDIR; trap 'rm -rf $TMPDIR' EXIT
# two strains per task: lines i and i+72 (campus allows 96 submitted)
for i in $SLURM_ARRAY_TASK_ID $((SLURM_ARRAY_TASK_ID + 72)); do
  q=$(sed -n "${i}p" strains.txt); [ -n "$q" ] || continue
  [ -s present/$q.txt ] && { echo "skip $q"; continue; }
  $KB/kmc_tools -t$SLURM_CPUS_PER_TASK -hp simple $out/kff/$q.kff -ci2 diag intersect $TMPDIR/p
  $KB/kmc_tools -hp transform $TMPDIR/p dump present/$q.txt.tmp && mv present/$q.txt.tmp present/$q.txt
  echo "$q present $(wc -l < present/$q.txt)"
done
