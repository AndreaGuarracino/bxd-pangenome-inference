#!/usr/bin/env bash
# One strain: KMC histogram and KFF.
# Usage: sbatch --array=1-96%48 -c 14 kmc.sh <list: name TAB r1,r2> <out_dir>
set -euo pipefail
KMC=/lustre/isaac24/proj/UTHSC0007/guarracino/condatools/kmc/3.2.4/bin/kmc
KT=${KMC}_tools
T=$SLURM_CPUS_PER_TASK
read -r name reads < <(sed -n "${SLURM_ARRAY_TASK_ID}p" "$1") || { echo "FATAL: no line $SLURM_ARRAY_TASK_ID in $1"; exit 1; }
o=$2/$name
[ -s $o.kff ] && [ -s $o.hist ] && { echo "skip $name"; exit 0; }
# per-task TMPDIR: shared /tmp corrupts KMC
export TMPDIR=/tmp/kmc.$SLURM_JOB_ID.$SLURM_ARRAY_TASK_ID
mkdir -p $TMPDIR; trap 'rm -rf $TMPDIR' EXIT
tr , '\n' <<< "$reads" > $TMPDIR/files
# -m below allocation: KMC overshoots it
$KMC -k29 -m$(( T * 38 / 10 * 3 / 4 )) -t$T -ci2 -cs255 -hp @$TMPDIR/files $o.k29 $TMPDIR
$KT transform $o.k29 histogram $o.hist -cx1000
# reduce, never compact: compact zeroes counts
$KT -t$T transform $o.k29 reduce $o -ci2 -cs255 -okff
rm -f $o.k29.kmc_pre $o.k29.kmc_suf
test -s $o.kff && test -s $o.hist || { echo "FATAL: empty kff or hist for $name"; exit 1; }
ls -la $o.kff
