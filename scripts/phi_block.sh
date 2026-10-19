#!/usr/bin/env bash
# PHI on one block of a chromosome (B = mm10 graph), then B/D segments on mm10.
# Usage: sbatch --array=1-N phi_block.sh <blocks.tsv: chrom start end> <strain> <fraction>
set -euo pipefail
out=/lustre/isaac24/proj/UTHSC0007/guarracino/t2t-mouse/vg-haplotypes/phi
PHI=${PHI:-/lustre/isaac24/proj/UTHSC0007/guarracino/tools/PHI/PHI}   # PHI-gaps: missing path edges counted, not fatal
MM=/lustre/isaac24/proj/UTHSC0007/guarracino/condatools/minimap2/2.30/bin/minimap2
read -r c a b < <(sed -n "${SLURM_ARRAY_TASK_ID}p" $1) || { echo "FATAL: no line $SLURM_ARRAY_TASK_ID"; exit 1; }
q=$2; frac=$3; T=$SLURM_CPUS_PER_TASK; g=blocks/$c.$a.$b
module load gurobi/11.0.3 >/dev/null 2>&1
cd $out; mkdir -p blocks
test -s $c.nomhaESC.fwd.gfa || { echo "FATAL: no $c.nomhaESC.fwd.gfa"; exit 1; }
[ -s $g.gfa ] || python3 ../scripts/gfa_block.py $c.nomhaESC.fwd.gfa mm10 $a $b $g.gfa
/usr/bin/time -v $PHI -t $T -g $g.gfa -r reads.$q.$frac.fq.gz -o $g.$q.fa > $g.$q.log 2> $g.$q.err
grep -o "Recombination count: [0-9]*\|Peak RSS.*" $g.$q.err
python3 ../scripts/phi_bd.py $g.gfa $g.$q.fa $c 10000 $MM $T $g.$q.seg.tsv
