#!/usr/bin/env bash
# Forward chromosome graphs without mhaESC, for PHI blocks.
set -euo pipefail
out=/lustre/isaac24/proj/UTHSC0007/guarracino/t2t-mouse/vg-haplotypes/phi
cd $out
for c in "$@"; do (
  [ -s $c.nomhaESC.gfa ] || python3 ../scripts/gfa_chrom.py /lustre/isaac24/proj/UTHSC0007/guarracino/t2t-mouse/mc/out/mm10-B-D.gfa.gz mm10 $c $c.nomhaESC.gfa drop=mhaESC
  [ -s $c.nomhaESC.fwd.gfa ] || python3 ../scripts/gfa_forward.py $c.nomhaESC.gfa mm10 $c.nomhaESC.fwd.gfa ) &
done; wait
