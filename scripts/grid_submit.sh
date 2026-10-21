#!/usr/bin/env bash
# Smoothing grid and joint HMM on 4 arms, then scores on the fixed truth.
# Usage: bash scripts/grid_submit.sh   (from $out; needs fixed truth and BC-BXD windows in grid/)
set -euo pipefail
cd /lustre/isaac24/proj/UTHSC0007/guarracino/t2t-mouse/vg-haplotypes
A="-A ACF-UTHSC0007 -p campus -q campus"
mkdir -p grid/logs
declare -A TAG=([mm10mc]=mcdef [mm10pg]=pggbcut [mc]=mcdef [pg]=pggbcut) DIR=([mm10mc]=mm10b [mm10pg]=mm10b [mc]=. [pg]=.)
ls mm10b/scores.mcdef.*.tsv | sed 's|.*/scores.mcdef.||;s|.tsv$||' > grid/strains.txt
split -l 11 -d -a 2 grid/strains.txt grid/part.
n=$(ls grid/part.* | wc -l); echo "strains $(wc -l < grid/strains.txt), parts $n"
deps=""
for a in mm10mc mm10pg mc pg; do
  t=${TAG[$a]}; d=${DIR[$a]}; c=$t/$t.coords.tsv
  b=$(sbatch --parsable $A -c 12 -t 6:00:00 -J bl_$a -o grid/logs/bl_$a.log --wrap "python3 scripts/smooth_grid.py bl $t $c grid/bl.$a.json.gz $d/scores.$t.*.tsv")
  g=$(sbatch --parsable $A -c 4 -t 12:00:00 -J grid_$a -o grid/logs/grid_$a.%a.log --array=0-$((n-1)) --dependency=afterok:$b \
      --wrap "p=\$(printf grid/part.%02d \$SLURM_ARRAY_TASK_ID); python3 scripts/smooth_grid.py grid $t $c grid/bl.$a.json.gz grid/$a \$(sed 's|^|$d/scores.$t.|;s|\$|.tsv|' \$p)")
  echo "$a: bl $b grid $g"; deps="$deps:$b"
done
for set in 2 4; do
  ARMS="MCmm10=mcdef:mcdef/mcdef.coords.tsv:mm10b:grid/bl.mm10mc.json.gz PGGBmm10=pggbcut:pggbcut/pggbcut.coords.tsv:mm10b:grid/bl.mm10pg.json.gz"
  [ $set = 4 ] && ARMS="$ARMS MC=mcdef:mcdef/mcdef.coords.tsv:.:grid/bl.mc.json.gz PGGB=pggbcut:pggbcut/pggbcut.coords.tsv:.:grid/bl.pg.json.gz"
  j=$(sbatch --parsable $A -c 8 -t 12:00:00 -J joint$set -o grid/logs/joint$set.%a.log --array=0-$((n-1)) --dependency=afterok$deps \
      --wrap "p=\$(printf grid/part.%02d \$SLURM_ARRAY_TASK_ID); python3 scripts/smooth_grid.py joint grid/joint$set \$(paste -sd, \$p) $ARMS")
  echo "joint$set: $j"
done
