#!/bin/bash
cd /lustre/isaac24/proj/UTHSC0007/guarracino/t2t-mouse/vg-haplotypes
K=$PWD/kmc; export VG=/lustre/isaac24/proj/UTHSC0007/guarracino/tools/vg-1.76.1-SUBCHAIN-SCORE-MULTIB/vg RK=$K/B.kff BK=$K/R.mm10.kff EMIT="mhaESC,mm10&mhaESC,DBA2J"
for r in 1-90 91-143; do
  while [ $(squeue -u $USER -h -r | wc -l) -gt $([ $r = 1-90 ] && echo 0 || echo 43) ]; do sleep 120; done
  sbatch -A ACF-UTHSC0007 -p campus -q campus -c 4 --mem=24G -t 3:00:00 --array=$r -J mbint -o mbint/score_%a.log --export=ALL scripts/score.sh strains.txt kff mbint/scores.mcdef.%s.tsv $PWD/mcdef/mcdef
  echo "$(date '+%F %T') submitted $r"
done
