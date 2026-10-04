#!/bin/bash
# Submit PGGB mm10-as-B scoring for strains with no output and no queued task, under the 96 submit limit.
cd /lustre/isaac24/proj/UTHSC0007/guarracino/t2t-mouse/vg-haplotypes
K=$PWD/kmc; export EMIT=mhaESC,mm10,DBA2J RK=$K/B.kff BK=$K/R.mm10.kff
P=$(for c in $(cut -f1 chroms20.tsv); do [ $c = chr1 ] && echo $PWD/chr1/chr1.cut || echo $PWD/$c/$c; done | tr "\n" " ")
while true; do
  q=$(squeue -u $USER -h -r -n mm10bp -o "%K" | sort -u)
  todo=$(awk -v q=" $(echo $q) " '{ if (index(q, " " NR " ") == 0) print NR "\t" $1 }' strains.txt | while IFS=$'\t' read i s; do [ -s mm10b/scores.pggbcut.$s.tsv ] || echo $i; done)
  [ -z "$todo" ] && [ -z "$q" ] && { echo "$(date "+%F %T") all done"; break; }
  room=$((90 - $(squeue -u $USER -h -r | wc -l)))
  if [ -n "$todo" ] && [ $room -gt 0 ]; then
    L=$(echo "$todo" | head -$room | paste -sd,)
    sbatch -A ACF-UTHSC0007 -p campus -q campus -c 4 --mem=4G -t 8:00:00 --array=$L -J mm10bp -o mm10b/pggb_%a.log --export=ALL scripts/score.sh strains.txt kff mm10b/scores.pggbcut.%s.tsv $P
    echo "$(date "+%F %T") submitted $L"
  fi
  sleep 300
done
