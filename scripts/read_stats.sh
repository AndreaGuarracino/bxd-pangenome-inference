#!/bin/bash
# Per-file read statistics of the DBA/2J long reads (user 2026-12-12: choose reads of one mouse for the reassembly).
# Usage: read_stats.sh <files.txt> <index 1-based> <outdir>; writes <outdir>/<index>.tsv: file, mouse, reads, bases, N50, bases in reads >= 10 kb
set -euxo pipefail
NQ=/lustre/isaac24/proj/UTHSC0007/guarracino/condatools/nanoq/0.10.0/bin/nanoq
f=$(sed -n "${2}p" "$1"); [ -s "$f" ] || { echo "FATAL: no file at line $2"; exit 1; }
mouse=$(echo "$f" | grep -oE '/(494F|496M|1908M)/|TBG.4829' | tr -d / | head -1); [ -n "$mouse" ] || { echo "FATAL: no mouse in $f"; exit 1; }
echo "$(date '+%F %T') start $f mouse $mouse"
# nanoq -s -f prints: reads bases N50 longest shortest mean median meanQ medianQ (known answer: one 10-bp read gives "1 10 10 ...")
[ "$(printf '@r\nACGTACGTAC\n+\nIIIIIIIIII\n' | $NQ -s -f | cut -d' ' -f1-3)" = "1 10 10" ] || { echo "FATAL: nanoq output format changed"; exit 1; }
read -r n b n50 _ < <($NQ -i "$f" -s -f)
b10=$($NQ -i "$f" -l 10000 -s -f | cut -d' ' -f2)
[ "$n" -gt 0 ] && [ "$b" -ge "$b10" ] || { echo "FATAL: reads $n bases $b b10 $b10"; exit 1; }
printf "%s\t%s\t%s\t%s\t%s\t%s\n" "$f" "$mouse" "$n" "$b" "$n50" "$b10" > "$3/$2.tsv"
echo "$(date '+%F %T') end reads $n bases $b N50 $n50 bases_ge10kb $b10"
