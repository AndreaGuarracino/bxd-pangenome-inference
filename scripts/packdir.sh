#!/usr/bin/env bash
# Compress every file of one directory, verified against the source.
# Usage: packdir.sh <src_dir> <dst_dir> [skip_regex]
set -euo pipefail
S=$1; O=$2; K=${3:-^$}; T=$SLURM_CPUS_PER_TASK
B=/lustre/isaac24/proj/UTHSC0007/guarracino/condatools/pggb/0.7.4/bin
mkdir -p $O; n=0
for f in $S/*; do
  b=$(basename $f); [[ $b =~ $K ]] && { echo "skip $b"; continue; }
  if [ -d $f ]; then tar cf - -C $S $b | pigz -9 -p $T > $O/$b.tar.gz; tar tzf $O/$b.tar.gz > /dev/null
  else case $b in
    *.gfa) zstd -19 -T$T -q -c $f > $O/$b.zst; zstd -dcq $O/$b.zst | cmp - $f ;;
    *.gfa.gz) zcat $f | zstd -19 -T$T -q > $O/${b%.gz}.zst; zstd -dcq $O/${b%.gz}.zst | cmp - <(zcat $f) ;;
    *.paf) $B/bgzip -l 9 -@ $T -c $f > $O/$b.gz; zcat $O/$b.gz | cmp - $f ;;
    *.fa.gz|*.vcf.gz) zcat $f | $B/bgzip -l 9 -@ $T > $O/$b; zcat $O/$b | cmp - <(zcat $f)
      case $b in *.fa.gz) $B/samtools faidx $O/$b ;; *) $B/tabix -p vcf $O/$b ;; esac ;;
    *.fai|*.gzi|*.tbi) ;;
    *.gz|*.png) cp $f $O/$b; cmp $O/$b $f ;;
    *) pigz -9 -p $T -c $f > $O/$b.gz; pigz -dc $O/$b.gz | cmp - $f ;;
  esac; fi
  n=$((n+1)); echo "ok $b"
done
echo "packed $n entries of $S"; md5sum $O/* > $O.md5.txt
