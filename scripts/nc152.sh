#!/usr/bin/env bash
# node coverage of BXD44_RwwJ and BXD90_RwwJ: pangosity p1 median (BXD1_TyJ as control), the 152-sample matrix, arm3_seg.py on 152 columns
set -euxo pipefail
cd /lustre/isaac24/proj/UTHSC0007/guarracino/t2t-mouse/vg-haplotypes
D=/lustre/isaac24/proj/UTHSC0007/guarracino/t2t-mouse; n=mm10+C57BL_6+DBA_2J.p98.s10k; W=/lustre/isaac24/scratch/aguarra1/tmp/bxd-typer/pang2; mkdir -p $W
CT=/lustre/isaac24/proj/UTHSC0007/guarracino/condatools; PANGOSITY=/lustre/isaac24/proj/UTHSC0007/guarracino/tools/pangosity/target/release/pangosity
for s in BXD1_TyJ BXD44_RwwJ BXD90_RwwJ; do printf "%s\t%s\n" $s $D/gafpack/$n/$s.pack.gz; done > $W/3samples.pack-list.tsv
$PANGOSITY --sample-table $W/3samples.pack-list.tsv -p 1 --norm-method median -b $W/3samples.p1.median.bimbam -t 16
pigz -9 -f $W/3samples.p1.median.bimbam
# control: BXD1_TyJ identical to its column in the 143-sample matrix (field 4 + 63 = 67 counting node, A, T first)
a=$(zcat inputs/node_coverage/143samples.p1.median.bimbam.gz | cut -d, -f66 | md5sum); b=$(zcat $W/3samples.p1.median.bimbam.gz | cut -d, -f4 | md5sum)
echo "BXD1_TyJ control: $a vs $b"; [ "$a" = "$b" ] || { echo "FATAL: BXD1_TyJ control column differs"; exit 1; }
cd inputs/node_coverage
cmp <(zcat 150samples.p1.median.bimbam.gz | cut -d, -f1-3) <(zcat $W/3samples.p1.median.bimbam.gz | cut -d, -f1-3) && echo "node, A, T identical"
paste -d, <(zcat 150samples.p1.median.bimbam.gz) <(zcat $W/3samples.p1.median.bimbam.gz | cut -d, -f5-6) | pigz -9 -p 8 > 152samples.p1.median.bimbam.gz
{ cat 150samples.pack-list.tsv; tail -n +2 $W/3samples.pack-list.tsv; } > 152samples.pack-list.tsv
zcat 152samples.p1.median.bimbam.gz | awk -F, 'NR==1{print "fields", NF} END{print "rows", NR}'
cd ../..
NUMBA_CACHE_DIR=/lustre/isaac24/scratch/aguarra1/tmp/bxd-typer/numba $CT/node_coverage/py3.12-numba0.66.0/bin/python scripts/arm3_seg.py inputs/node_coverage/1_genotype.py inputs/node_coverage/152samples.p1.median.bimbam.gz inputs/node_coverage/meta_mm10.tsv inputs/node_coverage/152samples.pack-list.tsv /lustre/isaac24/scratch/aguarra1/tmp/bxd-typer/nodecov152 0.1 1e-6 1000000
N0=/lustre/isaac24/scratch/aguarra1/tmp/bxd-typer/nodecov150; N1=/lustre/isaac24/scratch/aguarra1/tmp/bxd-typer/nodecov152; k=0
for f in $N0/nodecov.*.seg.tsv; do cmp -s $f $N1/$(basename $f) || { echo "DIFF $(basename $f)"; k=$((k+1)); }; done
echo "the 150 differing: $k"; ls $N1/nodecov.BXD44_RwwJ.seg.tsv $N1/nodecov.BXD90_RwwJ.seg.tsv
date '+%F %T end'
