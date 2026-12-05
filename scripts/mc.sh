#!/usr/bin/env bash
# Minigraph-Cactus graph of mm10, a B assembly and our DBA/2J (DBA2J), with mm10 as reference; clipped and full (unclipped: all founder sequence) graphs.
# Usage: sbatch -c <cores> mc.sh <out_dir> <out_name> <reference> <B name> <B fasta.gz (PanSN or plain names)>
#   2026-08-24 graph (mcdef): B = mhaESC; 2026-12-04 (user: B = the C57BL/6J T2T of Keane, Nature Genetics, all founder sequence): B = C57BL6J_T2T
set -euxo pipefail
d=/lustre/isaac24/proj/UTHSC0007/guarracino
mc=$d/t2t-mouse/mc; a=$d/t2t-mouse/assemblies
SIF=$d/tools/cactus_3.3.0.sif
O=$mc/$1; N=$2; R=$3; BN=$4; BF=$5; T=$SLURM_CPUS_PER_TASK
export TMPDIR=/tmp OMP_NUM_THREADS=$T PATH=$d/condatools/pggb/0.7.4/bin:$PATH
mkdir -p $mc/seq
seq() {   # one input FASTA, sequence names without the PanSN prefix (cactus adds its own)
  [ -s $mc/seq/$1.fa.gz.fai ] && return 0
  zcat $2 | sed -E "s/^>[^#]+#[^#]+#/>/" | bgzip -l 9 -@ $T > $mc/seq/$1.fa.gz
  samtools faidx $mc/seq/$1.fa.gz
  echo "$1: $(grep -c . $mc/seq/$1.fa.gz.fai) sequences, $(awk '{s += $2} END {print s}' $mc/seq/$1.fa.gz.fai) bp, first $(head -1 $mc/seq/$1.fa.gz.fai | cut -f1)"
}
seq $BN $BF
seq DBA2J $a/DBA_2J.HiFiONTHiC.hifiasm024.OurHiFi.ul35kb/DBA_2J.HiFiONTHiC.hifiasm024.OurHiFi.ul35kb.hic.p_ctg.curated.fa.gz
[ -s $mc/seq/mm10.fa.gz.fai ] || { cp $a/mm10.fa.gz $mc/seq/mm10.fa.gz; samtools faidx $mc/seq/mm10.fa.gz; }
printf "%s\t$mc/seq/%s.fa.gz\n" mm10 mm10 $BN $BN DBA2J DBA2J > $mc/seqfile.$N.txt
cat $mc/seqfile.$N.txt
JS=$mc/jobstore_$N; RS=""; [ -d $JS ] && RS=--restart
\time -v apptainer exec -B /lustre,/tmp $SIF cactus-pangenome $RS $JS $mc/seqfile.$N.txt \
  --outDir $O --outName $N --reference $R --gbz clip full --gfa clip full --giraffe clip --haplo \
  --vcf clip --vcfReference $R --maxCores $T --indexCores $T --mapCores 8 --consCores 8 \
  --binariesMode local --workDir $TMPDIR --logFile $mc/cactus.$N.log
for x in gbz full.gbz gfa.gz full.gfa.gz dist hapl; do test -s $O/$N.$x || { echo "FATAL: missing $O/$N.$x"; exit 1; }; done
ls -la $O
