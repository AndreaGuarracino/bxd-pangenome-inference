#!/usr/bin/env bash
# Minigraph-Cactus graph of mm10, mhaESC, DBA2J.
# Usage: sbatch -c 48 mc.sh <out_dir> <out_name> <reference>
set -euo pipefail
d=/lustre/isaac24/proj/UTHSC0007/guarracino
mc=$d/t2t-mouse/mc; a=$d/t2t-mouse/assemblies
SIF=$d/tools/cactus_3.3.0.sif
O=$mc/$1; N=$2; R=$3; T=$SLURM_CPUS_PER_TASK
export TMPDIR=/tmp OMP_NUM_THREADS=$T PATH=$d/condatools/pggb/0.7.4/bin:$PATH
# cactus adds its own prefix: strip PanSN
mkdir -p $mc/seq
if [ ! -s $mc/seq/DBA2J.fa.gz.fai ]; then
  zcat $a/mhaESC.C57BL_6.fa.gz | sed "s/^>mhaESC#1#/>/" | bgzip -l 9 -@ $T > $mc/seq/mhaESC.fa.gz
  zcat $a/DBA_2J.HiFiONTHiC.hifiasm024.OurHiFi.ul35kb/DBA_2J.HiFiONTHiC.hifiasm024.OurHiFi.ul35kb.hic.p_ctg.curated.fa.gz | sed "s/^>DBA2J#1#/>/" | bgzip -l 9 -@ $T > $mc/seq/DBA2J.fa.gz
  cp $a/mm10.fa.gz $mc/seq/mm10.fa.gz
  for f in $mc/seq/*.fa.gz; do samtools faidx $f; echo "$(basename $f): $(head -1 $f.fai | cut -f1)"; done
fi
printf "%s\t$mc/seq/%s.fa.gz\n" mm10 mm10 mhaESC mhaESC DBA2J DBA2J > $mc/seqfile.$N.txt
JS=$mc/jobstore_$N; RS=""; [ -d $JS ] && RS=--restart
\time -v apptainer exec -B /lustre,/tmp $SIF cactus-pangenome $RS $JS $mc/seqfile.$N.txt \
  --outDir $O --outName $N --reference $R --gbz clip full --gfa clip --giraffe clip --haplo \
  --vcf clip --vcfReference $R --maxCores $T --indexCores $T --mapCores 8 --consCores 8 \
  --binariesMode local --workDir $TMPDIR --logFile $mc/cactus.$N.log
for x in gbz dist hapl; do test -s $O/$N.$x || { echo "FATAL: missing $O/$N.$x"; exit 1; }; done
ls -la $O
