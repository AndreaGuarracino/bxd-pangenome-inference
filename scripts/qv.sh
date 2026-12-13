#!/bin/bash
# Merqury-style QV of assembly sequences against short reads, k = 21, KMC (scratch dir X).
# Usage: qv.sh reads <db> <i> <bam glob>   (BAM i of the glob to FASTQ, then KMC -> <db><i>; KMC -fbam ran at 3% in 38 min)
#        qv.sh union <db>                 (<db>1 + <db>2 -> <db>)
#        qv.sh asm <db> <name> <fasta> <seq-name regex>   (-> line "<name> vs <db> ... QV")
# QV = -10 log10(1 - (1 - E/T)^(1/21)), E = assembly k-mer occurrences absent from the reads, T = all assembly k-mer occurrences
set -euxo pipefail
X=/lustre/isaac24/scratch/aguarra1/tmp/bxd-typer/qv; mkdir -p $X; cd $X
CT=/lustre/isaac24/proj/UTHSC0007/guarracino/condatools; KMC=$CT/kmc/3.2.4/bin/kmc; KT=${KMC}_tools; ST=$CT/pggb/0.7.4/bin/samtools
export TMPDIR=$X/tmp.$SLURM_JOB_ID; mkdir -p $TMPDIR; trap 'rm -rf $TMPDIR' EXIT
T=$SLURM_CPUS_PER_TASK; date '+%F %T %Z start'
case $1 in
reads)
  b=$(ls $4 | sed -n ${3}p); echo $b; [ -s "$b" ] || { echo "FATAL: no BAM $3 for $4"; exit 1; }
  $ST fastq -@ $T -F 0x900 -n $b > $TMPDIR/r.fq
  $KMC -k21 -ci1 -cs255 -m100 -t$T $TMPDIR/r.fq $2$3 $TMPDIR | tee $2$3.kmc.log
  [ -s $2$3.kmc_suf ] || { echo "FATAL: no read k-mers"; exit 1; } ;;
union)
  $KT -t$T simple ${2}1 ${2}2 union $2 -cs255
  [ -s $2.kmc_suf ] || { echo "FATAL: no union"; exit 1; } ;;
asm)
  db=$2; n=$3; f=$4
  $ST faidx $f $(cut -f1 $f.fai | grep -E "$5") > $TMPDIR/$n.fa
  grep ">" $TMPDIR/$n.fa | tr '\n' ' '; echo
  $KMC -k21 -fm -ci1 -cs4000000000 -m60 -t$T $TMPDIR/$n.fa $n.$db $TMPDIR | tee $n.$db.kmc.log
  $KT -t$T simple $n.$db -ci1 -cx4000000000 $db -ci1 kmers_subtract $n.$db.only
  $KT transform $n.$db.only dump $TMPDIR/only.txt
  python3 - $n $db $TMPDIR/only.txt <<'P'
import sys, math, re
n, db, f = sys.argv[1:]
log = open(f"{n}.{db}.kmc.log").read()
T = int(re.search(r"Total no\. of k-mers\s*:\s*(\d+)", log).group(1))
U = int(re.search(r"No\. of unique counted k-mers\s*:\s*(\d+)", log).group(1))
E = e = 0
for l in open(f):
    e += 1; E += int(l.split("\t")[1])
if T <= 0 or E > T: sys.exit(f"FATAL: {n} T={T} E={E}")
qv = -10 * math.log10(1 - (1 - E / T) ** (1 / 21)) if E else float("inf")
print(f"{n}\tvs {db}\ttotal_kmers {T}\tdistinct {U}\tabsent_from_reads_occ {E}\tabsent_distinct {e}\tQV {qv:.2f}")
P
  rm -f $n.$db.kmc_pre $n.$db.kmc_suf ;;
*) echo "FATAL: mode $1"; exit 1 ;;
esac
date '+%F %T %Z end'
