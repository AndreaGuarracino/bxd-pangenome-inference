#!/usr/bin/env bash
# Delly SV calls for one 10x BAM and one chromosome, mm10.
# Usage: sbatch --array=1-(BAMs x chroms) delly_call.sh <bams.txt> <out_dir> <chroms.txt>
# Task t: BAM line (t-1)/n+1, chromosome line (t-1)%n+1; other contigs excluded with -x.
set -euo pipefail
DELLY=/lustre/isaac24/proj/UTHSC0007/guarracino/condatools/delly/2.7.0/bin/delly
module load bcftools >/dev/null 2>&1; BCF=bcftools
REF=/lustre/isaac24/proj/UTHSC0007/UCSC_Mouse_reference/refdata-UCSC_mm10/fasta/genome.fa
n=$(wc -l < $3); t=$SLURM_ARRAY_TASK_ID
bam=$(sed -n "$(( (t - 1) / n + 1 ))p" $1); chr=$(sed -n "$(( (t - 1) % n + 1 ))p" $3)
[ -s "$bam" ] && [ -n "$chr" ] || { echo "FATAL: no BAM or chromosome for task $t"; exit 1; }
lib=$(basename $bam _phased_possorted_bam.bam); mkdir -p $2; o=$2/$lib.$chr
awk -v c=$chr '$1 != c {print $1"\t0\t"$2}' $REF.fai > $o.excl
[ $(wc -l < $o.excl) -eq $(( $(wc -l < $REF.fai) - 1 )) ] || { echo "FATAL: $chr not once in $REF.fai"; exit 1; }
/usr/bin/time -v $DELLY sr -h ${SLURM_CPUS_PER_TASK:-4} -x $o.excl -g $REF -o $o.bcf $bam > $o.log 2> $o.err
$BCF index -f $o.bcf
echo "$lib $chr: $($BCF query -f '.\n' $o.bcf | wc -l) records; PASS by type: $($BCF query -i 'FILTER="PASS"' -f '%INFO/SVTYPE\n' $o.bcf | sort | uniq -c | tr '\n' ' ')"
grep -E "Elapsed|Maximum resident" $o.err
