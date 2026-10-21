#!/usr/bin/env bash
# Delly SV calls (DEL, INV, DUP, BND, INS) for one 10x BAM of a list, mm10.
# Usage: sbatch --array=1-N delly_call.sh <bams.txt> <out_dir>
set -euo pipefail
DELLY=/lustre/isaac24/proj/UTHSC0007/guarracino/condatools/delly/2.7.0/bin/delly
module load bcftools >/dev/null 2>&1; BCF=bcftools
REF=/lustre/isaac24/proj/UTHSC0007/UCSC_Mouse_reference/refdata-UCSC_mm10/fasta/genome.fa
bam=$(sed -n "${SLURM_ARRAY_TASK_ID}p" $1); [ -s "$bam" ] || { echo "FATAL: no BAM at line $SLURM_ARRAY_TASK_ID"; exit 1; }
lib=$(basename $bam _phased_possorted_bam.bam); mkdir -p $2
/usr/bin/time -v $DELLY sr -h ${SLURM_CPUS_PER_TASK:-4} -g $REF -o $2/$lib.bcf $bam > $2/$lib.log 2> $2/$lib.err
$BCF index -f $2/$lib.bcf
echo "$lib: $($BCF query -f '.\n' $2/$lib.bcf | wc -l) records; PASS by type: $($BCF query -i 'FILTER="PASS"' -f '%INFO/SVTYPE\n' $2/$lib.bcf | sort | uniq -c | tr '\n' ' ')"
grep -E "Elapsed|Maximum resident" $2/$lib.err
