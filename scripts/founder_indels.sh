#!/usr/bin/env bash
# Founder indels of the GATK joint calls, as the founder SNPs (code.md, GATK calls): biallelic, PASS, 0/0 in both C57BL/6J samples and 1/1 in both
# DBA/2J samples; positions only (CHROM, POS, END), no allele sequences. chr1-19 from the autosome VCF (as the SNPs), chrX and chrY from the
# all-chromosome VCF (the same 157 samples in the same order). Run from $c/gatk.
# Usage: sbatch --array=1-21 founder_indels.sh   (1-19 autosomes, 20 chrX, 21 chrY)
# Checks: the four founder samples are the first four of the VCF; a non-empty output.
set -euxo pipefail
module load bcftools/1.19-gcc
BGZIP=/lustre/isaac24/proj/UTHSC0007/guarracino/condatools/htslib/1.21/bin/bgzip
J=/lustre/isaac24/proj/UTHSC0007/Joint_calling/June_2020
i=$SLURM_ARRAY_TASK_ID
case $i in 20) c=chrX; V=$J/Merged_gvcf_files_all_chromosomes_recalibrated_all_variants_PASSED.recode.vcf.gz;; 21) c=chrY; V=$J/Merged_gvcf_files_all_chromosomes_recalibrated_all_variants_PASSED.recode.vcf.gz;; *) c=chr$i; V=$J/Merged_gvcf_files_autosomes_April_2022_recalibrated_all_variants_PASSED.recode.vcf.gz;; esac
s=$(bcftools query -l $V | awk 'NR<=4' | tr "\n" " ")   # awk reads to the end: head would break the pipe under pipefail
case "$s" in *C57BL_6J*C57BL_6J*DBA_2J*DBA_2J*) ;; *) echo "FATAL: the first four samples are $s"; exit 1;; esac
bcftools view -r $c -f PASS -v indels -m2 -M2 -i 'GT[0]="RR" && GT[1]="RR" && GT[2]="AA" && GT[3]="AA"' $V -Ou \
  | bcftools query -f '%CHROM\t%POS\t%END\n' | $BGZIP -l 9 -@ 2 > indels.$c.tsv.gz
n=$(zcat indels.$c.tsv.gz | wc -l); echo "$c founder indels $n"
[ "$n" -gt 0 ] || { echo "FATAL: no founder indel on $c"; exit 1; }
