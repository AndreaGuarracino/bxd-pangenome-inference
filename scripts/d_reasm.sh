#!/bin/bash
# DBA/2J reassembly (user 2026-12-13): our HiFi (TBG-4829, 2 Revio files) + ONT R10.4.1 of mouse 1908M (FLO-PRO114M: runs 3, 4, 6, 11;
# run7 is R9.4.1, FLO-PRO002, left out) + Hi-C DTG-HIC-408/410 (trimmed).
# Route A: hifiasm hybrid_v1 r942 (--ont R10, --hf HiFi, --hyb-syn 3, Hi-C, -l0) -> Inspector 1.3.1 + inspector-correct (structural and small errors).
# Route B (HPRC R3 as in FAP code.md): hybrid_v1 -e --write-ec corrects ONT >= 10 kb with HiFi -> verkko 2.3.2 --haploid --slurm
#   (HiFi + corrected ONT in --hifi, raw R10 + R9.4.1 run7 of 1908M in --nano, Hi-C); verkko-fillet + TTT after.
# Every assembly gets the k-mer QV against the DBA/2J short reads (scripts/qv.sh asm dreads).
# A and B1 can run again after a time limit (ISAAC maintenance): hifiasm reloads its .bin files, a finished step exits at once.
# Usage: d_reasm.sh prep | A | B1 | B2 | insp <assembly.fa.gz> <out dir>
set -euxo pipefail
W=/lustre/isaac24/scratch/aguarra1/tmp/bxd-typer/dreasm; mkdir -p $W/A $W/B; cd $W
CT=/lustre/isaac24/proj/UTHSC0007/guarracino/condatools; HA=/lustre/isaac24/proj/UTHSC0007/guarracino/tools/hifiasm-hybrid_v1/hifiasm
ST=$CT/pggb/0.7.4/bin/samtools; BG=$CT/htslib/1.21/bin/bgzip; SQ=$CT/seqtk/1.5/bin/seqtk
SD=/lustre/isaac24/proj/UTHSC0007/guarracino/t2t-mouse/sequencing-data
HIFI=(/lustre/isaac24/proj/UTHSC0007/data/DBA2J_revio/run1/TBG-4829_m84078_231116_130625_s1.hifi_reads.default.fastq.gz /lustre/isaac24/proj/UTHSC0007/data/DBA2J_revio/run2/MouseStrainD2_TBG_4829_1.hifi_reads.fastq.gz)
ONT=($(ls $SD/ont/DBA/1908M/*-run{3,4,6,11}/*_pass.fastq.gz))
R1=($SD/HiC/trimmed/DBA_2J.DTG-HIC-{408,410}_val_1.fq.gz); R2=($SD/HiC/trimmed/DBA_2J.DTG-HIC-{408,410}_val_2.fq.gz)
NANO=("${ONT[@]}" $(ls $SD/ont/DBA/1908M/*-run7/*_pass.fastq.gz))   # verkko --nano also takes R9.4.1 run7 of the same mouse (user 2026-12-13)
[ ${#NANO[@]} -eq 5 ] || { echo "FATAL: ${#NANO[@]} ONT files for verkko, expected 5"; exit 1; }
[ ${#ONT[@]} -eq 4 ] || { echo "FATAL: ${#ONT[@]} R10 files, expected 4"; exit 1; }
for f in "${HIFI[@]}" "${ONT[@]}" "${R1[@]}" "${R2[@]}"; do [ -s $f ] || { echo "FATAL: missing $f"; exit 1; }; done
T=$SLURM_CPUS_PER_TASK; date '+%F %T %Z start'; echo "mode $1; HiFi ${HIFI[*]}; ONT ${ONT[*]}; verkko --nano ${NANO[*]}; Hi-C ${R1[*]} ${R2[*]}"
bp() { zcat "$@" | awk 'NR%4==2{s+=length($0)} END{print s+0}'; }
fa() {   # GFA S lines -> bgzip FASTA + fai; checks: >= 1 contig, total 2.4-3.2 Gb
  awk '/^S/{print ">"$2; print $3}' $1 | $BG -l 9 -@ $T > $2; $ST faidx $2
  awk -v f=$2 '{n++; s+=$2} END{print f, n, "contigs", s, "bp"; if (n < 1 || s < 2.4e9 || s > 3.2e9) {print "FATAL: size"; exit 1}}' $2.fai; }
case $1 in
prep)   # ONT >= 10 kb for the route B correction; homozygous coverage = (ONT >= 10 kb + HiFi bp) / 2.7 Gb
  for f in "${ONT[@]}"; do $SQ seq -L 10000 $f; done | $BG -l 9 -@ $T > B/ont.ge10kb.fq.gz
  o=$(bp B/ont.ge10kb.fq.gz); h=$(bp "${HIFI[@]}"); a=$(bp "${ONT[@]}")
  echo "ONT all $a bp, ONT >= 10 kb $o bp, HiFi $h bp"; [ $o -gt 0 ] && [ $h -gt 0 ] || { echo "FATAL: no bases"; exit 1; }
  awk -v o=$o -v h=$h 'BEGIN{printf "%.0f\n", (o+h)/2.7e9}' > B/hom_cov.txt; echo "hom_cov $(cat B/hom_cov.txt)" ;;
A)
  cd A; [ -s A.p_ctg.fa.gz.fai ] && { echo "A.p_ctg.fa.gz done before"; exit 0; }   # a rerun after a time limit reuses hifiasm's saved .bin files
  \time -v $HA -o A -t $T -l0 --hyb-syn 3 --telo-m CCCTAA --hf $(IFS=,; echo "${HIFI[*]}") --h1 $(IFS=,; echo "${R1[*]}") --h2 $(IFS=,; echo "${R2[*]}") --ont "${ONT[@]}" 2> A.hifiasm.log
  for g in A.hic.p_ctg.gfa A.bp.p_ctg.gfa; do [ -s $g ] && break; done; [ -s $g ] || { echo "FATAL: no p_ctg GFA"; exit 1; }; echo "primary contigs from $g"
  fa $g A.p_ctg.fa.gz ;;
B1)
  cd B; [ -s correct.ec.ont.fq.gz ] && { echo "correct.ec.ont.fq.gz done before"; exit 0; }
  hc=$(cat hom_cov.txt); echo "hom_cov $hc"
  \time -v $HA -e --write-ec --ont ont.ge10kb.fq.gz --hf $(IFS=,; echo "${HIFI[*]}") --hom-cov $hc -o correct -t $T 2> correct.hifiasm.log
  [ -s correct.ec.fq ] || { echo "FATAL: no correct.ec.fq"; exit 1; }
  awk 'NR%4==1{h=($1 ~ /^@m84/); if (h) nh++; else no++} !h{print} END{print "corrected ONT", no+0, "HiFi", nh+0 > "/dev/stderr"; if (!no || !nh) exit 1}' correct.ec.fq | $BG -l 9 -@ $T > correct.ec.ont.fq.gz.tmp
  mv correct.ec.ont.fq.gz.tmp correct.ec.ont.fq.gz; rm correct.ec.fq ;;
B2)   # verkko submits its rules with sbatch, which reads account, partition and QOS from these variables
  export SBATCH_ACCOUNT=ACF-UTHSC0007 SBATCH_PARTITION=long SBATCH_QOS=long PATH=$CT/verkko/2.3.2/bin:$PATH
  [ -s B/correct.ec.ont.fq.gz ] || { echo "FATAL: no corrected ONT"; exit 1; }
  verkko -d $W/B/verkko --haploid --hifi "${HIFI[@]}" $W/B/correct.ec.ont.fq.gz --nano "${NANO[@]}" --hic1 "${R1[@]}" --hic2 "${R2[@]}" --slurm --snakeopts "--rerun-incomplete"
  [ -s B/verkko/assembly.fasta ] || { echo "FATAL: no assembly.fasta"; exit 1; }
  $BG -l 9 -@ $T -c B/verkko/assembly.fasta > B/B.verkko.fa.gz; $ST faidx B/B.verkko.fa.gz
  awk '{n++; s+=$2} END{print "verkko", n, "contigs", s, "bp"; if (s < 2.4e9 || s > 3.2e9) {print "FATAL: size"; exit 1}}' B/B.verkko.fa.gz.fai ;;
insp)  # Inspector on our HiFi with GRCm39 as reference, then correction with the structural step (Flye fix of Inspector issue #36 in our install)
  export PATH=$CT/inspector/1.3.1/bin:$PATH; mkdir -p $3; cd $3
  inspector.py -c $2 -r "${HIFI[@]}" --ref /lustre/isaac24/proj/UTHSC0007/guarracino/t2t-mouse/assemblies/mm39.fa.gz -o . --datatype hifi -t $T
  cat summary_statistics
  inspector-correct.py -i . --datatype pacbio-hifi -o . -t $T
  [ -s contig_corrected.fa ] || { echo "FATAL: no contig_corrected.fa"; exit 1; }
  $BG -l 9 -@ $T -c contig_corrected.fa > corrected.fa.gz; $ST faidx corrected.fa.gz
  awk '{n++; s+=$2} END{print "corrected", n, "contigs", s, "bp"; if (s < 2.4e9 || s > 3.2e9) {print "FATAL: size"; exit 1}}' corrected.fa.gz.fai ;;
*) echo "FATAL: mode $1"; exit 1 ;;
esac
date '+%F %T %Z end'
