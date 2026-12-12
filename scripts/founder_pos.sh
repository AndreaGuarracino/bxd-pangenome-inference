#!/bin/bash
# Which founder assembly, B and D, matches the BXD strains best, region by region: each assembly's single-copy 21-mers that the other parent's reads lack
# (parent-informative), a sample of about 1/150 (canonical k-mer starts with ACG), placed on mm10 and checked in the reads of the 152 strains against each strain's
# genotype at that spot (calls/final). Analysis: founder_pos.py.
# Modes: index: minimap2 index of mm10 | asm <i> (array 1-22): k-mer db, sample, minimap2 to mm10, sample positions on mm10 | union: per parent the union of the samples, and which
# assembly holds each union k-mer | strain <i> (array 1-152): the union k-mers in the strain's reads (count >= 2)
set -euxo pipefail
X=/lustre/isaac24/scratch/aguarra1/tmp/bxd-typer/fpos; mkdir -p $X/out $X/asm; cd $X
CT=/lustre/isaac24/proj/UTHSC0007/guarracino/condatools; KMC=$CT/kmc/3.2.4/bin/kmc; KT=${KMC}_tools; ST=$CT/pggb/0.7.4/bin/samtools; MM=$CT/minimap2/2.30/bin/minimap2
A=/lustre/isaac24/proj/UTHSC0007/guarracino/t2t-mouse/assemblies; Q=/lustre/isaac24/scratch/aguarra1/tmp/bxd-typer/qv; SP=/lustre/isaac24/scratch/aguarra1/tmp/bxd-typer/spec
export TMPDIR=$X/tmp.${SLURM_JOB_ID:-0}.${SLURM_ARRAY_TASK_ID:-0}; mkdir -p $TMPDIR; trap 'rm -rf $TMPDIR' EXIT
T=${SLURM_CPUS_PER_TASK:-4}
date '+%F %T %Z start'
[ -s assemblies.tsv ] || {   # name parent fasta: 5 B candidates, the 17 DBA/2J assemblies of dbaall.sh
  printf "Keane\tB\t$A/C57BL_6J_T2T_v1.pansn.fa.gz\nmhaESC\tB\t$A/mhaESC_v1.1.pansn.fa.gz\nmm10\tB\t$A/mm10.pansn.fa.gz\nmm39\tB\t$A/mm39.pansn.fa.gz\nC57BL_6NJ\tB\t$A/C57BL_6NJ_v3.pansn.fa.gz\n" > assemblies.tsv
  ls $A/DBA_2J.*/*p_ctg.fa.gz $A/DBA_2J.*/*p_ctg.curated.fa.gz $A/DBA_2J.HiFiONTHiC.verkko221.OurHiFi/assembly{,.haplotype1,.haplotype2}.fasta.gz $A/DBA_2J_v3.pansn.fa.gz \
    | awk -v A=$A/ '{n=$0; sub(A, "", n); gsub("/", "__", n); sub(/\.(fa|fasta)\.gz$/, "", n); print n "\tD\t" $0}' >> assemblies.tsv
  [ $(wc -l < assemblies.tsv) -eq 22 ] || { echo "FATAL: $(wc -l < assemblies.tsv) assemblies, want 22"; exit 1; }
}
case $1 in
index) $MM -x asm5 -t $T -d mm10.mmi $A/mm10.fa.gz; ls -la mm10.mmi ;;   # once, before the asm array
asm)
  read -r n p f < <(sed -n "${2:-$SLURM_ARRAY_TASK_ID}p" assemblies.tsv); echo "assembly $n parent $p $f"
  [ $p = B ] && other=$Q/dreads || other=$Q/reads
  $KMC -k21 -fm -ci1 -cs255 -m60 -t$T $f asm/$n.all $TMPDIR > asm/$n.kmc.log          # every k-mer of the assembly (completeness check in union)
  $KT -t$T transform asm/$n.all -ci1 -cx1 reduce $TMPDIR/one                           # single copy: one place on the genome
  $KT -t$T simple $TMPDIR/one -ci1 $other -ci2 kmers_subtract $TMPDIR/inf               # not in the other parent's reads (count >= 2)
  $KT transform $TMPDIR/inf dump $TMPDIR/inf.txt; awk '$1 ~ /^ACG/ {print $1}' $TMPDIR/inf.txt > asm/$n.sample.txt
  echo "$n single-copy informative $(wc -l < $TMPDIR/inf.txt), sample $(wc -l < asm/$n.sample.txt)"; [ -s asm/$n.sample.txt ] || { echo "FATAL: empty sample"; exit 1; }
  [ -s mm10.mmi ] || { echo "FATAL: run the index mode first"; exit 1; }
  $MM -x asm5 -t $T --secondary=no mm10.mmi $f > asm/$n.paf; echo "$n alignments $(wc -l < asm/$n.paf)"; [ -s asm/$n.paf ] || { echo "FATAL: empty PAF"; exit 1; }
  python3 $X/founder_pos.py place $f asm/$n.sample.txt asm/$n.paf asm/$n.pos.tsv ;;
union)
  for p in B D; do
    awk -v p=$p '$2==p {print "asm/" $1 ".sample.txt"}' assemblies.tsv | xargs cat | sort -u -S 8G -T $TMPDIR > u_$p.txt
    awk '{print ">" NR "\n" $1}' u_$p.txt > $TMPDIR/u.fa; $KMC -k21 -fm -ci1 -cs255 -m30 -t$T $TMPDIR/u.fa u_$p $TMPDIR > u_$p.kmc.log
    echo "union $p $(wc -l < u_$p.txt) k-mers"
    for n in $(awk -v p=$p '$2==p {print $1}' assemblies.tsv); do   # which union k-mers each assembly holds anywhere (any copy number)
      $KT -t$T simple u_$p asm/$n.all intersect $TMPDIR/i; $KT transform $TMPDIR/i dump asm/$n.has_u.txt; echo "$n holds $(wc -l < asm/$n.has_u.txt) of union $p"
    done
  done ;;
strain)
  k=${2:-$SLURM_ARRAY_TASK_ID}; read -r s r < <(sed -n "${k}p" $SP/strains.list) || { echo "FATAL: no line $k"; exit 1; }
  if [[ $r == *.bam ]]; then $ST fastq -@ $T -F 0x900 -n $r > $TMPDIR/r.fq; echo $TMPDIR/r.fq > $TMPDIR/files; else tr , '\n' <<< "$r" > $TMPDIR/files; fi
  $KMC -k21 -ci2 -cs255 -m100 -t$T @$TMPDIR/files $TMPDIR/s $TMPDIR > out/$s.kmc.log
  for p in B D; do $KT -t$T simple u_$p $TMPDIR/s intersect $TMPDIR/i; $KT transform $TMPDIR/i dump $TMPDIR/d.txt; cut -f1 $TMPDIR/d.txt > out/$s.$p.txt; echo "$s $p $(wc -l < out/$s.$p.txt)"; done ;;
*) echo "FATAL: mode $1"; exit 1 ;;
esac
date '+%F %T %Z end'
