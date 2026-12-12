#!/bin/bash
# Which B and which D assembly the BXD strains carry: 21-mers specific to one assembly, found (count >= 2) in each strain's reads.
# spec: per assembly (B on chr1-19: Keane, mhaESC, mm10, mm39, C57BL_6NJ; D whole: ours, DBA_2J_v3) the sets S (own k-mers, not in the other
#       assemblies of its parent, not in the other parent's reads) and E (own k-mers in neither parent's reads); counts and k-mers per strain
# strain <i>: line i of strains.list (name TAB comma-separated FASTQ or a BAM), KMC -ci2, intersect with every set, the read db removed
# parents: the same on the C57BL/6J (reads) and DBA/2J (dreads) read dbs of qv.sh (-ci1 there, so -ci2 applied on the intersection)
set -euxo pipefail
X=/lustre/isaac24/scratch/aguarra1/tmp/bxd-typer/spec; mkdir -p $X/out; cd $X
CT=/lustre/isaac24/proj/UTHSC0007/guarracino/condatools; KMC=$CT/kmc/3.2.4/bin/kmc; KT=${KMC}_tools; ST=$CT/pggb/0.7.4/bin/samtools
A=/lustre/isaac24/proj/UTHSC0007/guarracino/t2t-mouse/assemblies; Q=/lustre/isaac24/scratch/aguarra1/tmp/bxd-typer/qv
export TMPDIR=$X/tmp.$SLURM_JOB_ID.${SLURM_ARRAY_TASK_ID:-0}; mkdir -p $TMPDIR; trap 'rm -rf $TMPDIR' EXIT
T=$SLURM_CPUS_PER_TASK; B="Keane mhaESC mm10 mm39 C57BL_6NJ"; D="DBA_ours DBA_v3"; BX="mm39_X mm10_X mhaESC_X C57BL_6NJ_X"; BY="mhaESC_Y mm10_Y mm39_Y"
date '+%F %T %Z start'
count() { $KT transform $1 dump $TMPDIR/d.txt; wc -l < $TMPDIR/d.txt; }
case $1 in
spec)   # assembly k-mer dbs a_<name> from the first spec run (chr1-19 for B, whole for D; KMC -ci1)
  Q2=$Q/reads; QD=$Q/dreads; : > spec_sizes.tsv
  for n in $B $D; do
    if [[ $n == DBA* ]]; then own="$D"; par=$Q2; other=$QD; else own="$B"; par=$QD; other=$Q2; fi
    # S_n: n's k-mers in no other assembly of its parent and not in the other parent's reads (count >= 2), so a strain carries them only from this parent
    cp a_$n.kmc_pre $TMPDIR/s.kmc_pre; cp a_$n.kmc_suf $TMPDIR/s.kmc_suf
    for m in $(echo $own | tr ' ' '\n' | grep -vx $n); do $KT -t$T simple $TMPDIR/s a_$m kmers_subtract $TMPDIR/t; mv $TMPDIR/t.kmc_pre $TMPDIR/s.kmc_pre; mv $TMPDIR/t.kmc_suf $TMPDIR/s.kmc_suf; done
    $KT -t$T simple $TMPDIR/s -ci1 $par -ci2 kmers_subtract S_$n
    # E_n: n's k-mers in neither parent's reads (count >= 1): the parental samples say "error"; strains that carry them say otherwise
    $KT -t$T simple a_$n -ci1 $Q2 -ci1 kmers_subtract $TMPDIR/e; $KT -t$T simple $TMPDIR/e -ci1 $QD -ci1 kmers_subtract E_$n
    s1=$(count S_$n); e1=$(count E_$n); echo -e "$n\tS\t$s1\tE\t$e1" >> spec_sizes.tsv
    [ $s1 -gt 0 ] || { echo "FATAL: empty S_$n"; exit 1; }
  done
  cat spec_sizes.tsv ;;
specxy)   # B chrX and chrY candidates (Keane has neither): a_ dbs, then S (minus the other candidates of the same chromosome and the DBA/2J reads) and E
  while read n f r; do
    $ST faidx $f $(cut -f1 $f.fai | grep -E "$r") > $TMPDIR/$n.fa; grep ">" $TMPDIR/$n.fa
    $KMC -k21 -fm -ci1 -cs255 -m60 -t$T $TMPDIR/$n.fa a_$n $TMPDIR > a_$n.log; rm $TMPDIR/$n.fa
  done <<L
mm39_X $A/mm39.pansn.fa.gz #chrX\$
mm10_X $A/mm10.pansn.fa.gz #chrX\$
mhaESC_X $A/mhaESC_v1.1.pansn.fa.gz #ChrX\$
C57BL_6NJ_X $A/C57BL_6NJ_v3.pansn.fa.gz #chrX\$
mhaESC_Y $A/mhaESC_v1.1.pansn.fa.gz #ChrY\$
mm10_Y $A/mm10.pansn.fa.gz #chrY\$
mm39_Y $A/mm39.pansn.fa.gz #chrY\$
L
  : > spec_sizes_xy.tsv
  for g in "$BX" "$BY"; do for n in $g; do
    cp a_$n.kmc_pre $TMPDIR/s.kmc_pre; cp a_$n.kmc_suf $TMPDIR/s.kmc_suf
    for m in $(echo $g | tr ' ' '\n' | grep -vx $n); do $KT -t$T simple $TMPDIR/s a_$m kmers_subtract $TMPDIR/t; mv $TMPDIR/t.kmc_pre $TMPDIR/s.kmc_pre; mv $TMPDIR/t.kmc_suf $TMPDIR/s.kmc_suf; done
    $KT -t$T simple $TMPDIR/s -ci1 $Q/dreads -ci2 kmers_subtract S_$n
    $KT -t$T simple a_$n -ci1 $Q/reads -ci1 kmers_subtract $TMPDIR/e; $KT -t$T simple $TMPDIR/e -ci1 $Q/dreads -ci1 kmers_subtract E_$n
    s1=$(count S_$n); e1=$(count E_$n); echo -e "$n\tS\t$s1\tE\t$e1" >> spec_sizes_xy.tsv
    [ $s1 -gt 0 ] || echo "EMPTY S_$n: every k-mer of $n is in another candidate of the same chromosome or in the DBA/2J reads (a result, kept as an empty set)"
  done; done
  cat spec_sizes_xy.tsv ;;
strain)
  k=${2:-$SLURM_ARRAY_TASK_ID}; read -r s r < <(sed -n "${k}p" strains.list) || { echo "FATAL: no line $k"; exit 1; }
  if [[ $r == *.bam ]]; then $ST fastq -@ $T -F 0x900 -n $r > $TMPDIR/r.fq; echo $TMPDIR/r.fq > $TMPDIR/files; else tr , '\n' <<< "$r" > $TMPDIR/files; fi
  $KMC -k21 -ci2 -cs255 -m100 -t$T @$TMPDIR/files $TMPDIR/s $TMPDIR > out/$s.kmc.log
  for n in $B $D $BX $BY; do for x in S E; do $KT -t$T simple ${x}_$n $TMPDIR/s intersect $TMPDIR/i -ocright; $KT transform $TMPDIR/i dump out/$s.$x.$n.txt; echo -e "$s\t$n\t$x\t$(wc -l < out/$s.$x.$n.txt)"; done; done > out/$s.tsv
  [ $(wc -l < out/$s.tsv) -eq 28 ] || { echo "FATAL: $s rows"; exit 1; } ;;
parents)
  for p in reads:C57BL_6J_reads dreads:DBA_2J_reads; do for n in $B $D $BX $BY; do
    $KT -t$T simple S_$n $Q/${p%%:*} -ci2 intersect $TMPDIR/i -ocright; echo -e "${p#*:}\t$n\t$(count $TMPDIR/i)"; done; done > out/parents.tsv
  cat out/parents.tsv
  awk -F'\t' '$2 ~ /^DBA/ {d[$1] += $3; next} $2 !~ /_[XY]$/ {b[$1] += $3} END {if (!(b["C57BL_6J_reads"] > b["DBA_2J_reads"] && d["DBA_2J_reads"] > d["C57BL_6J_reads"])) {print "FATAL: B sets not more in C57BL/6J reads or D sets not more in DBA/2J reads"; exit 1}}' out/parents.tsv ;;
chrom)   # chromosome of each S k-mer, chr1-19, for the B assemblies and DBA_2J_v3 (our DBA/2J is in contigs): kchr/<n>.chr<i>.txt
  mkdir -p kchr; : > kchr/sizes.tsv
  while read n f; do for i in $(seq 1 19); do
    c=$(cut -f1 $f.fai | grep -E "#[Cc]hr0?$i\$"); [ $(wc -l <<< "$c") -eq 1 ] || { echo "FATAL: $n chr$i contigs: $c"; exit 1; }
    $ST faidx $f $c > $TMPDIR/c.fa; $KMC -k21 -fm -ci1 -cs255 -m60 -t$T $TMPDIR/c.fa $TMPDIR/c $TMPDIR > /dev/null
    $KT -t$T simple S_$n $TMPDIR/c intersect $TMPDIR/i; $KT transform $TMPDIR/i dump kchr/$n.chr$i.txt
    echo -e "$n\tchr$i\t$c\t$(wc -l < kchr/$n.chr$i.txt)" | tee -a kchr/sizes.tsv
  done; done <<L
Keane $A/C57BL_6J_T2T_v1.pansn.fa.gz
mhaESC $A/mhaESC_v1.1.pansn.fa.gz
mm10 $A/mm10.pansn.fa.gz
mm39 $A/mm39.pansn.fa.gz
C57BL_6NJ $A/C57BL_6NJ_v3.pansn.fa.gz
DBA_v3 $A/DBA_2J_v3.pansn.fa.gz
L
  # every S k-mer of a B assembly comes from chr1-19 (a_ db built on them), so the chromosome lists must cover S
  for n in Keane mhaESC mm10 mm39 C57BL_6NJ; do a=$(awk -v n=$n '$1==n{s+=$4}END{print s}' kchr/sizes.tsv); b=$(count S_$n); echo -e "$n\tS $b\tin chr1-19 lists $a"; [ $a -ge $b ] || { echo "FATAL: $n S k-mers missing from the chromosome lists"; exit 1; }; done ;;
*) echo "FATAL: mode $1"; exit 1 ;;
esac
date '+%F %T %Z end'
