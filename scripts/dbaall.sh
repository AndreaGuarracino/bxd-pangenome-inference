#!/bin/bash
# Is the chr3 / chr6 inversion in every DBA/2J assembly we have (hifiasm 0.21 / 0.24, our or their HiFi, primary and both haplotypes, verkko)?
# Query = mm10 chr3:28.35-32.25 Mb and chr6:132.60-133.20 Mb; target = one assembly per array task; minimap2 asm5.
set -euxo pipefail
S=/lustre/isaac24/scratch/aguarra1/tmp/bxd-typer; O=$S/dbaall; mkdir -p $O; cd $O
MM=/lustre/isaac24/proj/UTHSC0007/guarracino/condatools/minimap2/2.30/bin/minimap2; ST=/lustre/isaac24/proj/UTHSC0007/guarracino/condatools/pggb/0.7.4/bin/samtools
A=/lustre/isaac24/proj/UTHSC0007/guarracino/t2t-mouse/assemblies
[ -s q.fa ] || $ST faidx $S/igv/mm10_3_6.fa chr3:28350000-32250000 chr6:132600000-133200000 > q.fa
f=$(ls $A/DBA_2J.*/*p_ctg.fa.gz $A/DBA_2J.*/*p_ctg.curated.fa.gz $A/DBA_2J.HiFiONTHiC.verkko221.OurHiFi/assembly{,.haplotype1,.haplotype2}.fasta.gz $A/DBA_2J_v3.pansn.fa.gz | sed -n "${SLURM_ARRAY_TASK_ID}p")
[ -n "$f" ] || { echo "FATAL: no assembly for task $SLURM_ARRAY_TASK_ID"; exit 1; }
n=$(echo $f | sed "s|$A/||; s|/|__|g"); echo "$(date) assembly $f"
$MM -c -x asm5 -t $SLURM_CPUS_PER_TASK --secondary=no q.fa $f > $n.paf   # -c: CIGAR, so a chain that jumps over the inverted segment is visible
echo "$(date) done $n $(wc -l < $n.paf) alignments"; [ -s $n.paf ] || { echo "FATAL: empty"; exit 1; }
