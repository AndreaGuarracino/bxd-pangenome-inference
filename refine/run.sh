#!/usr/bin/env bash
# Breakpoint refinement test: window k-mers, founder-specific ones, presence per strain, score.
set -euo pipefail
out=/lustre/isaac24/proj/UTHSC0007/guarracino/t2t-mouse/vg-haplotypes
d=/lustre/isaac24/proj/UTHSC0007/guarracino/t2t-mouse
KB=/lustre/isaac24/proj/UTHSC0007/guarracino/condatools/kmc/3.2.4/bin
ST=/lustre/isaac24/proj/UTHSC0007/guarracino/condatools/pggb/0.7.4/bin/samtools
DQ=$d/assemblies/DBA_2J.HiFiONTHiC.hifiasm024.OurHiFi.ul35kb/DBA_2J.HiFiONTHiC.hifiasm024.OurHiFi.ul35kb.hic.p_ctg.fa.gz
T=${SLURM_CPUS_PER_TASK:-8}
cd $out/refine
export TMPDIR=/tmp/refine.$$; mkdir -p $TMPDIR present; trap 'rm -rf $TMPDIR' EXIT
$ST faidx $d/assemblies/mm10.pansn.clean.fa.gz -r mm10_regions.txt > mm10_win.fa
$ST faidx $DQ -r dba_regions.txt > dba_win.fa
grep -c ">" mm10_win.fa dba_win.fa
$KB/kmc -k29 -fm -ci1 -cs255 -t$T -hp mm10_win.fa mw $TMPDIR >/dev/null
$KB/kmc -k29 -fm -ci1 -cs255 -t$T -hp dba_win.fa dw $TMPDIR >/dev/null
$KB/kmc_tools -t$T -hp simple mw $out/kmc/Bspec intersect diagB
$KB/kmc_tools -t$T -hp simple dw $out/kmc/Dspec_notR intersect diagD
$KB/kmc_tools -t$T -hp simple diagB diagD union diag
$KB/kmc_tools -hp transform diagB dump diagB.txt
$KB/kmc_tools -hp transform diagD dump diagD.txt
wc -l diagB.txt diagD.txt
for q in $(cut -f2 windows.tsv | tail -n +2 | sort -u); do
  $KB/kmc_tools -t$T -hp simple $out/kff/$q.kff -ci2 diag intersect $TMPDIR/p_$q
  $KB/kmc_tools -hp transform $TMPDIR/p_$q dump present/$q.txt
  echo "$q present $(wc -l < present/$q.txt)"
done
python3 refine_bp.py score windows.tsv mm10_win.fa dba_win.fa dba_map.tsv diagB.txt diagD.txt present $out/cis_eqtl/gatk refined.tsv
