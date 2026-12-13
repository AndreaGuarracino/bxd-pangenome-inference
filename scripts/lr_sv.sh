#!/bin/bash
# Structural variants of DBA/2J from its own long reads on GRCm39 (user 2026-12-12: verify every insertion, deletion and inversion with tools for long reads and assemblies;
#   GRCm39, not mm10: fewer reference errors, k-mer QV 56.66 vs 55.92, and the GN marker reference).
# Step align (array, one task per fastq of lr_sv.fq.tsv: name, preset map-hifi or map-ont, fastq): minimap2 -a --MD to GRCm39, sorted and indexed BAM lrsv/<name>.bam.
# Step call (one job per read type, after all its BAMs): its BAMs merged (lrsv/DBA2J.<type>.bam), Sniffles2 on it as one sample -> lrsv/DBA2J.<type>.vcf.gz (INS, DEL, INV, DUP, BND with read support).
# Check: every BAM has mapped reads >= 90% of its primary reads and reads on chr3 and chr6; the call step requires half or more of the 42 Ferraj 2023 DBA/2J inversions
#   (ferraj2023_DBA2J_inversions_mm10.tsv, GRCm39 columns 10-12; HiFi 27 of 42) as INV at reciprocal overlap >= 0.5, FATAL otherwise, and reports the large inversions, mm10 chr3 28.85-31.72 and chr6 132.80-132.99 Mb = GRCm39 chr3 28,903,185-31,773,150
#   and chr6 132,776,275-132,964,529 (lift_paf.py on our mm10-to-GRCm39 alignment, 21 bp context identical at all 8 lifted points)
#   (INV or BND records within 50 kb of an end; HiFi none at chr3, where no HiFi read crosses the ~110 kb inverted repeats at the ends, lrall 2026-12-10).
# Usage: sbatch --array=1-N lr_sv.sh align | sbatch lr_sv.sh call <map-hifi|map-ont>
set -euxo pipefail
X=/lustre/isaac24/scratch/aguarra1/tmp/bxd-typer; cd $X; mkdir -p lrsv
CT=/lustre/isaac24/proj/UTHSC0007/guarracino/condatools; MM=$CT/minimap2/2.30/bin/minimap2; ST=$CT/pggb/0.7.4/bin/samtools; SN=$CT/sniffles/2.6.3/bin/sniffles
R=/lustre/isaac24/proj/UTHSC0007/guarracino/t2t-mouse/assemblies/mm39.fa.gz; T=${SLURM_CPUS_PER_TASK:-4}
date '+%F %T %Z start'
if [ "$1" = align ]; then
  read -r n p fq < <(sed -n "${SLURM_ARRAY_TASK_ID}p" lr_sv.fq.tsv); echo "read set $n preset $p fastq $fq"
  $MM -ax $p --MD -t $T $R $fq | $ST sort -@ 8 -m 2G -T lrsv/$n.tmp -o lrsv/$n.bam.tmp; mv lrsv/$n.bam.tmp lrsv/$n.bam; $ST index lrsv/$n.bam
  $ST flagstat lrsv/$n.bam > lrsv/$n.flagstat; cat lrsv/$n.flagstat
  pm=$(awk '/primary mapped/ {print $1}' lrsv/$n.flagstat); pr=$(awk '/ primary$/ {print $1}' lrsv/$n.flagstat)
  c3=$($ST view -c -F 0x904 lrsv/$n.bam chr3:28054149-32054149); c6=$($ST view -c -F 0x904 lrsv/$n.bam chr6:131976963-133976963); echo "primary $pr mapped $pm, chr3 window $c3, chr6 window $c6"
  [ $pm -ge $((pr * 9 / 10)) ] && [ $c3 -gt 0 ] && [ $c6 -gt 0 ] || { echo "FATAL: $n mapped $pm of $pr, chr3 $c3, chr6 $c6"; exit 1; }
else
  P=$2; B=$(awk -v p=$P '$2 == p {printf "lrsv/%s.bam ", $1}' lr_sv.fq.tsv); echo "type $P BAMs $B"
  for b in $B; do [ -s $b.bai ] || { echo "FATAL: $b not finished"; exit 1; }; done
  [ -s lrsv/DBA2J.$P.bam.bai ] || { $ST merge -f -@ $T -o lrsv/DBA2J.$P.bam $B; $ST index -@ $T lrsv/DBA2J.$P.bam; }   # Sniffles2 takes one BAM per sample
  [ -s lrsv/DBA2J.$P.vcf.gz.tbi ] || $SN --input lrsv/DBA2J.$P.bam --vcf lrsv/DBA2J.$P.vcf.gz --reference $R --threads $T --sample-id DBA2J_$P
  # all candidates, QC flag kept in FILTER: Sniffles2 QC drops the chr6 inversion as COV_VAR (uneven depth inside), and only --no-qc turns that test off
  [ -s lrsv/DBA2J.$P.noqc.vcf.gz.tbi ] || $SN --input lrsv/DBA2J.$P.bam --vcf lrsv/DBA2J.$P.noqc.vcf.gz --reference $R --threads $T --sample-id DBA2J_$P --no-qc
  $CT/pggb/0.7.4/bin/bcftools query -i 'INFO/SVTYPE="INV" && (FILTER="PASS" || FILTER="COV_VAR")' -f '%CHROM\t%POS\t%INFO/END\t%INFO/SVLEN\t%INFO/SUPPORT\t%FILTER\n' lrsv/DBA2J.$P.noqc.vcf.gz > lrsv/DBA2J.$P.inv_covvar.tsv
  echo "INV PASS or dropped only by COV_VAR (--no-qc): $(cut -f6 lrsv/DBA2J.$P.inv_covvar.tsv | sort | uniq -c | tr '\n' ' ')"
  $CT/pggb/0.7.4/bin/bcftools query -f '%CHROM\t%POS\t%INFO/SVTYPE\t%INFO/SVLEN\t%INFO/END\n' lrsv/DBA2J.$P.vcf.gz | awk '{n[$3]++} END {for (k in n) print "SVs", k, n[k]}'
  for k in "chr3 28903185 31773150" "chr6 132776275 132964529"; do set -- $k
    h=$($CT/pggb/0.7.4/bin/bcftools query -i 'INFO/SVTYPE="INV" || INFO/SVTYPE="BND"' -f '%CHROM\t%POS\t%INFO/END\n' -r $1 lrsv/DBA2J.$P.noqc.vcf.gz | awk -v a=$2 -v b=$3 '($2 > a - 50000 && $2 < a + 50000) || ($2 > b - 50000 && $2 < b + 50000) || ($3 > a - 50000 && $3 < a + 50000) || ($3 > b - 50000 && $3 < b + 50000)' | wc -l)
    echo "large inversion $1:$2-$3: $h INV/BND candidates (--no-qc) near its ends:"; awk -v c=$1 -v a=$2 -v b=$3 '$1 == c && $2 < a + 50000 && $2 > a - 50000 && $3 < b + 50000 && $3 > b - 50000' lrsv/DBA2J.$P.inv_covvar.tsv
  done
  $CT/pggb/0.7.4/bin/bcftools query -i 'INFO/SVTYPE="INV"' -f '%CHROM\t%POS\t%INFO/END\n' lrsv/DBA2J.$P.vcf.gz > lrsv/DBA2J.$P.inv.tsv
  f=$(awk -F'\t' 'NR == FNR {c[NR] = $1; a[NR] = $2; b[NR] = $3; n = NR; next} FNR > 1 && $10 != "." {t++; L = $12 - $11 + 1; for (i = 1; i <= n; i++) if (c[i] == $10) {o = (b[i] < $12 ? b[i] : $12) - (a[i] > $11 ? a[i] : $11) + 1; M = b[i] - a[i] + 1; if (o / (M > L ? M : L) >= 0.5) {h++; break}}} END {print h + 0, t}' lrsv/DBA2J.$P.inv.tsv ferraj2023_DBA2J_inversions_mm10.tsv)
  echo "Ferraj 2023 DBA/2J inversions with a Sniffles2 INV at reciprocal overlap >= 0.5: $f"; set -- $f
  [ $1 -ge $(($2 / 2)) ] || { echo "FATAL: only $1 of $2 Ferraj DBA/2J inversions called"; exit 1; }
fi
date '+%F %T %Z end'
