#!/bin/bash
# One RNA-seq run per array task. Mode get: ENA download, bytes checked.
# Mode align: STAR to mm10, allele counts at founder SNPs, BAM of the regions of interest; FASTQ and whole BAM deleted.
# Usage: sbatch --array=1-N rna_align.sh <get|align|both> <rna_runs.tsv> <out_dir> <founder.vcf.gz> <roi.bed>
set -euo pipefail
module load star/2.7.6a samtools/1.16.1-gcc bcftools/1.19-gcc
MODE=$1 RUNS=$2 OD=$3 SITES=$4 ROI=$5
IDX=/lustre/isaac24/proj/UTHSC0007/AD_BXD_retina/Ref/mm10_star_index_2025
FA=/lustre/isaac24/proj/UTHSC0007/AD_BXD_retina/Ref/refdata-gex-mm10-2020-A/fasta/genome.fa
BGZIP=/lustre/isaac24/proj/UTHSC0007/guarracino/condatools/htslib/1.21/bin/bgzip
IFS=$'\t' read -r prj run strain layout bytes ftp title < <(awk -F'\t' -v n=$((SLURM_ARRAY_TASK_ID + 1)) 'NR == n' $RUNS)
echo "task $SLURM_ARRAY_TASK_ID: $prj $run $strain $layout $bytes bytes, $(hostname)"
[ -s $OD/$run.counts.tsv.gz ] && { echo "$run done before"; exit 0; }
W=$OD/tmp/$run
have=$( (stat -c %s $W/*.fastq.gz 2>/dev/null || true) | awk '{s += $1} END {print s + 0}')   # no file yet: 0, not an exit
[ "$have" = "$bytes" ] && ! gzip -t $W/*.fastq.gz 2>/dev/null && { echo "$run kept download fails gzip -t, fetched again"; have=0; }
if [ $MODE != align ] && [ "$have" = "$bytes" ]; then
  echo "$run downloaded $have bytes (before)"                  # complete download kept
  [ $MODE = get ] && exit 0
elif [ $MODE != align ]; then
  mkdir -p $W && cd $W && rm -rf Aligned* Log* _STARtmp      # keep .part files: resume across jobs
  for u in ${ftp//;/ }; do                                # resume after dropped connections
    f=$(basename $u)
    [ -s $f ] && gzip -t $f 2>/dev/null && continue
    rm -f $f
    [ -s $f.part ] && echo "$f resumes at $(stat -c %s $f.part) bytes"
    ok=0
    for t in 1 2 3 4 5; do curl -fsS -C - --retry 10 --retry-delay 60 --retry-all-errors -o $f.part https://$u && { ok=1; break; }; echo "$f attempt $t failed"; sleep 60; done
    [ $ok = 1 ] || { echo "FATAL: $run $f failed 5 attempts, $(stat -c %s $f.part 2>/dev/null) bytes kept for the next job"; exit 1; }
    mv $f.part $f
  done
  got=$(stat -c %s *.fastq.gz | awk '{s += $1} END {print s}')
  [ "$got" = "$bytes" ] || { echo "FATAL: $run downloaded $got bytes, ENA says $bytes"; exit 1; }
  gzip -t *.fastq.gz || { echo "FATAL: $run download corrupt (gzip -t), size matched"; rm -f *.fastq.gz; exit 1; }
  echo "$run downloaded $got bytes"
  [ $MODE = get ] && exit 0
fi
cd $W
[ $MODE = both ] || grep -q "^$run downloaded" $OD/get_$SLURM_ARRAY_TASK_ID.txt || { echo "FATAL: $run download not complete"; exit 1; }
fq=(*.fastq.gz)
[ $layout = PAIRED ] && ls *_1.fastq.gz >/dev/null 2>&1 && fq=(*_1.fastq.gz *_2.fastq.gz)
echo "reads: ${fq[*]}"
STAR --runThreadN $SLURM_CPUS_PER_TASK --genomeDir $IDX --readFilesCommand zcat --readFilesIn ${fq[@]} \
  --outSAMtype BAM Unsorted --outSAMattributes NH HI nM --outFileNamePrefix $W/      # STAR's own sort broke SRR12000515 twice
grep -E "Number of input reads|Uniquely mapped reads %" Log.final.out
samtools sort -@ $SLURM_CPUS_PER_TASK -m 2G -o Aligned.sortedByCoord.out.bam Aligned.out.bam && rm Aligned.out.bam
samtools index -@ 4 Aligned.sortedByCoord.out.bam || { echo "FATAL: $run BAM cannot be indexed, FASTQ kept"; exit 1; }   # reads every block
rm -f *.fastq.gz
cp Log.final.out $OD/$run.star.log
# unique reads only (STAR MAPQ 255)
bcftools mpileup -f $FA -T $SITES -q 255 -Q 20 -d 100000 -a AD -Ou Aligned.sortedByCoord.out.bam \
  | bcftools query -i 'INFO/DP > 0' -f '%CHROM\t%POS\t%REF\t%ALT[\t%AD]\n' | $BGZIP -l 9 > $OD/$run.counts.tmp.gz
n=$(zcat $OD/$run.counts.tmp.gz | wc -l)
[ $n -gt 1000 ] || { echo "FATAL: $run only $n covered founder sites"; exit 1; }
samtools view -@ 4 -b -q 255 -L $ROI -o $OD/$run.roi.bam Aligned.sortedByCoord.out.bam
samtools index $OD/$run.roi.bam
mv $OD/$run.counts.tmp.gz $OD/$run.counts.tsv.gz
cd $OD && rm -rf $W
echo "$run $strain: covered founder sites $n, roi reads $(samtools view -c $OD/$run.roi.bam)"
