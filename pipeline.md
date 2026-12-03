# bxd-typing pipeline

Every command that made the results, in order, with the numbers each step printed (indented `#` lines). Generated from our working notes by `scripts/pipeline_md.py`.

Call every BXD strain B (C57BL/6J) or D (DBA/2J) from short reads with the per-subchain k-mer evidence of a patched `vg haplotypes` on the mm10 + mhaESC + DBA/2J pangenome, then correct GeneNetwork (GN) genotypes and sample labels with DNA and cis-eQTL evidence.

## Paths

ISAAC (`ssh isaac` is a host alias for login.isaac.tennessee.edu); `$out` is ours, readable by the UTHSC0007 project: to rerun a step, read its inputs there and write into your own directory:

```shell
ssh isaac
dir_base=/lustre/isaac24/proj/UTHSC0007/guarracino/t2t-mouse
out=$dir_base/vg-haplotypes
c=$out/cis_eqtl
og=$dir_base/pggb/mm10+C57BL_6+DBA_2J.p98.s10k/mm10+C57BL_6+DBA_2J.fa.gz.W-s10000-l50000-p98-n1-K19-F0.001-xfalse-g30-Y.k23-f0-B10M.h3-G700,1100-j0-e0-d100-I.9800-R0-pfalse-O0.001.smooth.final.og
MM10=$dir_base/assemblies/mm10.pansn.clean.fa.gz
BFA=$dir_base/assemblies/mhaESC.C57BL_6.fa.gz
DFA=$dir_base/assemblies/DBA_2J.HiFiONTHiC.hifiasm024.OurHiFi.ul35kb/DBA_2J.HiFiONTHiC.hifiasm024.OurHiFi.ul35kb.hic.p_ctg.curated.fa.gz
READS=/lustre/isaac24/proj/UTHSC0007/data/BXD_extracted
CT=/lustre/isaac24/proj/UTHSC0007/guarracino/condatools
VG=/lustre/isaac24/proj/UTHSC0007/guarracino/tools/vg-1.76.1-SUBCHAIN-SCORE-SAMPLENAME/vg
KMC=$CT/kmc/3.2.4/bin/kmc
SIF=/lustre/isaac24/proj/UTHSC0007/guarracino/tools/cactus_3.3.0.sif
A="-A ACF-UTHSC0007 -p campus -q campus"
H="chain\tsubchain\tmm10_contig\tmm10_start\tmm10_end\n"   # header of the subchain coordinates
export TMPDIR=/tmp
SCR=/lustre/isaac24/scratch/$USER/tmp/bxd-typer   # temporary files
```

Local:

```shell
R=$(git rev-parse --show-toplevel)   # this repository
GN0=$R/inputs/genenetwork/BXD_current_rev050423.txt.gz   # the GN genotype file as downloaded
GENO=$R/fixed/BXD_current_rev050423.positions-20261202.txt.gz   # the GN file with the checked marker positions (GN Mb in fixed/gn_marker_positions.tsv)
T=fixed/BXD_current_rev050423.fixed-20261020.txt.gz   # relative: outputs record this path
EPOCHS=$R/inputs/genenetwork/epochs_full.txt
I=isaac:/lustre/isaac24/proj/UTHSC0007/guarracino/t2t-mouse/vg-haplotypes
```

Both hosts, one method of a smoothing output into `calls/<name>/<name>.<strain>.seg.tsv`, method column renamed:

```shell
extract() { m=$1 n=$2; shift 2; mkdir -p calls/$n; for f in "$@"; do s=$(basename $f .seg.tsv); awk -v m=$m -v n=$n 'BEGIN{FS=OFS="\t"} NR==1{print; next} $1==m{$1=n; print}' $f > calls/$n/$n.${s#*.}.seg.tsv; done; }
```

## Tools

```shell
# DO NOT REPEAT: envs exist
conda create --prefix $CT/kmc/3.2.4 -c conda-forge -c bioconda kmc=3.2.4 -y
conda create --prefix $CT/sra-tools/3.2.1 -c conda-forge -c bioconda sra-tools=3.2.1 -y
conda create --prefix $CT/impg/0.5.0 -c conda-forge -c bioconda impg=0.5.0 -y
conda create --prefix $CT/gemma/0.98.5 -c conda-forge -c bioconda gemma=0.98.5 -y   # path set in cis_eqtl/scripts/scan.py
conda create --prefix $CT/node_coverage/py3.12-numba0.66.0 --override-channels -c conda-forge python=3.12 numba=0.66.0 numpy=2.4.1 pandas=3.0.0 -y
apptainer pull $SIF docker://quay.io/comparative-genomics-toolkit/cactus:v3.3.0
    # 499089408 bytes
# odgi and bgzip in $CT/pggb/0.7.4, bgzip -l 9 in $CT/htslib/1.21 (t2t-mouse)
# ISAAC modules bcftools/1.19-gcc, samtools/1.16.1-gcc, star/2.7.6a
# local: python3 with numpy, pandas and numba, google-chrome for methods_table.py
```

Patched `vg` (base 4408045ee, v1.76.1-121, `scripts/vg-subchain-score.patch`) with `--score-output`, `--emit-samples R,B,D` and `--reference-kmers-mm10/-b/-d`: one `SUBCHAIN_SCORE` row per subchain with each sample's round-0 score and the founder-diagnostic k-mer counts, founder by observed/missing by mm10 class (local, elsewhere, novel) by paralogy; and `vg haplotypes --sample-name NAME` (default "recombination"), so a sampled haplotype carries the strain name.
Static build in vg's own Docker stage, for the glibc 2.28 of ISAAC:

```shell
# local
git clone https://github.com/vgteam/vg vg-bxd && git -C vg-bxd checkout 4408045ee
cd vg-bxd && patch -p1 < $R/scripts/vg-subchain-score.patch
git -c url."https://gitlab.freedesktop.org/cairo/cairo.git".insteadOf=git://anongit.freedesktop.org/git/cairo -c url."https://gitlab.freedesktop.org/pixman/pixman.git".insteadOf=git://anongit.freedesktop.org/git/pixman submodule update --init --recursive   # git:// to freedesktop is refused here
docker build --target build --build-arg THREADS=12 -t vg-bxd:samplename .
cid=$(docker create vg-bxd:samplename); docker cp $cid:/vg/bin/vg vg-static; docker rm -f $cid
scp vg-static isaac:/lustre/isaac24/proj/UTHSC0007/guarracino/tools/vg-1.76.1-SUBCHAIN-SCORE-SAMPLENAME/vg
    # 59704072 bytes, not a dynamic executable, md5 1d9e2d9408019ee2326f2c3a1c4c003d on both sides
```

The repository's scripts on ISAAC:

```shell
cd $R
rsync -a scripts $I/ && rsync -a cis_eqtl/scripts $I/cis_eqtl/
```

## Data

ISAAC, from the t2t-mouse project (Assembly and Pangenome): `$MM10`, `$BFA` (mhaESC, T2T C57BL/6 assembly of a haploid ES cell line), `$DFA` (DBA/2J, curated ul35kb), the PGGB graph `$og` (p98.s10k, built 2025-04-27).
`$READS`: 10x linked reads, 2x151 bp, 153 strain directories, and `$out/all.list` (`name<TAB>R1,R2`) with 145 of them, without BXD221-227, BXD224_RwwJ and BXD29-Tlr4lps-2J_J.
`$out/chroms20.tsv`: chr1-19 and chrX with their mm10 lengths.
GATK joint calls (David Ashbrook): `/lustre/isaac24/proj/UTHSC0007/Joint_calling/June_2020/Merged_gvcf_files_autosomes_April_2022_recalibrated_all_variants_PASSED.recode.vcf.gz`, 157 samples of the same 10x libraries aligned to mm10, HaplotypeCaller 3.8, GenotypeGVCFs 4.0.3 (August 2020), VQSR (April 2022), samples 1-2 C57BL/6J and 3-4 DBA/2J.
BC-BXD, other animals: `/lustre/isaac24/proj/UTHSC0007/BC-BXD-WGS_Dec_2023/BXD/bam`, 109 BWA BAMs on mm10, specimen ids in `/lustre/isaac24/proj/UTHSC0007/BC-BXD-WGS_Dec_2023/BXD/id_specimenID.txt`.
mm10 of the BC-BXD and RNA-seq pileups (David Ashbrook): `/lustre/isaac24/proj/UTHSC0007/AD_BXD_retina/Ref/refdata-gex-mm10-2020-A/fasta/genome.fa`, STAR index `/lustre/isaac24/proj/UTHSC0007/AD_BXD_retina/Ref/mm10_star_index_2025`.
mm10 for GC per Mb: `/lustre/isaac24/proj/UTHSC0007/UCSC_Mouse_reference/refdata-UCSC_mm10/fasta/genome.fa`.
Local: GN genotypes `$GN0` (`$GENO`: the same with the checked marker positions, GN marker positions below) and strain epochs `$EPOCHS` (from panQTL_paper `3_smoothing`, in the repo since 2026-12-01), node presence of the 143 strains on the PGGB graph (`143samples.p1.median.bimbam.gz`, `meta_mm10.tsv`, `143samples.pack-list.tsv`) and its HMM `1_genotype.py` (panQTL_paper), in `$out/inputs/node_coverage/` on ISAAC (Node coverage).
UCSC mm10 tables from https://hgdownload.soe.ucsc.edu/goldenPath/mm10/database/: `gap`, `genomicSuperDups`, `rmsk` (2026-11-12, Genome annotation), `cis_eqtl/data/refGene.txt.gz` (2026-10-02, md5 c3a09fe4cc9c6e5fcc1dc26a536c67ff).
ENA read reports of 8 RNA-seq projects from https://www.ebi.ac.uk/ena/portal/api/filereport (2026-10-03, RNA-seq calls).
GN expression from https://genenetwork.org/api/v_pre1 and https://files.genenetwork.org/current (2026-10-02 to 2026-10-04, Expression data): `cis_eqtl/data/gn_catalog/candidates.json` has one dataset per experiment (ProbeFreezeId) of the BXD catalog, RMA and both sexes preferred, no sex subset, exon level, MAS5, PDNN, score or difference set (82 experiments), and `extra.json` the other 105 datasets of those experiments.
`fixed/expr_fixes.fixed-20261020.tsv`: the 15 sample fixes sent to GN on 2026-10-20 (13 samples removed, 2 relabelled, in 10 datasets).
`cis_eqtl/corr/rna_roi.bed`: the 78 regions (246.837 Mb) whose RNA-seq reads stay in a BAM.

GN genotypes:

```shell
# local
zcat $GN0 | md5sum
    # faaad431ff63c79f245e20690f3c8446: 21056 markers, 198 BXD + 37 F1 columns, chr1-19 and X, mm10
zcat $GENO | ssh isaac 'cat > /lustre/isaac24/proj/UTHSC0007/guarracino/t2t-mouse/vg-haplotypes/geno.txt'
```

## Truth set

Strain directory to GN column: the part before the first `_`, letters kept (`BXD48a_RwwJ` is BXD48a), and `BXD24_TyJ-Cep290_J` has no column.
HMM recombination rates, `R_F2` 1.747e-8 and `R_AI` 3.493e-8 per bp in `scripts/smooth_seg.py`: median breakpoints per strain over the 2633776672 bp of mm10 chr1-19 and X:

```shell
# local
cd $R
python3 scripts/truth_stats.py $GENO
    # F2_derived           n=122 median= 46
    # advanced_intercross  n= 76 median= 92
```

GN genotypes without the BXD194 column, which holds BXD87 genotypes (21039 of 21043 B/D markers identical), and with the GN genotype fixes of `fixed/gn_genotype_fixes.tsv` (GeneNetwork errors smaller than a sample, below):

```shell
python3 scripts/fix_truth.py $GENO fixed/BXD_current_rev050423.fixed-20261020.txt fixed-20261020 BXD194 fixes=fixed/gn_genotype_fixes.tsv
bgzip -l 9 -f fixed/BXD_current_rev050423.fixed-20261020.txt
    # markers 21056, columns 239 -> 238; genotype fixes 505 rows, 858 markers
```

## Reads and k-mers

KMC k=29 per strain, histogram and KFF:

```shell
# ISAAC
cd $out
sbatch $A -c 14 --array=1-96%48 scripts/kmc.sh all.list kmers/strains
sbatch $A -c 14 --array=97-145%48 scripts/kmc.sh all.list kmers/strains
ls kmers/strains/*.kff | sed 's|kmers/strains/||; s|.kff||' > strains.txt
    # 143 strains: KMC fails on BXD44_RwwJ and BXD90_RwwJ, one FASTQ of each is truncated
```

BXD221, BXD222, BXD223, BXD224_RwwJ, BXD225, BXD226, BXD227 (epoch 6; reads, BAMs and GATK calls, no GN column; user 2026-11-26: call them with every method): KMC into `kmers/strains`, their own list so `strains.txt` keeps the 143:

```shell
cd $out; R=/lustre/isaac24/proj/UTHSC0007/data/BXD_extracted; : > list7.txt
for s in BXD221 BXD222 BXD223 BXD224_RwwJ BXD225 BXD226 BXD227; do printf "%s\t%s,%s\n" $s $(ls $R/$s/*/*_R1_001.fastq.gz) $(ls $R/$s/*/*_R2_001.fastq.gz) >> list7.txt; done; cut -f1 list7.txt > strains7.txt
    # R1 29-36 GB, R2 36-44 GB
sbatch -A ACF-UTHSC0007 -p short -q short -c 28 --mem=120G -t 3:00:00 --array=1-7 -J kmc7 -o kmers/strains/kmc7_%a.log scripts/kmc.sh list7.txt kmers/strains
    # job 6668534
```

Their scores on the 4 k-mer arms and the PGGB chrY graph, on short; the PGGB arms in two halves of chroms20.tsv (one run takes 3-4 h), joined in chromosome order, which gives the same file as one run (score.sh writes the header of the first graph, then the rows of each graph in order):

```shell
cd $out; K=$out/kmers/founders; A="-A ACF-UTHSC0007 -p short -q short --dependency=afterok:6668534"
M=scores/kmer_mc_mhaesc P=scores/kmer_pggb_mhaesc G=scores/kmer_pggb; mkdir -p $M/logs7 $P/pggb/half $P/logs7 $G/half $G/logs7 scores/kmer_mc/logs7 scores/kmer_pggb_y/logs7
C=($(cut -f1 chroms20.tsv)); H1="${C[@]:0:10}"; H2="${C[@]:10}"   # chr1-chr10, chr11-chrX
pg() { for c in $1; do echo $out/graphs/pggb/$c/$c; done; }
pgc() { for c in $1; do [ $c = chr1 ] && echo $out/graphs/pggb/chr1/chr1.cut || echo $out/graphs/pggb/$c/$c; done; }
sbatch $A -c 4 --mem=24G -t 3:00:00 --array=1-7 -J s7mcm -o $M/logs7/score_%a.log scripts/score.sh strains7.txt kmers/strains $M/scores.mcdef.%s.tsv $out/graphs/mc/mcdef
sbatch $A -c 4 --mem=4G -t 3:00:00 --array=1-7 -J s7pgm1 -o $P/logs7/h1_%a.log scripts/score.sh strains7.txt kmers/strains $P/pggb/half/h1.%s.tsv $(pg "$H1")
sbatch $A -c 4 --mem=4G -t 3:00:00 --array=1-7 -J s7pgm2 -o $P/logs7/h2_%a.log scripts/score.sh strains7.txt kmers/strains $P/pggb/half/h2.%s.tsv $(pg "$H2")
sbatch $A -c 4 --mem=4G -t 1:00:00 --array=1-7 -J s7pgc -o $P/logs7/cut_%a.log scripts/score.sh strains7.txt kmers/strains $P/chr1cut/scores.%s.tsv $out/graphs/pggb/chr1/chr1.cut
export EMIT=mhaESC,mm10,DBA2J RK=$K/B.kff BK=$K/R.mm10.kff
sbatch $A -c 4 --mem=24G -t 3:00:00 --array=1-7 -J s7mc -o scores/kmer_mc/logs7/score_%a.log --export=ALL scripts/score.sh strains7.txt kmers/strains scores/kmer_mc/scores.mcdef.%s.tsv $out/graphs/mc/mcdef
sbatch $A -c 4 --mem=4G -t 3:00:00 --array=1-7 -J s7pg1 -o $G/logs7/h1_%a.log --export=ALL scripts/score.sh strains7.txt kmers/strains $G/half/h1.%s.tsv $(pgc "$H1")
sbatch $A -c 4 --mem=4G -t 3:00:00 --array=1-7 -J s7pg2 -o $G/logs7/h2_%a.log --export=ALL scripts/score.sh strains7.txt kmers/strains $G/half/h2.%s.tsv $(pgc "$H2")
sbatch $A -c 4 --mem=4G -t 1:00:00 --array=1-7 -J s7pgy -o scores/kmer_pggb_y/logs7/score_%a.log --export=ALL scripts/score.sh strains7.txt kmers/strains scores/kmer_pggb_y/scores.chrY.%s.tsv $out/graphs/pggb/chrY/chrY   # after kmc7 ended (short: 56 jobs per user)
    # jobs 6668540-6668546 and s7pgy
```

The halves joined in chromosome order, then the PGGB mhaESC scores with the chr1 cut as for the 143 (each file checked: chain and subchain columns identical to BXD1_TyJ's):

```shell
cd $out; P=scores/kmer_pggb_mhaesc G=scores/kmer_pggb
for s in $(cat strains7.txt); do
  { cat $P/pggb/half/h1.$s.tsv; tail -n +2 $P/pggb/half/h2.$s.tsv; } > $P/pggb/scores.pggb.$s.tsv
  { awk -F'\t' '$2!~/^chr1_/' $P/pggb/scores.pggb.$s.tsv; grep -v '^#' $P/chr1cut/scores.$s.tsv; } > $P/scores.pggbcut.$s.tsv
  { cat $G/half/h1.$s.tsv; tail -n +2 $G/half/h2.$s.tsv; } > $G/scores.pggbcut.$s.tsv
  for f in $P/pggb/scores.pggb.$s.tsv:$P/pggb/scores.pggb.BXD1_TyJ.tsv $P/scores.pggbcut.$s.tsv:$P/scores.pggbcut.BXD1_TyJ.tsv $G/scores.pggbcut.$s.tsv:$G/scores.pggbcut.BXD1_TyJ.tsv; do
    [ "$(cut -f2,3 ${f%%:*} | md5sum)" = "$(cut -f2,3 ${f#*:} | md5sum)" ] || { echo "FATAL: ${f%%:*}"; exit 1; }; done
done
    # 175464 rows per pggbcut file
```

Their node coverage: the t2t-mouse packs exist for the 7 (gafpack --partition-size 50000, as the 143); pangosity p1 median on them, with BXD1_TyJ as a control against its column in the 143-sample matrix:

```shell
D=$dir_base; n=mm10+C57BL_6+DBA_2J.p98.s10k; W=$SCR/pang7; mkdir -p $W
for s in BXD1_TyJ BXD221 BXD222 BXD223 BXD224_RwwJ BXD225 BXD226 BXD227; do printf "%s\t%s\n" $s $D/gafpack/$n/$s.pack.gz; done > $W/8samples.pack-list.tsv
PANGOSITY=/lustre/isaac24/proj/UTHSC0007/guarracino/tools/pangosity/target/release/pangosity
sbatch -A ACF-UTHSC0007 -p short -q short -c 16 --mem=200G -t 2:00:00 -J pang7 -o $W/pang7.log --wrap "set -euxo pipefail; \time -v $PANGOSITY --sample-table $W/8samples.pack-list.tsv -p 1 --norm-method median -b $W/8samples.p1.median.bimbam -t 16; pigz -9 $W/8samples.p1.median.bimbam"
    # job 6668995, 10 s; BXD1_TyJ column identical to column 63 of the 143-sample matrix (md5 over 23209567 nodes)
cd $out/inputs/node_coverage
paste -d, <(zcat 143samples.p1.median.bimbam.gz) <(zcat $W/8samples.p1.median.bimbam.gz | cut -d, -f5-11) | pigz -9 -p 8 > 150samples.p1.median.bimbam.gz
{ cat 143samples.pack-list.tsv; tail -n +2 $W/8samples.pack-list.tsv; } > 150samples.pack-list.tsv
    # node, A, T columns identical in both; 150 sample columns on all 23209567 rows; the first 146 fields are the 143-sample matrix
cd $out
sbatch -A ACF-UTHSC0007 -p short -q short -c 4 --mem=30G -t 2:00:00 -J nc150 -o $SCR/nodecov150.log --wrap "NUMBA_CACHE_DIR=$SCR/numba $CT/node_coverage/py3.12-numba0.66.0/bin/python scripts/arm3_seg.py inputs/node_coverage/1_genotype.py inputs/node_coverage/150samples.p1.median.bimbam.gz inputs/node_coverage/meta_mm10.tsv inputs/node_coverage/150samples.pack-list.tsv $SCR/nodecov150 0.1 1e-6 1000000"
    # job 6669053, 4 min 40 s; the 143 identical to calls/node_coverage (143 of 143 files, method renamed); the 7: B 1297-1471 Mb, D 1098-1273 Mb
```

The 4 k-mer methods on 152 strains (the 143, BXD44_RwwJ and BXD90_RwwJ from the BAM route, the 7), into `smoothing/s152`, as the 145-strain run above:

```shell
cd $out; D=smoothing/s152; mkdir -p $D/logs; A="-A ACF-UTHSC0007 -p short -q short"
{ cat strains.txt; printf "BXD44_RwwJ\nBXD90_RwwJ\n"; cat strains7.txt; } > $D/strains152.txt
f() { while read s; do case $s in BXD44_RwwJ|BXD90_RwwJ) echo scores_bam/$1/$2.$s.tsv;; *) echo scores/$1/$2.$s.tsv;; esac; done < $D/strains152.txt; }
f kmer_mc scores.mcdef > $D/files.kmer_mc; f kmer_pggb scores.pggbcut > $D/files.kmer_pggb; f kmer_pggb_y scores.chrY > $D/files.kmer_pggb_y; f kmer_mc_mhaesc scores.mcdef > $D/files.kmer_mc_mhaesc; f kmer_pggb_mhaesc scores.pggbcut > $D/files.kmer_pggb_mhaesc
sbatch $A -c 4 --mem=150G -t 3:00:00 -J s152_mcm -o $D/logs/mhaesc_mc.log --wrap "python3 scripts/smooth_seg.py mcdef graphs/mc/mcdef.coords.tsv $D/mhaesc \$(cat $D/files.kmer_mc_mhaesc)"
sbatch $A -c 4 --mem=150G -t 3:00:00 -J s152_pgm -o $D/logs/mhaesc_pg.log --wrap "python3 scripts/smooth_seg.py pggbcut graphs/pggb/pggbcut.coords.tsv $D/mhaesc \$(cat $D/files.kmer_pggb_mhaesc)"
for x in "mc kmer_mc mcdef graphs/mc/mcdef.coords.tsv mm10mc 10 3 16 0.25 0.0423" "pg kmer_pggb pggbcut graphs/pggb/pggbcut.coords.tsv mm10pg 30 5 16 0.5 0.0418" "pg_y kmer_pggb_y chrY graphs/pggb/pggb_y.coords.tsv mm10pg_y 30 5 16 0.5 0.0418"; do
  set -- $x; k=$1 fl=$D/files.$2 t=$3 c=$4 o=$5; shift 5; split -n l/13 -d $fl $D/fpart.$k.
  b=$(sbatch --parsable $A -c 4 --mem=150G -t 3:00:00 -J s152_bl$k -o $D/logs/bl_$k.log --wrap "python3 scripts/smooth_grid.py bl $t $c $D/bl.$o.json.gz \$(cat $fl)")
  sbatch --dependency=afterok:$b $A -c 2 --mem=32G -t 3:00:00 -J s152_$k -o $D/logs/one_$k.log --wrap "set -euxo pipefail; for p in $D/fpart.$k.*; do python3 scripts/smooth_grid.py one $t $c $D/bl.$o.json.gz $D/$o $* dlocal=off \$(cat \$p); done"
done
    # mc, pg_y and the mhaESC methods jobs 6668997-6669002; pg after the PGGB halves were joined, jobs 6669076-6669077
```

The sequenced BXD221-227 animals are 20-36% heterozygous (GATK H share 0.195-0.360; the 143: median 0, max 0.171): their short runs sit in their H regions (GATK H at 22-33% of them, B/D at 4-5.5%; inbred strains H 0%, B/D 13-14%) and raised the kmer_mc blacklist from 9032 to 11391 subchains.
The blacklist from the 145 inbred strains only (decided 2026-11-26), for all 152, in `smoothing/s152b`: smooth_seg.py blfrom=, and the 145-strain blacklists of `smoothing/s145` for smooth_grid.py one:

```shell
cd $out; S=smoothing/s152; D=smoothing/s152b; mkdir -p $D/logs; A="-A ACF-UTHSC0007 -p short -q short"
{ cat strains.txt; printf "BXD44_RwwJ\nBXD90_RwwJ\n"; } > $D/inbred145.txt   # the strains of smoothing/s145
sbatch $A -c 4 --mem=150G -t 3:00:00 -J s152b_mcm -o $D/logs/mhaesc_mc.log --wrap "python3 scripts/smooth_seg.py mcdef graphs/mc/mcdef.coords.tsv $D/mhaesc blfrom=$D/inbred145.txt \$(cat $S/files.kmer_mc_mhaesc)"
sbatch $A -c 4 --mem=150G -t 3:00:00 -J s152b_pgm -o $D/logs/mhaesc_pg.log --wrap "python3 scripts/smooth_seg.py pggbcut graphs/pggb/pggbcut.coords.tsv $D/mhaesc blfrom=$D/inbred145.txt \$(cat $S/files.kmer_pggb_mhaesc)"
for x in "mc mcdef graphs/mc/mcdef.coords.tsv mm10mc 10 3 16 0.25 0.0423" "pg pggbcut graphs/pggb/pggbcut.coords.tsv mm10pg 30 5 16 0.5 0.0418" "pg_y chrY graphs/pggb/pggb_y.coords.tsv mm10pg_y 30 5 16 0.5 0.0418"; do
  set -- $x; k=$1 t=$2 c=$3 o=$4; shift 4
  sbatch $A -c 2 --mem=32G -t 3:00:00 -J s152b_$k -o $D/logs/one_$k.log --wrap "set -euxo pipefail; for p in $S/fpart.$k.*; do python3 scripts/smooth_grid.py one $t $c smoothing/s145/bl.$o.json.gz $D/$o $* dlocal=off \$(cat \$p); done"
done
    # jobs 6669170-6669174, 13 s to 26 min; mhaESC blacklists from 145 of 152 strains: MC 5196, PGGB 5571 subchains in short runs of >= 3
    # the 145 inbred strains: 725 of 725 files (5 per strain) identical to smoothing/s145
    # smooth_seg.py without blfrom=: the commit before the option and now give identical files on 5 strains (scratch ssab, job 6669251)
    # the 7 against GATK every 100 kb, blacklist from all 152 (s152) vs from the 145 inbred (s152b): kmer_mc H recall 0.9950 vs 0.9955, H precision 0.9996 vs 0.9995, B/D 0.99997 both;
    # kmer_pggb 0.9945 vs 0.9946, 0.9994 both, B/D 0.99997 both; kmer_mc_mhaesc B/D 0.99563 both, kmer_pggb_mhaesc 0.99608 both: s152b is the one to install
```

Installed for 150 strains (the 143 and BXD221-227; BXD44_RwwJ and BXD90_RwwJ wait for node coverage), user 2026-11-27; the GATK files of BXD224, BXD44 and BXD90 renamed to the k-mer names (BXD224_RwwJ, BXD44_RwwJ, BXD90_RwwJ), which gatk_seg.py gives with the 9 names added to kmer_names.txt:

```shell
# ISAAC
cd $out; D=smoothing/s152b; N=$SCR/nodecov150; { cat strains.txt; cat strains7.txt; } > $D/strains150.txt
ex() { awk -F'\t' -v m=$1 -v n=$2 'BEGIN{OFS="\t"} NR==1{print; next} $1==m{$1=n; print}' $3 > $4; }
while read s; do
  ex n10_b3_s16_r0.25_h_nl kmer_mc $D/mm10mc/mcdef.$s.seg.tsv calls/kmer_mc/kmer_mc.$s.seg.tsv
  ex n30_b5_s16_r0.5_h_nl kmer_pggb $D/mm10pg/pggbcut.$s.seg.tsv calls/kmer_pggb/kmer_pggb.$s.seg.tsv
  awk -F'\t' 'BEGIN{OFS="\t"} NR>1 && $1=="n30_b5_s16_r0.5_h_nl"{$1="kmer_pggb"; print}' $D/mm10pg_y/chrY.$s.seg.tsv >> calls/kmer_pggb/kmer_pggb.$s.seg.tsv
  ex hmm_scaled_neff20_bl kmer_mc_mhaesc $D/mhaesc/mcdef.$s.seg.tsv calls/kmer_mc_mhaesc/kmer_mc_mhaesc.$s.seg.tsv
  ex hmm_scaled_neff20_bl kmer_pggb_mhaesc $D/mhaesc/pggbcut.$s.seg.tsv calls/kmer_pggb_mhaesc/kmer_pggb_mhaesc.$s.seg.tsv
  ex e0.1_r1e-6_mb1000000 node_coverage $N/nodecov.$s.seg.tsv calls/node_coverage/node_coverage.$s.seg.tsv
done < $D/strains150.txt
# local
for d in kmer_mc kmer_pggb kmer_mc_mhaesc kmer_pggb_mhaesc node_coverage; do rsync -a $I/calls/$d calls/; done
    # 150 files per method; the 143 changed: kmer_mc 73, kmer_pggb 7, kmer_mc_mhaesc 8, kmer_pggb_mhaesc 2, node_coverage 0 (kmer files identical to the 145-strain run)
    # chry.py: 152 strains, the 7 male, D; consensus, kmer_mc, kmer_pggb and GATK the same Y call in 149 of 149 males with all 4 (D 135, B 14)
    # page: mosaic.py nogn=BXD221,...,BXD227 (GeneNetwork has no column for them; epoch by the short name, BXD224 for BXD224_RwwJ)
```


BXD44_RwwJ and BXD90_RwwJ from the 10x BAMs (their FASTQ archives are truncated: BXD44 R1 16.8 GB, R2 43.5 GB; BXD90 R2 13.9 GB, R1 37.9 GB), and BXD45_RwwJ the same way as a control against its FASTQ (R1 in the BAMs lacks the 10x barcode): every primary read of the BAM to an uncompressed FASTQ on scratch, KMC as for the other strains, the FASTQ removed in the same job, 2026-11-25.
Tried first: samtools collate for pairs (111 GB of temporary files and 3.3 GB of FASTQ in 11 minutes); samtools fastq piped to bgzip -l 9 (15.3 GB of about 75 in 48 minutes, bgzip on all 16 cores); KMC -fbam (the same k-mer counts as the FASTQ on a 500 kb chr19 slice, 110619 reads, but on a whole BAM 1.6% CPU and no bins after 19 minutes); KMC on a FIFO ("is not a file").

```shell
# ISAAC
W=$SCR/reads; mkdir -p $W; ST=$CT/pggb/0.7.4/bin/samtools; B=/lustre/isaac24/proj/UTHSC0007/DNA_seq_bam_files
cd $out && mkdir -p kmers/bam_route && : > $W/fq.list; i=0
for x in 4512-JFI-0363_BXD44_RwwJ:BXD44_RwwJ 4512-JFI-0395_BXD090_RwwJ:BXD90_RwwJ 4512-JFI-0486_BXD045_RwwJ:BXD45_RwwJ; do b=${x%%:*}; n=${x#*:}; i=$((i+1)); printf "%s\t%s\n" $n $W/$n.fastq >> $W/fq.list; sbatch -A ACF-UTHSC0007 -p short -q short -c 24 --mem 120G -t 3:00:00 -J kmcfq_$n -o $W/kmcfq_$n.log --wrap "set -euxo pipefail; $ST fastq -@ 8 -F 0x900 -n $B/${b}_phased_possorted_bam.bam > $W/$n.fastq; SLURM_ARRAY_TASK_ID=$i bash scripts/kmc.sh $W/fq.list kmers/bam_route; rm $W/$n.fastq"; done
    # 21-22 minutes each; reads: BXD44 810775604, BXD90 826904946, BXD45 698586080; unique counted k-mers 3091409345, 3197823285, 2832039446
```

The 3 strains scored on the 4 k-mer arms as above, in `scores_bam/` (`--export=ALL,EMIT=a,b,c` splits EMIT at its commas: export first):

```shell
cd $out; printf "BXD44_RwwJ\nBXD90_RwwJ\nBXD45_RwwJ\n" > bam_strains.txt; S=scores_bam; mkdir -p $S/kmer_mc/logs $S/kmer_mc_mhaesc/logs $S/kmer_pggb/logs $S/kmer_pggb_mhaesc/pggb $S/kmer_pggb_mhaesc/chr1cut $S/kmer_pggb_mhaesc/logs $S/kmer_pggb_y/logs
sbatch $A -p short -q short -c 4 --mem=24G -t 3:00:00 --array=1-3 -J bmcm -o $S/kmer_mc_mhaesc/logs/score_%a.log scripts/score.sh bam_strains.txt kmers/bam_route $S/kmer_mc_mhaesc/scores.mcdef.%s.tsv $out/graphs/mc/mcdef
sbatch $A -c 4 --mem=4G -t 4:00:00 --array=1-3 -J bpgm -o $S/kmer_pggb_mhaesc/logs/pggb_%a.log scripts/score.sh bam_strains.txt kmers/bam_route $S/kmer_pggb_mhaesc/pggb/scores.pggb.%s.tsv $(for c in $(cut -f1 chroms20.tsv); do echo $out/graphs/pggb/$c/$c; done)
sbatch $A -p short -q short -c 4 --mem=4G -t 1:00:00 --array=1-3 -J bpgc -o $S/kmer_pggb_mhaesc/logs/cut_%a.log scripts/score.sh bam_strains.txt kmers/bam_route $S/kmer_pggb_mhaesc/chr1cut/scores.%s.tsv $out/graphs/pggb/chr1/chr1.cut
K=$out/kmers/founders; export EMIT=mhaESC,mm10,DBA2J RK=$K/B.kff BK=$K/R.mm10.kff
sbatch $A -p short -q short -c 4 --mem=24G -t 3:00:00 --array=1-3 -J bmc -o $S/kmer_mc/logs/score_%a.log --export=ALL scripts/score.sh bam_strains.txt kmers/bam_route $S/kmer_mc/scores.mcdef.%s.tsv $out/graphs/mc/mcdef
sbatch $A -c 4 --mem=4G -t 8:00:00 --array=1-3 -J bpg -o $S/kmer_pggb/logs/pggb_%a.log --export=ALL scripts/score.sh bam_strains.txt kmers/bam_route $S/kmer_pggb/scores.pggbcut.%s.tsv $(for c in $(cut -f1 chroms20.tsv); do [ $c = chr1 ] && echo $out/graphs/pggb/chr1/chr1.cut || echo $out/graphs/pggb/$c/$c; done)
sbatch $A -p short -q short -c 4 --mem=4G -t 1:00:00 --array=1-3 -J bpgy -o $S/kmer_pggb_y/logs/score_%a.log --export=ALL scripts/score.sh bam_strains.txt kmers/bam_route $S/kmer_pggb_y/scores.chrY.%s.tsv $out/graphs/pggb/chrY/chrY   # the PGGB chrY graph (kmer_pggb on chrY, below), job 6668332, 9 minutes per strain; BXD45 BAM vs FASTQ: 186 of 186 subchains with k-mers the same sign of score_B - score_D
    # jobs 6665750, 6665752, 6665753, 6665766, 6665767; bpgm tasks 2-3 (BXD90, BXD45) hit the 4 h limit, rerun with -t 8:00:00 on campus; MC arms 11 minutes per strain; coverage BXD44 23, BXD90 22, BXD45 21 (21 from its FASTQ)
    # control BXD45, BAM route vs FASTQ, 182551 subchains, 159415 with k-mers: kmer_mc 152490 rows identical, the sign of score_B - score_D agrees in 159131 (0.99822), B/D flips 173;
    # kmer_mc_mhaesc 159183 (0.99854), flips 132; the flips sit on all chromosomes (chrX 18 at most) in subchains with few k-mers (median 7 vs 142) and a small margin (median 2 vs 211.2)
```

The 4 k-mer methods again on 145 strains (the 143 plus BXD44_RwwJ and BXD90_RwwJ from the BAM route), into `smoothing/s145`, the same parameters; the blacklist counts the other strains, so the 143 can change (2026-11-26, nothing installed yet):

```shell
cd $out; D=smoothing/s145; mkdir -p $D/logs; A="-A ACF-UTHSC0007 -p short -q short"
for s in BXD44_RwwJ BXD90_RwwJ; do P=scores_bam/kmer_pggb_mhaesc; { awk -F'\t' '$2!~/^chr1_/' $P/pggb/scores.pggb.$s.tsv; grep -v '^#' $P/chr1cut/scores.$s.tsv; } > $P/scores.pggbcut.$s.tsv; done
{ cat strains.txt; printf "BXD44_RwwJ\nBXD90_RwwJ\n"; } > $D/strains145.txt
f() { while read s; do case $s in BXD44_RwwJ|BXD90_RwwJ) echo scores_bam/$1/$2.$s.tsv;; *) echo scores/$1/$2.$s.tsv;; esac; done < $D/strains145.txt; }
f kmer_mc scores.mcdef > $D/files.kmer_mc; f kmer_pggb scores.pggbcut > $D/files.kmer_pggb; f kmer_pggb_y scores.chrY > $D/files.kmer_pggb_y; f kmer_mc_mhaesc scores.mcdef > $D/files.kmer_mc_mhaesc; f kmer_pggb_mhaesc scores.pggbcut > $D/files.kmer_pggb_mhaesc
sbatch $A -c 4 --mem=150G -t 3:00:00 -J s145_mcm -o $D/logs/mhaesc_mc.log --wrap "python3 scripts/smooth_seg.py mcdef graphs/mc/mcdef.coords.tsv $D/mhaesc \$(cat $D/files.kmer_mc_mhaesc)"
sbatch $A -c 4 --mem=150G -t 3:00:00 -J s145_pgm -o $D/logs/mhaesc_pg.log --wrap "python3 scripts/smooth_seg.py pggbcut graphs/pggb/pggbcut.coords.tsv $D/mhaesc \$(cat $D/files.kmer_pggb_mhaesc)"
for x in "mc kmer_mc mcdef graphs/mc/mcdef.coords.tsv mm10mc 10 3 16 0.25 0.0423" "pg kmer_pggb pggbcut graphs/pggb/pggbcut.coords.tsv mm10pg 30 5 16 0.5 0.0418" "pg_y kmer_pggb_y chrY graphs/pggb/pggb_y.coords.tsv mm10pg_y 30 5 16 0.5 0.0418"; do
  set -- $x; k=$1 fl=$D/files.$2 t=$3 c=$4 o=$5; shift 5; split -n l/13 -d $fl $D/fpart.$k.
  b=$(sbatch --parsable $A -c 4 --mem=150G -t 3:00:00 -J s145_bl$k -o $D/logs/bl_$k.log --wrap "python3 scripts/smooth_grid.py bl $t $c $D/bl.$o.json.gz \$(cat $fl)")
  sbatch --dependency=afterok:$b $A -c 2 --mem=32G -t 3:00:00 -J s145_$k -o $D/logs/one_$k.log --wrap "set -euxo pipefail; for p in $D/fpart.$k.*; do python3 scripts/smooth_grid.py one $t $c $D/bl.$o.json.gz $D/$o $* dlocal=off \$(cat \$p); done"
done
    # jobs 6668368-6668375
    # 12 to 27 minutes per job on short; against the installed 143-strain calls, the same 143 strains (scratchpad s145cmp.py):
    # kmer_mc 30.8 Mb in 73 strains, almost all call edges and gaps filled around tiny H pieces that enter the blacklist (BXD168, BXD60 chr16 46.04 Mb, 3 kb); B/D to D/B on autosomes at most 6.9 kb per piece (BXD175 chr14 6.4 kb), chrY 82-83 Mb (segmental duplications) 1.6 Mb in BXD24, BXD9
    # kmer_pggb 1.79 Mb in 7 strains (chr7 83.88-84.18 Mb segment start); kmer_mc_mhaesc 8.7 Mb in 8 strains, kmer_pggb_mhaesc 0.8 Mb in 2 (segment edges, islands of 5.6-55 kb removed)
    # control: smooth_seg.py on the 143 strains alone (smoothing/s143/mhaesc, jobs 6668379-6668380) gives the installed kmer_mc_mhaesc and kmer_pggb_mhaesc calls, 286 of 286 files identical
    # the 143 against GATK every 100 kb (h_eval.py), smoothed on 143 vs 145 strains: kmer_mc H recall 0.9954, H precision 0.9948, B/D 0.99988 in both (B/D windows 1932460 vs 1932459); kmer_pggb 0.9891, 0.9948, 0.99995 in both (1896634 vs 1896624)
```

Founder and mm10 k-mer sets, whole assemblies, k=29:

```shell
mkdir -p kmers/founders
$KMC -k29 -fm -ci1 -cs255 -m64 -t24 $BFA  kmers/founders/B.k29 $TMPDIR
$KMC -k29 -fm -ci1 -cs255 -m64 -t24 $DFA  kmers/founders/D.k29 $TMPDIR
$KMC -k29 -fm -ci1 -cs255 -m64 -t24 $MM10 kmers/founders/R.k29 $TMPDIR
for x in R:R.mm10 B:B D:D; do ${KMC}_tools -t24 transform kmers/founders/${x%%:*}.k29 reduce kmers/founders/${x#*:} -ci1 -cs255 -okff; done
    # R.mm10.kff 19498689635   B.kff 19496904008   D.kff 19581298250 bytes
```

## PGGB graph

One graph per chromosome, extracted on its mm10 range, with indexes and subchain coordinates:

```shell
# ISAAC
cd $out
while read c l; do sbatch $A -c 4 -J b.$c scripts/build.sh $c $l; done < chroms20.tsv
# chr1, after b.chr1 ends: the founder paths jump from mm10 88.29 Mb back to 3.005 Mb into one 85 Mb subchain, and cut_jumps.py drops the jump
sbatch $A -c 4 scripts/build.sh chr1 195471971 cut
    # chr1      subchains  8520   max 85281409 bp
    # chr1.cut  subchains 14808   max   632819 bp
{ printf "$H"; cat graphs/pggb/chr*/chr*[0-9X].coords.tsv; } > graphs/pggb/pggb.coords.tsv
    # 169175 subchains over 20 chromosomes
{ head -1 graphs/pggb/pggb.coords.tsv; tail -n +2 graphs/pggb/pggb.coords.tsv | awk '$1!~/^chr1_/'; cat graphs/pggb/chr1/chr1.cut.coords.tsv; } > graphs/pggb/pggbcut.coords.tsv
```

## Minigraph-Cactus graph

`mc.sh` writes the founder FASTAs without the PanSN prefix, then runs cactus-pangenome with default clip and mm10 as reference:

```shell
# ISAAC
cd $dir_base/mc
sbatch -A ACF-UTHSC0007 -p campus-bigmem -q campus-bigmem -c 48 -t 24:00:00 $out/scripts/mc.sh out mm10-B-D mm10
    # 3:06:48 wall, 109837360 kB max RSS
    # clipped: DBA2J 372444522 bp (12.704%), mhaESC 226600497 bp (8.172%), mm10 0
# cactus is not deterministic: out/mm10-B-D.gfa.gz is the record, indexed again with the vg lines of scripts/build.sh
mkdir -p $out/graphs/mc; for x in gbz dist hapl; do ln -s $PWD/out/mm10-B-D.$x $out/graphs/mc/mcdef.$x; done
$VG haplotypes -i $out/graphs/mc/mcdef.hapl --statistics mm10 $out/graphs/mc/mcdef.gbz |
  awk -v H="$H" 'BEGIN{OFS="\t"; printf H} $1=="C"{h=$2; split($3,a,/[:-]/)} $1=="N"||$1=="F"{print h, $2, a[1], a[2]+$3, a[2]+$4}' > $out/graphs/mc/mcdef.coords.tsv
    # 182594 subchains, 14960 on chr1, max 2137944 bp
```

## Error rates

Error rates of the emission model from real DBA/2J Illumina reads (20 ENA runs), counted like the strains and scored on the MC graph, where every subchain is D.
`scripts/smooth_seg.py` has the fitted values as `RATES`:

```shell
# ISAAC
mkdir -p $out/kmers/dba_real $out/scores/dba_real && cd $out/kmers/dba_real
for r in ERR032159 ERR118266 ERR118282 ERR118322 ERR118314 ERR118306 ERR118290 ERR118298 ERR089750 ERR089790 ERR089798 ERR089774 ERR118274 ERR134264 ERR089758 ERR089782 ERR148500 ERR137449 ERR089766 ERR137433; do
  curl -sS --retry 5 -o $r.sra https://sra-pub-run-odp.s3.amazonaws.com/sra/$r/$r
  $CT/sra-tools/3.2.1/bin/fasterq-dump --split-files --outdir . $r.sra && rm $r.sra
done
printf "dbareal\t%s\n" $(ls $PWD/*.fastq | paste -sd,) > list.txt
sbatch $A -c 14 --array=1 $out/scripts/kmc.sh list.txt .
echo dbareal > s.txt
sbatch $A -c 4 --mem=24G -t 2:00:00 --array=1 $out/scripts/score.sh s.txt . $out/scores/dba_real/scores.real_mcdef_D.tsv $out/graphs/mc/mcdef
# no C57BL/6J short reads on ISAAC, so we fit the D side only
python3 $out/scripts/fit_rates.py --d-control $out/scores/dba_real/scores.real_mcdef_D.tsv --out $out/scores/dba_real/rates.real.mcdef.tsv
    # fn 0.037542178  rho_fn 0.14877011  fp_0 0.0068590326  rho_fp_0 0.029586329  fp_1 0.98369609  rho_fp_1 0.058825713
```

## Scoring

One job per strain on 4 cores, 24 GB for the MC graph, 4 GB for a PGGB chromosome graph.
B = mhaESC (`score.sh` default) on MC and PGGB, with chr1 of the PGGB evidence from the cut graph:

```shell
# ISAAC
cd $out
M=scores/kmer_mc_mhaesc P=scores/kmer_pggb_mhaesc; mkdir -p $M $P/pggb $P/chr1cut
sbatch $A -c 4 --mem=24G -t 2:00:00 --array=1-96%48 scripts/score.sh strains.txt kmers/strains $M/scores.mcdef.%s.tsv $out/graphs/mc/mcdef
sbatch $A -c 4 --mem=4G -t 4:00:00 --array=1-96%48 scripts/score.sh strains.txt kmers/strains $P/pggb/scores.pggb.%s.tsv $(for c in $(cut -f1 chroms20.tsv); do echo $out/graphs/pggb/$c/$c; done)
sbatch $A -c 4 --mem=4G -t 1:00:00 --array=1-96%48 scripts/score.sh strains.txt kmers/strains $P/chr1cut/scores.%s.tsv $out/graphs/pggb/chr1/chr1.cut
# then the same three with --array=97-143%48
for f in $P/chr1cut/scores.*.tsv; do s=${f##*/scores.}; s=${s%.tsv}; { awk -F'\t' '$2!~/^chr1_/' $P/pggb/scores.pggb.$s.tsv; grep -v '^#' $f; } > $P/scores.pggbcut.$s.tsv; done
    # 175463 subchains per strain
```

B = mm10, the graph's mm10 path emitted as B, with the mhaESC k-mers as the reference set and the mm10 k-mers as the B set:

```shell
K=$out/kmers/founders; export EMIT=mhaESC,mm10,DBA2J RK=$K/B.kff BK=$K/R.mm10.kff
mkdir -p scores/kmer_mc/logs scores/kmer_pggb/logs
sbatch $A -c 4 --mem=24G -t 3:00:00 --array=1-96%48 -J mm10b -o scores/kmer_mc/logs/score_%a.log --export=ALL scripts/score.sh strains.txt kmers/strains scores/kmer_mc/scores.mcdef.%s.tsv $out/graphs/mc/mcdef
sbatch $A -c 4 --mem=4G -t 8:00:00 --array=1-96%48 -J mm10bp -o scores/kmer_pggb/logs/pggb_%a.log --export=ALL scripts/score.sh strains.txt kmers/strains scores/kmer_pggb/scores.pggbcut.%s.tsv $(for c in $(cut -f1 chroms20.tsv); do [ $c = chr1 ] && echo $out/graphs/pggb/chr1/chr1.cut || echo $out/graphs/pggb/$c/$c; done)
# then both with --array=97-143%48
```

## Smoothing

`smooth_seg.py` writes B/D segments per strain for every method, one HMM per chain, with a gap between two different calls left unknown.
B = mhaESC, method `hmm_scaled_neff20_bl`: Haldane distance transition, votes only from subchains with n_eff >= 20, without subchains whose short runs recur in 3 or more other strains:

```shell
# ISAAC
cd $out
sbatch $A -c 12 -t 6:00:00 --wrap "python3 scripts/smooth_seg.py mcdef graphs/mc/mcdef.coords.tsv smoothing/mhaesc scores/kmer_mc_mhaesc/scores.mcdef.*.tsv"
sbatch $A -c 12 -t 6:00:00 --wrap "python3 scripts/smooth_seg.py pggbcut graphs/pggb/pggbcut.coords.tsv smoothing/mhaesc scores/kmer_pggb_mhaesc/scores.pggbcut.*.tsv"
```

B = mm10, `smooth_grid.py` over n_eff, blacklist minimum strains, short-run length and recombination rate factor, in `smoothing/grid/` for every arm and in `smoothing/grid2/` on a finer grid for the MC arm:

```shell
bash scripts/grid_submit.sh
export GRID_MAXLEN=16,24,32 GRID_NEFF=5,8,10,12 GRID_BLMIN=1,2,3 GRID_RATEF=0.25,0.35,0.5
mkdir -p smoothing/grid2/logs
b=$(sbatch --parsable $A -c 12 -t 6:00:00 -J bl2_mm10mc -o smoothing/grid2/logs/bl_mm10mc.log --wrap "python3 scripts/smooth_grid.py bl mcdef graphs/mc/mcdef.coords.tsv smoothing/grid2/bl.mm10mc.json.gz scores/kmer_mc/scores.mcdef.*.tsv")
sbatch $A -c 4 -t 12:00:00 -J grid2_mm10mc -o smoothing/grid2/logs/grid_mm10mc.%a.log --array=0-12 --dependency=afterok:$b --wrap "p=\$(printf smoothing/grid/part.%02d \$SLURM_ARRAY_TASK_ID); python3 scripts/smooth_grid.py grid mcdef graphs/mc/mcdef.coords.tsv smoothing/grid2/bl.mm10mc.json.gz smoothing/grid2/mm10mc \$(sed 's|^|scores/kmer_mc/scores.mcdef.|;s|\$|.tsv|' \$p)"
```

The four k-mer methods: the mm10 variants were chosen on the tune strains on 2026-10-21 (`fixed/sweep_grid2.fixed-20261020.tsv`, `fixed/sweep_grid.fixed-20261020.tsv`), then again by cross-validation on 2026-11-24 (below): kmer_mc the same, kmer_pggb n30_b5_s16_r0.5.

The two mm10 variants with a third state H, where the reads hold the diagnostic k-mers of both parents (residual heterozygosity).
D k-mers that mhaESC also carries in the subchain are left out (`dlocal=off`): every strain has them, B or D, where mm10 differs from mhaESC (2026-11-24).
At chr1 183.0-183.6 Mb (Disp1), chr7 3.0-3.3 Mb (Nlrp12) and chr10 7.45-7.65 Mb (Lrp11) mm39, mhaESC and the C57BL/6J T2T of Keane carry the same sequence, so mm10 was fixed in mm39; at chr8 20.0 Mb (Gm21119) mm10 and mm39 hold about 2 copies of a 200 kb repeat, mhaESC and the Keane T2T 17 alignments each (the same query intervals), both DBA/2J assemblies 39.
With them, kmer_mc called H in 61-81 strains at each of these 4 places where the reads GATK saw hold one allele.
The mm10 regions against mm39 and mhaESC (same chromosome, primary alignments):

```shell
# ISAAC
module load samtools/1.16.1-gcc
MM=/lustre/isaac24/proj/UTHSC0007/guarracino/condatools/minimap2/2.30/bin/minimap2; AS=$dir_base/assemblies; W=$SCR/spot_asm
mkdir -p $W && cd $W
for r in chr1:183000000-183600000 chr7:3000000-3300000 chr8:19950000-20150000 chr10:7450000-7650000; do c=${r%%:*}; n=$(echo $r | tr ':-' '__'); samtools faidx $AS/mm10.pansn.fa.gz "mm10#1#$r" > $n.mm10.fa; samtools faidx $AS/mm39.pansn.fa.gz "mm39#1#$c" > mm39.$c.fa; samtools faidx $AS/mhaESC.C57BL_6.fa.gz "mhaESC#1#$(printf Chr%02d ${c#chr})" > mha.$c.fa; for t in mm39 mha; do $MM -cx asm5 --cs -t 4 $t.$c.fa $n.mm10.fa > $n.vs_$t.paf; done; done
python3 $out/scripts/asm_diff.py $W
    # chr7 vs mm39: 383 mismatches, mm10-only indels +154, +75, +121, +120, +1098 (3270404), +90, -236; vs mhaESC 384 and the same indels
    # chr10 vs mm39 222 and +56, +547; vs mhaESC 220 and the same; chr1 vs mm39 610, vs mhaESC 691; chr8 vs mm39 0 differences, vs mhaESC 4 mismatches
for t in mm10 mm39 mha; do $MM -x asm5 -t 8 -d whole.$t.mmi $([ $t = mha ] && echo $AS/mhaESC.C57BL_6.fa.gz || echo $AS/$t.pansn.fa.gz); $MM -x asm5 -N 50 -p 0.5 -t 8 whole.$t.mmi chr8_19950000_20150000.mm10.fa > chr8.whole_$t.paf; awk '$4-$3 >= 5000 {n++; s+=$4-$3} END {print n, s}' chr8.whole_$t.paf; done
    # alignments >= 5 kb of the 200 kb, query bp: mm10 3, 432480; mm39 2, 386808; mhaESC 17, 3210241
```

Independent assemblies from Macias-Velasco et al. 2026 (Nat Genet, Supplementary Table 1): the C57BL/6J T2T of Keane, C57BL/6NJ and DBA/2J v3 (Sanger), against the 4 places, the chr8 repeat and the two GN markers whose call follows the breeding epoch (Cfap65 rs31890646, Fancc rsm10000009880), 2026-11-25:

```shell
# ISAAC
ST=$CT/pggb/0.7.4/bin/samtools; BG=$CT/pggb/0.7.4/bin/bgzip; MM=$CT/minimap2/2.30/bin/minimap2; AS=$dir_base/assemblies; D=$SCR/ncbi
mkdir -p $D && cd $D
for a in GCA/964/188/535/GCA_964188535.1_C57BL_6J_T2T_v1 GCA/921/998/315/GCA_921998315.2_DBA_2J_v3 GCA/921/999/865/GCA_921999865.2_C57BL_6NJ_v3; do x=$(basename $a); wget -nv -c https://ftp.ncbi.nlm.nih.gov/genomes/all/$a/${x}_genomic.fna.gz; wget -nv -O $x.md5checksums.txt https://ftp.ncbi.nlm.nih.gov/genomes/all/$a/md5checksums.txt; grep " ./${x}_genomic.fna.gz$" $x.md5checksums.txt | sed 's| \./| |' | md5sum -c -; done
for x in GCA_964188535.1_C57BL_6J_T2T_v1 GCA_921998315.2_DBA_2J_v3 GCA_921999865.2_C57BL_6NJ_v3; do n=$(echo $x | sed 's/^GCA_[0-9.]*_//'); sbatch $A -c 8 -t 2:00:00 --wrap "zcat $D/${x}_genomic.fna.gz | awk -v n=$n '/^>/ {if (match(\$0, /chromosome: [0-9XYM]+/)) print \">\" n \"#1#chr\" substr(\$0, RSTART + 12, RLENGTH - 12); else print \">\" n \"#1#\" substr(\$1, 2); next} {print}' | $BG -l 9 -@ 8 > $AS/$n.pansn.fa.gz; $ST faidx $AS/$n.pansn.fa.gz"; done
    # sequences, bp (as in the NCBI files): C57BL_6J_T2T_v1 237, 2731306900; DBA_2J_v3 352, 2603173077; C57BL_6NJ_v3 208, 2514609828
W=$SCR/asm_check; mkdir -p $W/q $W/paf $W/copies && cd $W
for r in chr1:183000000-183600000 chr7:3000000-3300000 chr8:19950000-20150000 chr10:7450000-7650000 chr1:74911505-74921505 chr13:63386552-63396552; do $ST faidx $AS/mm10.pansn.fa.gz "mm10#1#$r" > q/$(echo $r | tr ':-' '__').fa; done
for t in mm10:$AS/mm10.pansn.fa.gz mm39:$AS/mm39.pansn.fa.gz mhaESC:$BFA C57BL_6J_T2T_v1:$AS/C57BL_6J_T2T_v1.pansn.fa.gz C57BL_6NJ_v3:$AS/C57BL_6NJ_v3.pansn.fa.gz DBA_2J_v3:$AS/DBA_2J_v3.pansn.fa.gz DBA_2J_ours:$DFA; do n=${t%%:*}; sbatch $A -c 8 -t 4:00:00 -J ac_$n -o $n.log --wrap "$MM -x asm5 -t 8 -d $n.mmi ${t#*:}; for q in q/*.fa; do $MM -cx asm5 --cs -t 8 $n.mmi \$q > paf/\$(basename \$q .fa).vs_$n.paf; done; $MM -x asm5 -N 50 -p 0.5 -t 8 $n.mmi q/chr8_19950000_20150000.fa > copies/chr8.$n.paf; rm $n.mmi"; done
python3 $out/scripts/asm_diff.py paf chr1:74916505 chr13:63391552 copies=copies tsv=asm_check.tsv
scp isaac:$SCR/asm_check/asm_check.tsv $R/fixed/asm_check.tsv   # local, for the page
    # whole assemblies, primary alignments; mismatches against mm10 (mm10 against itself: 0 everywhere); at the two SNPs "DBA/2J base" = differs from mm10, same base group as both DBA/2J
    #                    chr1 Disp1   chr7 Nlrp12   chr10 Lrp11   chr8 repeat copies (>= 5 kb, query bp)   Cfap65 chr1:74916505   Fancc chr13:63391552
    # mm39                      610           383           222   2    386808                              same as mm10           same as mm10
    # mhaESC                    691           384           220   17   3210241                             DBA/2J base            same as mm10
    # C57BL_6J_T2T_v1           689           386           238   17   3210241                             same as mm10           same as mm10
    # C57BL_6NJ_v3              696          2542           236   8    354939                              DBA/2J base            same as mm10
    # DBA_2J_v3                1634           764           840   39   7320614                             DBA/2J base            DBA/2J base
    # DBA_2J_ours              1631           764           840   39   7320614                             DBA/2J base            DBA/2J base
    # mm10                        0             0             0   3    432480                              same as mm10           same as mm10
    # the mm10-only indels of chr1, chr7 and chr10 are in all four C57BL/6 assemblies (chr10 +56 at 7580079, +545 to +549 at 7584913-7584931)
    # GATK at the SNP (calls/gatk_sites/gn_markers_snp.tsv.gz, at_bp) inside calls/consensus blocks, epochs from $EPOCHS (BXD24 = BXD24_TyJ; BXD44, BXD90 no consensus):
    # Cfap65 in B blocks: epochs 1-2 D 18 of 18, epochs 3-6 D 0 of 47; Fancc in D blocks: epochs 1-2 B 0 of 18, epochs 3-6 B 6 of 51 (all 6 in epoch 3)
```

Every GN marker in the 6 other assemblies: whole assemblies aligned to mm10 with minimap2, the marker sites projected with impg, the base read with samtools (`fixed/gn_markers_asm.tsv.gz`, one row per marker: its category and the call of every assembly; user 2026-11-25: minimap2, not wfmash; a marker where both DBA/2J carry the mm10 base is no B/D SNP, "not genotypable"):

```shell
# local: the 21,056 GN markers of $T, 21,055 sites (rsm10000010309 and rsm10000009804 share chr13:40795920)
zcat $T | awk -F'\t' '!/^[#@]/ && $1 != "Chr" {printf "chr%s:%.0f\t%s\n", $1, $4 * 1e6, $2}' > gn_markers.sites.txt
awk -F'\t' '{split($1, a, ":"); print "mm10#1#" a[1] "\t" a[2] - 1 "\t" a[2] "\t" $2}' gn_markers.sites.txt | sort -k1,1 -k2,2n -u -t$'\t' | awk -F'\t' '!seen[$1":"$2]++' > gn_sites.bed
scp gn_markers.sites.txt gn_sites.bed scripts/asm_diff.py isaac:$SCR/impg/
# ISAAC
W=$SCR/impg; cd $W
for t in mm39:$AS/mm39.pansn.fa.gz mhaESC:$BFA C57BL_6J_T2T_v1:$AS/C57BL_6J_T2T_v1.pansn.fa.gz C57BL_6NJ_v3:$AS/C57BL_6NJ_v3.pansn.fa.gz DBA_2J_v3:$AS/DBA_2J_v3.pansn.fa.gz DBA_2J_ours:$DFA; do n=${t%%:*}; sbatch -A ACF-UTHSC0007 -p short -q short -c 16 -t 3:00:00 -J mm_$n -o mm_$n.log --wrap "hostname; date '+%F %T %Z start'; \time -v $MM -cx asm5 --eqx -t 16 $AS/mm10.pansn.fa.gz ${t#*:} > $n.vs_mm10.paf; date '+%F %T %Z end'; wc -l $n.vs_mm10.paf"; done
    # wall time, peak memory, PAF lines: mm39 21 min, 36 GB, 699; mhaESC 52 min, 33 GB, 6461; C57BL_6J_T2T_v1 1 h 39 min, 35 GB, 7074; C57BL_6NJ_v3 11 min, 23 GB, 2847; DBA_2J_v3 38 min, 24 GB, 26009; DBA_2J_ours 1 h 25 min, 45 GB, 27907
sbatch -A ACF-UTHSC0007 -p short -q short -c 8 --mem 32G -t 1:00:00 -J impg_all6 -o impg_all6.log --wrap "set -euxo pipefail; $CT/impg/0.5.0/bin/impg query -i all6.impg -a mm39.vs_mm10.paf mhaESC.vs_mm10.paf C57BL_6J_T2T_v1.vs_mm10.paf C57BL_6NJ_v3.vs_mm10.paf DBA_2J_v3.vs_mm10.paf DBA_2J_ours.vs_mm10.paf -b gn_sites.bed -o bedpe --no-merge --min-transitive-len 1 -l 0 -t 8 2> impg_all6.query.log > gn_sites.bedpe; python3 asm_diff.py impg gn_sites.bedpe gn_sites.bed $ST $AS/mm10.pansn.fa.gz gn_sites.impg.tsv mm39:mm39:$AS/mm39.pansn.fa.gz mhaESC:mhaESC:$BFA C57BL_6J_T2T_v1:C57BL_6J_T2T_v1:$AS/C57BL_6J_T2T_v1.pansn.fa.gz C57BL_6NJ_v3:C57BL_6NJ_v3:$AS/C57BL_6NJ_v3.pansn.fa.gz DBA_2J_v3:DBA_2J_v3:$AS/DBA_2J_v3.pansn.fa.gz DBA_2J_ours:DBA2J:$DFA"
    # 1 min 9 s; 124298 projections of 21055 sites; same as mm10 / differs / indel / not aligned: DBA_2J_ours 1504 / 18088 / 771 / 690, DBA_2J_v3 1502 / 18088 / 772 / 691
    # C57BL/6 differs: mm39 15, C57BL_6J_T2T_v1 2 (not aligned 606: no chrX in this assembly), C57BL_6NJ_v3 250, mhaESC 605
# local
scp isaac:$SCR/impg/gn_sites.impg.tsv .
python3 scripts/asm_diff.py markers gn_sites.impg.tsv sites=gn_markers.sites.txt out=fixed/gn_markers_asm.tsv && bgzip -l 9 -f fixed/gn_markers_asm.tsv
    # markers 21056: B/D SNP 17357; not a B/D SNP 1503; not checked 1468 (both DBA/2J: indel 770, not aligned 688); a C57BL/6 carries the DBA/2J base 727 (mhaESC 477, C57BL_6NJ_v3 116, both 118); the two DBA/2J differ 1
    # the 127 markers checked before in 10 kb minimap2 windows (the same categories): 120 the same; 7 "not a B/D SNP" in the windows are "indel" here: impg projects the site to 2 bp in both DBA/2J, a 1 bp insertion next to it that the window alignment placed elsewhere (rsm10000000019: 19 bp away)
    # GATK on the BXD reads (gn_markers_snp.tsv.gz at_bp): no B/D SNP at the bp in any strain at 1421 of the 1444 markers where DBA_2J_v3 carries the mm10 base; a GATK SNP 1 bp away at 52 of 1444 (261 of 17582 where DBA_2J_v3 differs), so the GN positions are not off by one
    # Cfap65 rs31890646: a C57BL/6 carries the DBA/2J base (mhaESC, C57BL_6NJ_v3); Fancc rsm10000009880: B/D SNP; as in the windows above
```

Cross-validation of fnH, 5 folds of strains (`fixed/cv_folds.tsv`; BXD24 types, BXD48/48a, BXD65/65a/65b, BXD73/73a/73b, BXD128/128a and BXD152/BXD155 each in one fold): fit on the other 4 folds, call the fold; "all" fits on every strain (decided 2026-11-24):

```shell
scp $R/fixed/cv_folds.tsv $I/smoothing/cv/folds.tsv   # from the local repo
mkdir -p smoothing/cv/logs
for a in mc pg; do for k in 0 1 2 3 4 all; do sbatch $A -n 1 -c 2 --mem=128G -t 6:00:00 -J cv_${a}_$k -o smoothing/cv/logs/$a.$k.log --wrap "bash scripts/cv_fnh.sh $a $k smoothing/cv/folds.tsv smoothing/cv"; done; done
# the grid choice (rule, user 2026-11-24: highest pooled B/D agreement with GATK, then the most genome called among variants within 0.00001)
sbatch $A -n 1 -c 1 --mem=16G -t 6:00:00 -J gcv_mc -o smoothing/cv/logs/grid_mc.log --wrap "python3 scripts/grid_cv.py score calls/gatk smoothing/grid2/mm10mc/mcdef smoothing/cv/grid_scores.mc.tsv"
sbatch $A -n 1 -c 1 --mem=16G -t 6:00:00 -J gcv_pg -o smoothing/cv/logs/grid_pg.log --wrap "python3 scripts/grid_cv.py score calls/gatk smoothing/grid/mm10pg/pggbcut smoothing/cv/grid_scores.pg.tsv"
    # fnH per fold: MC 0.0417, 0.0431, 0.0425, 0.0428, 0.0415, all strains 0.0423; PGGB 0.0411, 0.0426, 0.0420, 0.0424, 0.0410, all strains 0.0418
    # each strain called with its fold's fnH, all 143 (h_eval.py): MC H recall 0.9955, precision 0.9949; PGGB 0.9918, 0.9969; B/D agreement 0.99988, 0.99989
# local: scores fetched from $I/smoothing/cv/
python3 scripts/grid_cv.py cv grid_scores.mc.tsv fixed/cv_folds.tsv n10_b3_s16_r0.25
    # n8_b3_s16_r0.25 in all 5 folds, the same scores as n10_b3_s16_r0.25: agreement 0.999876, genome called 0.9544
python3 scripts/grid_cv.py cv grid_scores.pg.tsv fixed/cv_folds.tsv n10_b3_s8_r0.5
    # n30_b5_s16_r0.5 in 4 folds (n30_b5_s8_r0.5 in 1): pooled agreement 0.999943 vs 0.999889, genome called 0.8853 vs 0.9022
```

The calls: fnH fit on all strains (fold "all", from the GATK H subchains), kmer_mc n10_b3_s16_r0.25, kmer_pggb n30_b5_s16_r0.5 (the grid choice on all strains, user 2026-11-24):

```shell
mkdir -p smoothing/h_all/logs
sbatch $A -n 1 -c 2 --mem=16G -t 6:00:00 -J hall_mc -o smoothing/h_all/logs/mc.log --wrap 'for p in smoothing/grid/part.*; do python3 scripts/smooth_grid.py one mcdef graphs/mc/mcdef.coords.tsv smoothing/grid2/bl.mm10mc.json.gz smoothing/h_all/mm10mc 10 3 16 0.25 0.0423 dlocal=off $(sed "s|^|scores/kmer_mc/scores.mcdef.|;s|$|.tsv|" $p); done'
sbatch $A -n 1 -c 2 --mem=16G -t 6:00:00 -J hall_pg -o smoothing/h_all/logs/pg.log --wrap 'for p in smoothing/grid/part.*; do python3 scripts/smooth_grid.py one pggbcut graphs/pggb/pggbcut.coords.tsv smoothing/grid/bl.mm10pg.json.gz smoothing/h_all/mm10pg 30 5 16 0.5 0.0418 dlocal=off $(sed "s|^|scores/kmer_pggb/scores.pggbcut.|;s|$|.tsv|" $p); done'
# against GATK every 100 kb, all strains; the honest scores are the cross-validated ones above
python3 scripts/h_eval.py calls/gatk /dev/null kmer_mc=calls/kmer_mc/kmer_mc:kmer_mc kmer_pggb=calls/kmer_pggb/kmer_pggb:kmer_pggb consensus=calls/consensus/consensus:consensus
    # H recall, H precision, B/D agreement: kmer_mc 0.9955, 0.9972, 0.99988; kmer_pggb 0.9919, 0.9971, 0.99995; consensus 0.9957, 0.9990, 0.99984
    # old lines BXD1-BXD42, H precision: kmer_mc 0.9689, kmer_pggb 0.8367, consensus 0.9920
```

The four k-mer methods:

```shell
extract n10_b3_s16_r0.25_h_nl kmer_mc smoothing/h_all/mm10mc/mcdef.*.seg.tsv
extract n30_b5_s16_r0.5_h_nl kmer_pggb smoothing/h_all/mm10pg/pggbcut.*.seg.tsv
extract hmm_scaled_neff20_bl kmer_mc_mhaesc smoothing/mhaesc/mcdef.*.seg.tsv
extract hmm_scaled_neff20_bl kmer_pggb_mhaesc smoothing/mhaesc/pggbcut.*.seg.tsv
# local
cd $R
for d in kmer_mc kmer_pggb kmer_mc_mhaesc kmer_pggb_mhaesc; do rsync -a $I/calls/$d calls/; done
```

kmer_pggb on chrY (decided 2026-11-25: chrY in every method that can call it): `scripts/build.sh chrY 91744698` stopped at `vg haplotypes` ("top-level chain 0 is a loop"), so we indexed the same graph again with the distance index rooted on the mm10 path; then the scores, blacklist and the PGGB smoothing of chr1-19 and X, appended to calls/kmer_pggb:

```shell
# ISAAC, in graphs/pggb/chrY
VG=/lustre/isaac24/proj/UTHSC0007/guarracino/tools/vg-1.76.1-SUBCHAIN-SCORE-SAMPLENAME/vg
$VG index -j chrY.dist -t 4 -p -P mm10 chrY.gbz
$VG haplotypes -H chrY.hapl -d chrY.dist -r chrY.ri -t 4 chrY.gbz
$VG haplotypes -i chrY.hapl --statistics mm10 chrY.gbz | awk -v c=chrY 'BEGIN{OFS="\t"} $1=="C"{h=$2; split($3,a,/[:-]/)} $1=="N"||$1=="F"{print c"_"h, $2, a[1], a[2]+$3, a[2]+$4}' > chrY.coords.tsv
    # subchains 197 (195 in 0-5 Mb), the longest 86246121 bp (the segmental duplications after 5 Mb)
# ISAAC, in $out; strains 1-55 on short, 56-143 on campus (submit limits per user)
cd $out; S=scores/kmer_pggb_y; K=$out/kmers/founders; mkdir -p $S/logs; export EMIT=mhaESC,mm10,DBA2J RK=$K/B.kff BK=$K/R.mm10.kff
sbatch -A ACF-UTHSC0007 -p short -q short -c 4 --mem=4G -t 2:00:00 --array=1-55%30 -J pgy -o $S/logs/score_%a.log --export=ALL scripts/score.sh strains.txt kmers/strains $S/scores.chrY.%s.tsv $out/graphs/pggb/chrY/chrY
sbatch $A -c 4 --mem=4G -t 2:00:00 --array=56-143%40 -J pgy -o $S/logs/score_%a.log --export=ALL scripts/score.sh strains.txt kmers/strains $S/scores.chrY.%s.tsv $out/graphs/pggb/chrY/chrY
{ head -1 graphs/pggb/pggbcut.coords.tsv; cat graphs/pggb/chrY/chrY.coords.tsv; } > graphs/pggb/pggb_y.coords.tsv
python3 scripts/smooth_grid.py bl chrY graphs/pggb/pggb_y.coords.tsv smoothing/grid/bl.mm10pg_y.json.gz scores/kmer_pggb_y/scores.chrY.*.tsv
for p in smoothing/grid/part.*; do python3 scripts/smooth_grid.py one chrY graphs/pggb/pggb_y.coords.tsv smoothing/grid/bl.mm10pg_y.json.gz smoothing/h_all/mm10pg_y 30 5 16 0.5 0.0418 dlocal=off $(sed "s|^|scores/kmer_pggb_y/scores.chrY.|;s|$|.tsv|" $p); done
for f in smoothing/h_all/mm10pg_y/chrY.*.seg.tsv; do s=$(basename $f .seg.tsv); g=calls/kmer_pggb/kmer_pggb.${s#chrY.}.seg.tsv; grep -q -P '\tchrY\t' $g || awk -F'\t' 'BEGIN{OFS="\t"} NR>1 && $1=="n30_b5_s16_r0.5_h_nl"{$1="kmer_pggb"; print}' $f >> $g; done
    # 143 strains, 171 chrY rows; chr1-19 and X rows unchanged (md5 e68162d0dad8b2d0abd1d63fab7e4dea before and after)
    # Y call in 0-5 Mb: kmer_pggb, kmer_mc, GATK agree in 142 of 142 strains with GATK (D 128, B 14; BXD31_TyJ, female, only 303869 bp called)
    # all 14 B strains: H at chrY:2433663-2443024, an L1Md_F2 LINE of 5.2 kb, 156 kb before H2al2b and H2al2c; kmer_mc calls H there too (2431728-2441374), GATK has no call there
```

## Node coverage

The 2-state HMM of `1_genotype.py` on node presence, unchanged, a run spanning only the first to last node the strain carries, e 0.1, r 1e-6 and minimum block 1 Mb chosen on the tune strains (`fixed/sweep_nodecov.fixed-20261020.tsv`, 2026-10-21):

```shell
# local
zcat $GENO | ssh isaac 'cat > /lustre/isaac24/proj/UTHSC0007/guarracino/t2t-mouse/vg-haplotypes/inputs/genenetwork/BXD_current_rev050423.txt'; rsync -a $EPOCHS $I/inputs/genenetwork/
    # md5 identical on both sides for all 6 files
# ISAAC
cd $out
srun -A ACF-UTHSC0007 -p short -q short -c 4 --mem=15G -t 1:00:00 bash -c "NUMBA_CACHE_DIR=$SCR/numba $CT/node_coverage/py3.12-numba0.66.0/bin/python scripts/arm3_seg.py inputs/node_coverage/1_genotype.py inputs/node_coverage/143samples.p1.median.bimbam.gz inputs/node_coverage/meta_mm10.tsv inputs/node_coverage/143samples.pack-list.tsv $SCR/nodecov 0.1 1e-6 1000000"
    # wrote 143 strains
extract e0.1_r1e-6_mb1000000 node_coverage $SCR/nodecov/nodecov.*.seg.tsv
# local
cd $R
rsync -a $I/calls/node_coverage calls/
```

BXD44_RwwJ and BXD90_RwwJ (decided 2026-11-25: all 145 strains with the same 5 methods): the t2t-mouse chain (`$dir_base/scripts/bwamem_array.sh`, `gfainject_array.sh`, `gafpack_array.sh`) per strain, read pairs from the 10x BAMs (samtools collate; R1 without the 10x barcode); gafpack with `--partition-size 50000`, as 150 of the 151 packs (Command being timed lines of `$dir_base/gafpack/<graph>/gafpack_*.err`; BXD79_RwwJ 20000; gafpack_array.sh said 20000 until 2026-11-25, now 50000):

```shell
# ISAAC
n=mm10+C57BL_6+DBA_2J.p98.s10k; gfa=$dir_base/pggb/$n/mm10+C57BL_6+DBA_2J.fa.gz.W-s10000-l50000-p98-n1-K19-F0.001-xfalse-g30-Y.k23-f0-B10M.h3-G700,1100-j0-e0-d100-I.9800-R0-pfalse-O0.001.smooth.final.gfa
ST=$CT/pggb/0.7.4/bin/samtools; BW=/lustre/isaac24/proj/UTHSC0007/guarracino/tools/bwa-mem2-2.2.1_x64-linux/bwa-mem2.avx; GI=$CT/gfainject/0.2.0/bin/gfainject; GP=/lustre/isaac24/proj/UTHSC0007/guarracino/tools/gafpack/target/release/gafpack
B=/lustre/isaac24/proj/UTHSC0007/DNA_seq_bam_files; W=$SCR/pairs; mkdir -p $W && cd $W
for x in 4512-JFI-0363_BXD44_RwwJ:BXD44_RwwJ 4512-JFI-0395_BXD090_RwwJ:BXD90_RwwJ; do b=${x%%:*}; s=${x#*:}
  j1=$(sbatch --parsable -A ACF-UTHSC0007 -p campus -q campus -c 24 --mem 64G -t 24:00:00 -J pair_$s -o $W/pair_$s.log --wrap "set -euxo pipefail; mkdir -p $W/$s.tmp; $ST collate -@ 16 -u -O $B/${b}_phased_possorted_bam.bam $W/$s.tmp/c | $ST fastq -@ 8 -F 0x900 -n -1 $W/$s.R1.fastq -2 $W/$s.R2.fastq -0 $W/$s.other.fastq -s $W/$s.single.fastq -; rm -rf $W/$s.tmp")
  j2=$(sbatch --parsable --dependency=afterok:$j1 -A ACF-UTHSC0007 -p campus -q campus -c 48 -t 18:00:00 -J bwa_$s -o $W/bwa_$s.log --wrap "set -euxo pipefail; module load samtools/1.16.1-gcc; \\time -v $BW mem -t 42 $dir_base/pggb/mm10+C57BL_6+DBA_2J.fa.gz $W/$s.R1.fastq $W/$s.R2.fastq | awk '"'"'BEGIN {OFS=\"\t\"} /^@/ {print; next} {\$10=\"*\"; \$11=\"*\"; print}'"'"' | samtools view -b -@ 6 - > $dir_base/reads-vs-pangenome/$s.bam; samtools quickcheck $dir_base/reads-vs-pangenome/$s.bam; rm $W/$s.*.fastq")
  j3=$(sbatch --parsable --dependency=afterok:$j2 -A ACF-UTHSC0007 -p campus -q campus -c 24 -t 4:00:00 -J gi_$s -o $W/gi_$s.log --wrap "set -euxo pipefail; \\time -v $GI --gfa $gfa --bam $dir_base/reads-vs-pangenome/$s.bam | gzip -9 > $dir_base/gfainject/$n/$s.gaf.gz")
  sbatch --dependency=afterok:$j3 -A ACF-UTHSC0007 -p long -q long -c 48 -t 3-00:00:00 -J gp_$s -o $W/gp_$s.log --wrap "set -euxo pipefail; \\time -v $GP --gfa $gfa --gaf $dir_base/gfainject/$n/$s.gaf.gz --coverage-column --copy-number --ploidy 1 --partition-size 50000 --diff-cutoff 1000 --use-metis --threads 48 | pigz -9 > $dir_base/gafpack/$n/$s.pack.gz"
done
    # BXD44 jobs 6665968-6665971, BXD90 6665972-6665975; the gzip -9 and pigz -9 of the original chain kept so the inputs match the 143
    # then pangosity per sample (p1, median of the sample's own values: appending samples changes no other column, only column order), arm3_seg.py on 145 columns
    # reads healthy (2026-11-26): BAM quickcheck ok, 828 and 836 M reads (median of all BAMs 842 M); kmer_mc on 145 strains vs GATK 0.99971 and 0.99935, vs GN 0.99816 and 0.99903, vs BC-BXD 0.99659 and 0.99598, inside the range of the 143 (medians 0.99964, 0.99865, 0.99327)
    # gafpack done 2026-12-02 (BXD44 15:29:47, BXD90 12:05:39)
sbatch -A ACF-UTHSC0007 -p short -q short -c 16 --mem=200G -t 3:00:00 -J nc152 -o $SCR/nc152.log scripts/nc152.sh   # pangosity with BXD1_TyJ as control, the 152-sample matrix, arm3_seg.py on 152 columns
```

## GATK calls

Founder SNPs of the joint calls, biallelic, PASS, 0/0 in both C57BL/6J samples and 1/1 in both DBA/2J samples, as genotype tables and as a sites-only VCF:

```shell
# ISAAC
mkdir -p $c/gatk && cd $c/gatk
sbatch -A ACF-UTHSC0007 -p campus -q campus -c 2 --mem=7G -t 6:00:00 --array=1-19 -J gatksites -o sites_%a.log <<'S'
#!/bin/bash
set -euo pipefail
module load bcftools/1.19-gcc
BGZIP=/lustre/isaac24/proj/UTHSC0007/guarracino/condatools/htslib/1.21/bin/bgzip
V=/lustre/isaac24/proj/UTHSC0007/Joint_calling/June_2020/Merged_gvcf_files_autosomes_April_2022_recalibrated_all_variants_PASSED.recode.vcf.gz
c=chr$SLURM_ARRAY_TASK_ID
bcftools view -r $c -f PASS -v snps -m2 -M2 -i 'GT[0]="RR" && GT[1]="RR" && GT[2]="AA" && GT[3]="AA"' $V -Ou \
  | bcftools query -H -f '%CHROM\t%POS[\t%GT]\n' | sed '1s/# //; 1s/\[[0-9]*\]//g; 1s/:GT//g' | $BGZIP -l 9 -@ 2 > sites.$c.tsv.gz
echo "$c $(zcat sites.$c.tsv.gz | wc -l) lines"
S
cat sites_*.log | awk '{s += $2 - 1} END {print s}'
    # 4524185
sbatch -A ACF-UTHSC0007 -p campus -q campus -c 2 --mem=7G -t 6:00:00 --array=1-19 -J gatkvcf -o vcf_%a.log <<'S'
#!/bin/bash
set -euo pipefail
module load bcftools/1.19-gcc
V=/lustre/isaac24/proj/UTHSC0007/Joint_calling/June_2020/Merged_gvcf_files_autosomes_April_2022_recalibrated_all_variants_PASSED.recode.vcf.gz
c=chr$SLURM_ARRAY_TASK_ID
bcftools view -r $c -f PASS -v snps -m2 -M2 -i 'GT[0]="RR" && GT[1]="RR" && GT[2]="AA" && GT[3]="AA"' $V -Ou | bcftools view -G -Oz -o founder.$c.vcf.gz
bcftools index -t founder.$c.vcf.gz
echo "$c $(bcftools index -n founder.$c.vcf.gz) sites"
S
bcftools concat -Oz -o founder.vcf.gz $(for i in $(seq 1 19); do echo founder.chr$i.vcf.gz; done) && bcftools index -t founder.vcf.gz && bcftools index -n founder.vcf.gz && rm founder.chr*.vcf.gz*
    # 4524185
```

chrX from David's all-chromosome joint calls (`Merged_gvcf_files_all_chromosomes_recalibrated_all_variants_PASSED.recode.vcf.gz`: the same 157 samples in the same order, GATK 3.8 HaplotypeCaller, GenotypeGVCFs, VQSR of February 2021; chrX 3567905 records, chrY 238526): the same founder filter, genotype table, AD table and sites-only VCF (decided 2026-11-25: check chrX with our DNA, GATK and expression):

```shell
# ISAAC
cd $c/gatk
sbatch -A ACF-UTHSC0007 -p short -q short -c 2 --mem=7G -t 3:00:00 -J gatkx -o x.log <<"S"
#!/bin/bash
set -euxo pipefail
module load bcftools/1.19-gcc
BGZIP=/lustre/isaac24/proj/UTHSC0007/guarracino/condatools/htslib/1.21/bin/bgzip
V=/lustre/isaac24/proj/UTHSC0007/Joint_calling/June_2020/Merged_gvcf_files_all_chromosomes_recalibrated_all_variants_PASSED.recode.vcf.gz
c=chrX
F="GT[0]=\"RR\" && GT[1]=\"RR\" && GT[2]=\"AA\" && GT[3]=\"AA\""
bcftools view -r $c -f PASS -v snps -m2 -M2 -i "$F" $V -Ou | bcftools query -H -f "%CHROM\t%POS[\t%GT]\n" | sed "1s/# //; 1s/\[[0-9]*\]//g; 1s/:GT//g" | $BGZIP -l 9 -@ 2 > sites.$c.tsv.gz
bcftools view -r $c -f PASS -v snps -m2 -M2 -i "$F" $V -Ou | bcftools query -H -f "%CHROM\t%POS[\t%AD]\n" | sed "1s/# //; 1s/\[[0-9]*\]//g; 1s/:AD//g" | $BGZIP -l 9 -@ 2 > ad.$c.tsv.gz
bcftools view -r $c -f PASS -v snps -m2 -M2 -i "$F" $V -Ou | bcftools view -G -Oz -o founder.$c.vcf.gz && bcftools index -t founder.$c.vcf.gz
cmp <(zcat sites.chr1.tsv.gz | head -1 | cut -f3-) <(zcat sites.$c.tsv.gz | head -1 | cut -f3-)
S
    # job 6665832
```

Segments per strain, B, D or H per 100 kb window where >= 0.9 of at least 10 calls agree (heterozygous calls count in every share):

```shell
cd $c
sort ../strains.txt > gatk/kmer_names.txt
# library 4512-JFI-0457, labelled BXD151 in the BAMs and the VCF, is BXD128a (0.9994 with GN BXD128a, 0.4433 with GN BXD151), so gatk_seg.py names it BXD128a
srun -n 1 -A ACF-UTHSC0007 -p short -q short -c 1 --mem=16G -t 1:00:00 python3 scripts/gatk_seg.py gatk ../geno.txt 100000 10 0.9 gatk/seg gatk/kmer_names.txt
    # samples 157, strains 152 (the 4 founder samples and BXD029_Tlr4_J dropped), 144 with a GN column, median agreement with GN 0.9991
    # 2026-11-24: B and D need 0.9 of all calls (het included), as H does; 3684 of 2.04 million 100 kb points became U (2875 D, 809 B)
cd $out && extract gatk_w100k gatk cis_eqtl/gatk/seg/gatk.*.seg.tsv
# with chrX (sites.chrX.tsv.gz above), 2026-11-25; scripts/gatk_seg.py on ISAAC was an older copy (snp mode only), replaced by the repo one
srun -n 1 -A ACF-UTHSC0007 -p short -q short -c 1 --mem=16G -t 1:00:00 python3 scripts/gatk_seg.py gatk ../geno.txt 100000 10 0.9 gatk/seg_x gatk/kmer_names.txt
    # median agreement with GN 0.9991 (chr1-19); the 152 strains' chr1-19 segments identical to calls/gatk; chrX segments: B 7543, D 4338, H 6
# local: rsync $I/cis_eqtl/gatk/seg_x/ to a scratch dir, then
for f in seg_x/gatk.*.seg.tsv; do awk -F'\t' 'BEGIN{OFS="\t"} NR==1{print; next} $1=="gatk_w100k"{$1="gatk"; print}' $f > calls/gatk/$(basename $f); done
    # chrX at the 603 GN markers: GATK calls a median 0.5837 of them per strain; GATK vs GN 50408 of 50470 (0.99877); GATK vs consensus 49370 of 49402 (0.99935)
```

Reads per allele at the same founder SNPs, per strain and 100 kb window, to check our H calls against the reads GATK saw (decided 2026-11-24):

```shell
# ISAAC
cd $c/gatk
sbatch -A ACF-UTHSC0007 -p campus -q campus -c 2 --mem=7G -t 6:00:00 --array=1-19 -J gatkad -o ad_%a.log <<'S'
#!/bin/bash
set -euo pipefail
module load bcftools/1.19-gcc
BGZIP=/lustre/isaac24/proj/UTHSC0007/guarracino/condatools/htslib/1.21/bin/bgzip
V=/lustre/isaac24/proj/UTHSC0007/Joint_calling/June_2020/Merged_gvcf_files_autosomes_April_2022_recalibrated_all_variants_PASSED.recode.vcf.gz
c=chr$SLURM_ARRAY_TASK_ID
bcftools view -r $c -f PASS -v snps -m2 -M2 -i 'GT[0]="RR" && GT[1]="RR" && GT[2]="AA" && GT[3]="AA"' $V -Ou \
  | bcftools query -H -f '%CHROM\t%POS[\t%AD]\n' | sed '1s/# //; 1s/\[[0-9]*\]//g; 1s/:AD//g' | $BGZIP -l 9 -@ 2 > ad.$c.tsv.gz
echo "$c $(zcat ad.$c.tsv.gz | wc -l) lines"
S
cat ad_*.log | awk '{s += $2 - 1} END {print s}'
    # 4524185, the same SNPs as sites.chr*.tsv.gz
cd $c
sbatch -A ACF-UTHSC0007 -p campus -q campus -c 1 --mem=8G -t 6:00:00 -J gatkadw -o gatk/ad_windows.log --wrap "python3 scripts/gatk_seg.py ad gatk 100000 gatk/kmer_names.txt gatk/ad_windows.tsv && /lustre/isaac24/proj/UTHSC0007/guarracino/condatools/htslib/1.21/bin/bgzip -f -l 9 gatk/ad_windows.tsv"
# local
cd $R
mkdir -p calls/gatk_ad && scp $I/cis_eqtl/gatk/ad_windows.tsv.gz calls/gatk_ad/
python3 scripts/h_eval.py reads calls/gatk calls/gatk_ad/ad_windows.tsv.gz annot/mm10.annot.json calls/gatk_ad/h_vs_reads.kmer_mc.tsv kmer_mc=calls/kmer_mc/kmer_mc:kmer_mc
```

Each sequenced library against every GN strain, under its BAM label:

```shell
# local
cd $R
rsync -a $I/calls/gatk calls/
(printf "project\trun\tstrain\tlayout\tbytes\tfastq_ftp\ttitle\n"; ls calls/gatk | sed 's/^gatk\.//;s/\.seg\.tsv$//' | awk -v OFS='\t' '{s=$1; sub(/_.*/,"",s); print "gatk",$1,s,"","","",$1}') > cis_eqtl/corr/gatk_runs.tsv
awk -F'\t' -v OFS='\t' '$2=="BXD128a_RwwJ"{$3="BXD151"; $7="4512-JFI-0457, labelled BXD151 in the BAMs"} 1' cis_eqtl/corr/gatk_runs.tsv > cis_eqtl/corr/gatk_runs_bam.tsv
python3 cis_eqtl/scripts/seg_identify.py $GENO calls/gatk gatk cis_eqtl/corr/gatk_runs_bam.tsv cis_eqtl/corr/gatk_bam_identify.tsv
    # verdicts OK 143, SWAP 2, NOT_IN_GN 7 (again 2026-11-27 with GATK chrX and the 3 renamed runs: the same verdicts, about 330 more markers per strain)
```

## GN marker positions

Every GN marker position checked (decided 2026-12-02): EVA (the mouse dbSNP rs, GRCm38 = GCA_000001635.2 to .8) for the rs markers, Karl Broman's probe-aligned MUGA/MegaMUGA/GigaMUGA positions (https://github.com/kbroman/MUGAarrays, UWisc/gm_uwisc_v4.csv, mm_uwisc_v4.csv, muga_uwisc_v4.csv, downloaded 2026-12-02), the GATK founder SNPs, and the assemblies at the GN base (fixed/gn_markers_asm.tsv.gz):

```shell
# local
cd $R
python3 scripts/eva_positions.py $GN0 fixed/gn_markers_eva.tsv; python3 scripts/eva_positions.py $GN0 fixed/gn_markers_eva.tsv resume=errors
    # 6156 rs markers: 6127 placed on GRCm38 (retired or merged rs read from the HTTP 410 body), 29 unknown to EVA (HTTP 404)
mkdir -p ~/.cache/muga_annot; for f in gm_uwisc_v4.csv mm_uwisc_v4.csv muga_uwisc_v4.csv; do curl -s -o ~/.cache/muga_annot/$f https://raw.githubusercontent.com/kbroman/MUGAarrays/main/UWisc/$f; done
python3 scripts/gn_marker_positions.py $GN0 fixed/gn_markers_eva.tsv calls/gatk_sites 100 ~/.cache/muga_annot calls/gatk/gatk fixed/gn_marker_positions.tsv
    # 21056 markers: confirmed (GN position is a GATK founder SNP) 17450, corrected_eva 45, corrected_array 25, uncertain 3536 (of which the assemblies show a B/D SNP at the GN base 910, not checked 1157, founders identical 1419); EVA on another chromosome 3
    # rs markers with one EVA position: 6072 of 6124 at the GN position; corrections offset 1 bp 36, 2-10 bp 8, 11 bp-1 kb 23, > 1 kb 3
    # the nearest GATK founder SNP is not used to correct: on the rs markers it matched EVA in 38 of 48
python3 scripts/gn_marker_report.py fixed/gn_marker_positions.tsv fixed/gn_markers_asm.tsv.gz page/gn-marker-positions-20261202.tsv
    # 1492 rows for GN (Rob Williams, Arthur Centeno), short codes (decided 2026-12-02): issue off 70 (rs 46, rsm 20, other 4), same_base 1419 (rs 15, rsm 1354, other 50), other_chr 3; columns marker chr gn_pos found_pos offset_bp issue source nearest_bd_snp_bp
python3 scripts/gn_positions_apply.py $GN0 fixed/gn_marker_positions.tsv fixed/gn_markers_asm.tsv.gz fixed/BXD_current_rev050423.positions-20261202.txt /tmp/asm_pos.tsv && bgzip -l 9 -f fixed/BXD_current_rev050423.positions-20261202.txt && bgzip -l 9 -c /tmp/asm_pos.tsv > fixed/gn_markers_asm.positions-20261202.tsv.gz
    # $GENO: 70 marker positions set to the position found (decided 2026-12-02: the found position, the GN one in fixed/gn_marker_positions.tsv); only the Mb column changes; 36 rows reordered; the 70 get the assembly category 'B/D SNP: position found by ...'
zcat $GENO | ssh isaac 'cat > /lustre/isaac24/proj/UTHSC0007/guarracino/t2t-mouse/vg-haplotypes/geno.txt'   # every ISAAC step reading geno.txt
```

## BC-BXD calls

Allele counts at the 4524185 founder SNPs in each BC-BXD BAM, with B6Spleen and DBASpleen as controls:

```shell
# ISAAC
mkdir -p $c/bcbxd && cd $c/bcbxd
B=/lustre/isaac24/proj/UTHSC0007/BC-BXD-WGS_Dec_2023/BXD
printf "project\trun\tstrain\tlayout\tbytes\tfastq_ftp\ttitle\n" > bcbxd_runs.tsv
tail -n +2 $B/id_specimenID.txt | while IFS=$'\t' read id sp; do [ -s $B/bam/$id/sample.bwa.sort.bam ] || { echo "no bam $id" >&2; continue; }; s=$id; case $sp in B6Spleen*) s=C57BL/6J;; DBASpleen*) s=DBA/2J;; esac; printf "BC-BXD\t$id\t$s\tPAIRED\t0\t\t$sp\n"; done >> bcbxd_runs.tsv
tail -n +2 bcbxd_runs.tsv | cut -f2 > ids.txt; split -n l/4 -d ids.txt part.
sbatch -A ACF-UTHSC0007 -p campus-bigmem -q campus-bigmem -c 8 --mem=60G -t 24:00:00 --array=0-3 -J bcbxd -o count_%a.log <<'S'
#!/bin/bash
set -euo pipefail
module load bcftools/1.19-gcc
export B=/lustre/isaac24/proj/UTHSC0007/BC-BXD-WGS_Dec_2023/BXD/bam
export FA=/lustre/isaac24/proj/UTHSC0007/AD_BXD_retina/Ref/refdata-gex-mm10-2020-A/fasta/genome.fa
export BGZIP=/lustre/isaac24/proj/UTHSC0007/guarracino/condatools/htslib/1.21/bin/bgzip SITES=../gatk/founder.vcf.gz
one() {
  set -euo pipefail
  [ -s $1.counts.tsv.gz ] && return 0
  bcftools mpileup -f $FA -T $SITES -q 20 -Q 20 -d 10000 -a AD -Ou $B/$1/sample.bwa.sort.bam \
    | bcftools query -i 'INFO/DP > 0' -f '%CHROM\t%POS\t%REF\t%ALT[\t%AD]\n' | $BGZIP -l 9 > $1.tmp.gz
  n=$(zcat $1.tmp.gz | wc -l)
  [ $n -gt 100000 ] || { echo "FATAL: $1 only $n covered founder sites"; return 1; }
  mv $1.tmp.gz $1.counts.tsv.gz
  echo "$1 covered founder sites $n"
}
export -f one
xargs -P 8 -I{} bash -c 'one {}' < part.0$SLURM_ARRAY_TASK_ID
echo "part $SLURM_ARRAY_TASK_ID done"
S
    # 109 samples, 3530972 to 3764391 covered founder sites
```

Calls per sample in 1 Mb windows with >= 20 reads (B when D reads <= 0.1, D when >= 0.9, H between 0.3 and 0.7), then each sample against every GN strain:

```shell
cd $c
srun -n 1 -A ACF-UTHSC0007 -p campus-bigmem -q campus-bigmem -c 1 --mem=32G -t 2:00:00 python3 scripts/rna_calls.py bcbxd/bcbxd_runs.tsv gatk/founder.vcf.gz bcbxd 1000000 20 0.1 bcbxd/calls > bcbxd/calls.log 2>&1
    # control C57BL/6J: called windows 7700, expected founder 1.0000
    # control DBA/2J: called windows 7741, expected founder 1.0000
python3 scripts/seg_identify.py ../geno.txt bcbxd/calls rna bcbxd/bcbxd_runs.tsv bcbxd/bcbxd_identify.tsv
    # verdicts OK 91, SWAP 3, NOT_IN_GN 7
    # SWAP: UTseq2765 labelled T29 is BXD89 (0.9943), UTseq2807 labelled T89 is BXD29 (0.9972), UTseq2804 labelled T87 is BXD214 (0.9728)
    # NOT_IN_GN: 3 'Fvb' and 1 'Tfvb' agree 0.5882 to 0.5967 with any BXD (FVB), 'Tfvb' UTseq2849 and UTseq2850 are BXD24 or BXD24a, UTseq2851 is BXD75
```

Samples pooled under the strain they are (OK, or best >= 0.97 and >= 0.05 above the second):

```shell
python3 -c "
import csv
ID={r['sample']:r for r in csv.DictReader(open('bcbxd/bcbxd_identify.tsv'),delimiter='\t')}
R=list(csv.DictReader(open('bcbxd/bcbxd_runs.tsv'),delimiter='\t'))
w=csv.DictWriter(open('bcbxd/bcbxd_runs_id.tsv','w'),R[0].keys(),delimiter='\t',lineterminator='\n'); w.writeheader()
for r in R:
    i=ID.get(r['run'])
    if r['strain'] in ('C57BL/6J','DBA/2J'): w.writerow(r)
    elif i and (i['verdict']=='OK' or float(i['best_agree'])>=0.97 and float(i['best_agree'])-float(i['second_agree'])>=0.05): w.writerow({**r,'strain':i['best']})"
srun -n 1 -A ACF-UTHSC0007 -p campus-bigmem -q campus-bigmem -c 1 --mem=32G -t 3:00:00 python3 scripts/rna_calls.py bcbxd/bcbxd_runs_id.tsv gatk/founder.vcf.gz bcbxd 1000000 20 0.1 bcbxd/calls_id
    # strains written 28
cd $out && extract rna_w1000k bcbxd cis_eqtl/bcbxd/calls_id/rna.*.seg.tsv
cp cis_eqtl/bcbxd/calls_id/rna_windows.tsv.gz calls/bcbxd/windows.tsv.gz
cp cis_eqtl/bcbxd/calls/rna_windows.tsv.gz calls/bcbxd/windows_all.tsv.gz
# local
cd $R
rsync -a $I/calls/bcbxd calls/
scp $I/cis_eqtl/bcbxd/{bcbxd_runs.tsv,bcbxd_identify.tsv} cis_eqtl/corr/
```

chrX and chrY (decided 2026-11-25): the same counts and calls at the founder SNPs of chrX and chrY from David's all-chromosome joint VCF, appended to the autosome calls:

```shell
# ISAAC
cd $c/gatk
bcftools view -r chrY -f PASS -v snps -m2 -M2 -i 'GT[0]="RR" && GT[1]="RR" && GT[2]="AA" && GT[3]="AA"' $V -Ou | bcftools view -G -Oz -o founder.chrY.vcf.gz && bcftools index -t founder.chrY.vcf.gz   # V = the all-chromosome VCF
bcftools concat -Oz -o founder_xy.vcf.gz founder.chrX.vcf.gz founder.chrY.vcf.gz && bcftools index -t founder_xy.vcf.gz
    # founder sites chrX 27740, chrY 3585, both 31325
cd $c && mkdir -p bcbxd_xy
# the counting array above, run in bcbxd_xy with SITES=../gatk/founder_xy.vcf.gz and FATAL below 1000 covered sites (jobs 6666711-6666713), then
python3 scripts/rna_calls.py bcbxd/bcbxd_runs.tsv gatk/founder_xy.vcf.gz bcbxd_xy 1000000 20 0.1 bcbxd_xy/calls
python3 scripts/rna_calls.py bcbxd/bcbxd_runs_id.tsv gatk/founder_xy.vcf.gz bcbxd_xy 1000000 20 0.1 bcbxd_xy/calls_id
    # 109 samples; controls C57BL/6J and DBA/2J 1.0000 expected founder; strains written 28
# local: rsync calls and calls_id to a scratch dir, then
for f in calls_id/rna.*.seg.tsv; do s=$(basename $f .seg.tsv); awk -F'\t' 'BEGIN{OFS="\t"} NR>1 {$1="bcbxd"; print}' $f >> calls/bcbxd/bcbxd.${s#rna.}.seg.tsv; done
{ zcat calls/bcbxd/windows.tsv.gz; zcat calls_id/rna_windows.tsv.gz | tail -n +2; } | bgzip -l 9 > w.gz && mv w.gz calls/bcbxd/windows.tsv.gz
{ zcat calls/bcbxd/windows_all.tsv.gz; zcat calls/rna_windows.tsv.gz | tail -n +2; } | bgzip -l 9 > w.gz && mv w.gz calls/bcbxd/windows_all.tsv.gz
    # windows.tsv.gz: chrX 16202 rows, chrY 469; H share of called windows: autosomes 0.5183, chrX 0.4601 (these animals carry H on every chromosome)
```

Node coverage on chrY (tried 2026-11-25, arm3_seg.py with Y): the node table holds 376955 chrY nodes, but none of the B side in 0-5 Mb (B 0, Bmm10 0; D 2468, Dmm10 8859), since the B side comes from mhaESC, which has no Y; the HMM called D over all of chrY in 143 of 143 strains, also in the 14 where kmer_mc and GATK read B, so node coverage keeps no chrY (arm3_seg.py unchanged; chr1-19 and X were identical with and without Y).

## RNA-seq calls

The genotype of the animals behind public BXD RNA-seq, at the same founder SNPs, with the strain from `sample_title` (PRJNA757394 has no BXD):

```shell
# local
cd $R/cis_eqtl
for p in PRJNA1298922 PRJNA285327 PRJNA316146 PRJNA347282 PRJNA638976 PRJNA692475 PRJNA695569 PRJNA757394; do curl -s -o data/ena/ena_$p.tsv "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=$p&result=read_run&fields=run_accession,sample_accession,sample_title,sample_alias,library_layout,library_strategy,read_count,base_count,fastq_ftp,fastq_bytes,instrument_model&format=tsv"; done
python3 scripts/rna_runs.py corr/rna_runs.tsv $(ls data/ena/ena_*.tsv | grep -v PRJNA757394)
    # BXD 512, control 8, skipped 627: 81 BXD strains, 8 C57BL/6J or DBA/2J runs, 1393.8 GB of FASTQ in 520 runs
rsync -a corr/rna_runs.tsv corr/rna_roi.bed $I/cis_eqtl/rna/
```

Per run: ENA download with bytes checked, STAR 2.7.6a to the mm10 index, counts of unique reads (MAPQ 255, base quality 20) at the founder SNPs, 48 runs per batch under the 96-job submit limit, then a second pass over failed runs:

```shell
# ISAAC
cd $c/rna
nohup ../scripts/rna_batches.sh > batches.log 2>&1 < /dev/null & disown
cd $c
sbatch -A ACF-UTHSC0007 -p campus-bigmem -q campus-bigmem -c 1 --mem=32G -t 8:00:00 -J rnacalls -o rna/calls520.log --wrap "python3 scripts/rna_calls.py rna/rna_runs.tsv gatk/founder.vcf.gz rna 1000000 20 0.1 rna/calls520"
    # control DBA/2J: called windows 3118, expected founder 0.9987
    # control C57BL/6J: called windows 3031, expected founder 1.0000
mkdir -p ../calls/rna_ena && cp rna/calls520/* ../calls/rna_ena/
```

Each run against every GN strain:

```shell
# local
cd $R
rsync -a $I/calls/rna_ena calls/
mkdir -p calls/rna_ena/runs
zcat calls/rna_ena/rna_windows.tsv.gz | awk -F'\t' 'NR>1 && $10!="U" { f="calls/rna_ena/runs/rna."$2".seg.tsv"; if(!(f in h)){print "method\tchr\tstart\tend\tcall" > f; h[f]=1} print "rna_w1000k\t"$4"\t"$5"\t"($6-1)"\t"$10 > f }'
cd cis_eqtl && python3 scripts/seg_identify.py $GENO ../calls/rna_ena/runs rna corr/rna_runs.tsv corr/rna_identify.tsv
    # verdicts OK 496, SWAP 8, UNCLEAR 2, NOT_IN_GN 10, skipped 4 (controls with too few markers)
```

## Consensus

kmer_mc (B, D or H), and in its gaps the call of the other 4 k-mer and node methods where at least 2 of them call and all agree.
Then islands (Rob Williams, call 2026-11-12): a block under 0.5 Mb, not at a chromosome end, with the same other call on both sides, takes the sides' call.
An island stays when GATK calls its call on more bp of it than the sides' call, or when more GN markers inside it say its call (published GN file, without BXD194: it holds BXD87).
GN only keeps an island our DNA called, it never makes a call.

```shell
# local
cd $R
python3 scripts/consensus.py calls/consensus_pre consensus "kmer_mc=calls/kmer_mc/kmer_mc:kmer_mc" "kmer_mc_mhaesc=calls/kmer_mc_mhaesc/kmer_mc_mhaesc:kmer_mc_mhaesc" "kmer_pggb_mhaesc=calls/kmer_pggb_mhaesc/kmer_pggb_mhaesc:kmer_pggb_mhaesc" "kmer_pggb=calls/kmer_pggb/kmer_pggb:kmer_pggb" "node_coverage=calls/node_coverage/node_coverage:node_coverage" island=500000 confirm=calls/gatk/gatk:gatk gn=$GENO gnskip=BXD194 sex=fixed/chry.tsv
    # islands, shortest first (decided 2026-11-26): B kept 109 by GATK, 17 by GN, to D 333, to H 30; D kept 116 by GATK, 30 by GN, to B 574, to H 26; H kept 27 by GATK, 3 by GN, to B 462, to D 319
    # chrY (decided 2026-12-01): female BXD31_TyJ 15 segments, 68343462 bp dropped; H on chrY of a male dropped: BXD24_TyJ-Cep290_J 1 segment, 110339 bp
    # consensus against GATK every 100 kb, all strains (scripts/h_eval.py): H recall 0.9957, H precision 0.9990, B/D agreement 0.99984
python3 scripts/gatk_bp.py calls/consensus_pre calls/gatk_sites calls/consensus 500000 1 100000 0.2 2   # breakpoints placed by the GATK founder SNPs (decided 2026-11-30)
    # B/D breakpoints with a gap <= 100 kb 5462: moved 3225 (shift median 3006 bp, 90% 17546, max 497855), kept 2173, window H share > 0.2 7, cut at the window edge 57; gap over 100 kb kept 3417; wrong-side GATK SNPs at the moved ones 19564 -> 837
    # edges facing a gap over 100 kb 14326: trimmed 60 (2 or more SNPs against), kept with 1 SNP against 203, with no SNP of the block's call within 500 kb 58
rsync -a calls/consensus $I/calls/
```

Per-strain metrics, 143 strains (GN: 141 with a column, BC-BXD: 25 strains):

```shell
python3 scripts/per_strain.py $T calls/bcbxd/windows.tsv.gz fixed/per_strain.fixed-20261020.tsv fixed/per_strain_summary.fixed-20261020.tsv "kmer_mc=calls/kmer_mc/kmer_mc:kmer_mc" "kmer_pggb=calls/kmer_pggb/kmer_pggb:kmer_pggb" "node_coverage=calls/node_coverage/node_coverage:node_coverage" "consensus=calls/consensus/consensus:consensus" "gatk=calls/gatk/gatk:gatk"
    # genome called (B, D or H), median (min-max): consensus 93.44% (90.02-95.73%), kmer_mc 92.08% (88.48-95.16%), node_coverage 97.57% (97.51-97.60%)
```

## Expression data

GN datasets with >= 25 sequenced strains (`kept.txt`) or 12 to 24 (`small.txt`), the other datasets of the same experiments for the page, and GN1051 (eye, young):

```shell
# local
cd $R/cis_eqtl/data
curl -s -o gn_catalog/datasets_bxd.json https://genenetwork.org/api/v_pre1/datasets/bxd
    # datasets 410, public 373
ls $R/calls/kmer_mc | cut -d. -f2 | grep -v Cep290 | cut -d_ -f1 | sort > ../corr/strains142.txt
python3 ../scripts/fetch_gn.py gn_catalog/candidates.json api ../corr/strains142.txt 25
    # experiments 82: kept (>= 25 sequenced strains) 63, fewer strains 17, HTTP 500 three times 2 (DevNeocortex_ILM6.2P3RInv_1111, DevStriatum_ILM6.2P3RInv_1111)
awk -F'\t' 'NR>1 && $8=="yes" {print $2}' api/summary.tsv > api/kept.txt
awk -F'\t' '$8=="no" && $5>=12 {print $2}' api/summary.tsv > api/small.txt
    # 63 and 16 datasets
python3 ../scripts/fetch_gn.py gn_catalog/extra.json api_extra ../corr/strains142.txt 12
curl -s -O https://files.genenetwork.org/current/GN1051/GN1051_UTHSC_BXD_Young_Aged_Eye_RNA-Seq_Apr22_DESeq2_rlog2_DataAnnotated_rev121923.txt
curl -s -o GN1051.traits.json https://genenetwork.org/api/v_pre1/traits/UTHSC_BXDYgEyeRNAseq_DESeq2-rlog2_0422.json
md5sum GN1051*
    # 53b99fb84ebf4c2ac978db74b41b3db1  GN1051_UTHSC_BXD_Young_Aged_Eye_RNA-Seq_Apr22_DESeq2_rlog2_DataAnnotated_rev121923.txt
    # 5c2c9c450273810727f5064c1c7f4931  GN1051.traits.json
tar cf - -C $R/cis_eqtl data | zstd -19 -T8 | ssh isaac 'zstd -dq | tar xf - -C /lustre/isaac24/proj/UTHSC0007/guarracino/t2t-mouse/vg-haplotypes/cis_eqtl'
```

## Expression scans

GEMMA LMM with LOCO kinships, as GN maps, on GN genotypes, markers within 1 Mb of each probe set.
Only probe sets that can vote, with the GN genome-wide peak within 5 Mb of the gene and LRS >= 25, and all probe sets in GN1051 and where none passes:

```shell
# ISAAC
cd $c
mkdir -p api_scans
python3 -c "import json; [open(f'api_scans/{n}.probes','w').write(''.join(t['Name']+'\\n' for t in json.load(open(f'data/api/{n}.traits.json')) if t.get('Mb') and (t.get('LRS') or 0) >= 25 and str(t.get('Peak Chr')) == str(t['Chr']) and t.get('Peak Mb') is not None and abs(float(t['Peak Mb']) - t['Mb']) <= 5)) for n in open('data/api/kept.txt').read().split() + open('data/api/small.txt').read().split()]"
for L in kept small; do sbatch $A -c 2 --mem=8G -t 24:00:00 --array=1-$(wc -l < data/api/$L.txt) -J api.$L -o api_scans/$L.%a.out --wrap "n=\$(sed -n \${SLURM_ARRAY_TASK_ID}p data/api/$L.txt); p=@api_scans/\$n.probes; [ -s api_scans/\$n.probes ] || p=-; python3 scripts/scan.py geno:../geno.txt ../geno.txt data/api/\$n.expr.tsv data/api/\$n.traits.json api_scans/\${n}_gn cis \$p"; done
sbatch $A -c 3 --mem=8G -t 24:00:00 -J gn1051 -o gn1051_gn.out --wrap "python3 scripts/scan.py geno:../geno.txt ../geno.txt $(ls data/GN1051_*.txt) data/GN1051.traits.json gn1051_gn cis"
```

The same probe sets on kmer_mc genotypes, so that a vote's gene is chosen by the higher -logP of the two scans, and BXD_GLA_0911 in full, because one of its probe sets has no mm10 position:

```shell
for L in kept small; do sbatch $A -c 2 --mem=8G -t 24:00:00 --array=1-$(wc -l < data/api/$L.txt) -J kmc.$L -o api_scans/kmer_mc.$L.%a.out --wrap "n=\$(sed -n \${SLURM_ARRAY_TASK_ID}p data/api/$L.txt); p=@api_scans/\$n.probes; [ -s api_scans/\$n.probes ] || p=-; python3 scripts/scan.py seg:../calls/kmer_mc:kmer_mc:kmer_mc ../geno.txt data/api/\$n.expr.tsv data/api/\$n.traits.json api_scans/\${n}_kmer_mc cis \$p"; done
sbatch $A -c 2 --mem=8G -t 24:00:00 -J kmc.gla -o api_scans/kmer_mc.gla.out --wrap "python3 scripts/scan.py seg:../calls/kmer_mc:kmer_mc:kmer_mc ../geno.txt data/api/BXD_GLA_0911.expr.tsv data/api/BXD_GLA_0911.traits.json api_scans/BXD_GLA_0911_kmer_mc cis -"
sbatch $A -c 3 --mem=8G -t 24:00:00 -J t1051.kmer_mc -o gn1051_kmer_mc.out --wrap "python3 scripts/scan.py seg:../calls/kmer_mc:kmer_mc:kmer_mc ../geno.txt $(ls data/GN1051_*.txt) data/GN1051.traits.json gn1051_kmer_mc cis"
    # 80 scans
D=(); for n in $(cat data/api/kept.txt data/api/small.txt); do [ -s api_scans/${n}_gn/scan.tsv ] && D+=("$n|data/api/$n.expr.tsv|data/api/$n.traits.json|api_scans/${n}_gn,api_scans/${n}_kmer_mc"); done
D+=("GN1051|$(ls data/GN1051_*.txt)|data/GN1051.traits.json|gn1051_gn,gn1051_kmer_mc"); printf '%s\n' "${D[@]}" > corr/sweep_datasets.kmer_mc.txt
    # 80 datasets
```

## Votes

The B or D vote of each dataset for each strain at each cis gene, by the nearer of the B and D group means, with the groups from the consensus at the gene and the voting strain left out.
All votes down to -logP 7 and 1 sd stay for the loci rules.
Corrected inputs, the expression without the fixed samples and the GN genotypes without BXD194:

```shell
# local
cd $R
scp $T fixed/expr_fixes.fixed-20261020.tsv $I/cis_eqtl/corr/
# ISAAC
cd $c
zcat corr/BXD_current_rev050423.fixed-20261020.txt.gz > corr/BXD_current_rev050423.fixed-20261020.txt   # multi.py on ISAAC reads plain text only
python3 scripts/fix_expr.py corr/expr_fixes.fixed-20261020.tsv corr/sweep_datasets.kmer_mc.txt data/api_fixed corr/sweep_datasets.fixed-20261020.kmer_mc.txt
    # datasets 80, fixed 15 (others linked): the 15 sample fixes sent on 2026-10-21 and 6 found on 2026-11-23 (column found)
sbatch -A ACF-UTHSC0007 -p short -q short -c 2 --mem=64G -t 3:00:00 -J votes.km -o corr/multi_sweep.kmer_mc.log --wrap "mapfile -t D < corr/sweep_datasets.fixed-20261020.kmer_mc.txt; python3 scripts/multi.py corr/BXD_current_rev050423.fixed-20261020.txt ../calls/consensus:consensus:consensus 7 1 1 corr/multi_sweep.kmer_mc \"\${D[@]}\" -- 'consensus=../calls/consensus:consensus:consensus'"
```

Original inputs:

```shell
sbatch -A ACF-UTHSC0007 -p short -q short -c 2 --mem=64G -t 3:00:00 -J votesorig.km -o corr/multi_sweep.orig.kmer_mc.log --wrap "mapfile -t D < corr/sweep_datasets.kmer_mc.txt; python3 scripts/multi.py ../geno.txt ../calls/consensus:consensus:consensus 7 1 1 corr/multi_sweep.orig.kmer_mc \"\${D[@]}\" -- 'consensus=../calls/consensus:consensus:consensus'"
# local
cd $R
scp $I/cis_eqtl/corr/multi_sweep.kmer_mc.votes.tsv.gz cis_eqtl/corr/votes.tsv.gz
scp $I/cis_eqtl/corr/multi_sweep.orig.kmer_mc.votes.tsv.gz cis_eqtl/corr/votes.orig.tsv.gz
```

## Loci

Loci from anchor votes, with votes at or above the confirm cut within 1 Mb as agreeing datasets and an opposite vote at or above the veto cut as a block.
Cuts anchor -logP 15 and 3 sd, confirm 10 and 1 sd, veto 30 and 3 sd, 1 dataset (user, 2026-10-16), without GN1051, the second eye dataset of one study:

```shell
# local
cd $R/cis_eqtl
A=('kmer_mc=../calls/kmer_mc:kmer_mc:kmer_mc' 'kmer_pggb=../calls/kmer_pggb:kmer_pggb:kmer_pggb' 'node_coverage=../calls/node_coverage:node_coverage:node_coverage' 'consensus=../calls/consensus:consensus:consensus')
python3 scripts/roles_loci.py corr/votes.tsv.gz GN1051 1 15,3 10,1 30,3 1 ../$T corr/roles.loci.fixed-20261020.tsv "${A[@]}" '@gatk=../calls/gatk:gatk:gatk' '@bcbxd=../calls/bcbxd:bcbxd:bcbxd' && bgzip -f -l 9 corr/roles.loci.fixed-20261020.tsv
    # votes 2725911, loci 51592, confident 49037, against GATK 646 of 41029, against BC-BXD 47 of 3207 (with chrX)
python3 scripts/gatk_check.py corr/roles.loci.fixed-20261020.tsv.gz - "gatk=../calls/gatk:gatk:gatk" "bcbxd=../calls/bcbxd:bcbxd:bcbxd" > corr/gatk_check.fixed-20261020.log
    # confident loci against expression: GN 753 of 48111 (0.0157), kmer_mc 729 of 45925 (0.0159), kmer_pggb 719 of 45441 (0.0158), node_coverage 1371 of 46310 (0.0296)
    #                                    consensus 726 of 46011 (0.0158), gatk 646 of 40992 (0.0158), bcbxd 47 of 3207 (0.0147) (GATK and BC-BXD with chrX)
python3 scripts/roles_loci.py corr/votes.orig.tsv.gz GN1051 1 15,3 10,1 30,3 1 $GENO corr/roles.loci.orig.tsv "${A[@]}" '@gatk=../calls/gatk:gatk:gatk' '@bcbxd=../calls/bcbxd:bcbxd:bcbxd' && bgzip -f -l 9 corr/roles.loci.orig.tsv
    # votes 2751692, loci 51666, confident 49172, against GATK 774 of 41247, against BC-BXD 45 of 3219 (with chrX)
python3 scripts/gatk_check.py corr/roles.loci.orig.tsv.gz - "gatk=../calls/gatk:gatk:gatk" "bcbxd=../calls/bcbxd:bcbxd:bcbxd" > corr/gatk_check.orig.log
    # confident loci against expression: GN 991 of 48438 (0.0205), kmer_mc 871 of 46151 (0.0189), kmer_pggb 856 of 45708 (0.0187), node_coverage 1509 of 46542 (0.0324)
    #                                    consensus 870 of 46243 (0.0188), gatk 774 of 41210 (0.0188), bcbxd 45 of 3219 (0.0140) (GATK and BC-BXD with chrX)
```

Expression sample identity, every vote at -logP 15 and 3 sd with 2 datasets, so that the agreement rule cannot hide a mislabelled sample, then the votes of each strain x dataset against every GN strain:

```shell
python3 scripts/roles_loci.py corr/votes.tsv.gz GN1051 1 15,3 15,3 15,3 2 ../$T corr/multi_t15.loci.fixed-20261020.tsv '@gatk=../calls/gatk:gatk:gatk' && bgzip -f -l 9 corr/multi_t15.loci.fixed-20261020.tsv
    # loci 51592, confident 25667, against GATK 16 of 21919
zcat ../$T > /tmp/truth.fixed.txt
python3 scripts/expr_identify.py /tmp/truth.fixed.txt corr/multi_t15.loci.fixed-20261020.tsv.gz corr/votes.tsv.gz corr/expr_identify.fixed-20261020.tsv corr/expr_identify.fixed-20261020.json && bgzip -f -l 9 corr/expr_identify.fixed-20261020.json
    # pairs strain x dataset with >= 20 votes: 2252, OK 2240, SWAP 4, UNCLEAR 8, between groups median 0.083
```

The same on the original inputs, with the tissue of each dataset from the GN API, the expression of every strain at each gene where a mislabelled sample disagrees with its label, and every cis gene of every dataset:

```shell
python3 scripts/roles_loci.py corr/votes.orig.tsv.gz GN1051 1 15,3 15,3 15,3 2 $GENO corr/multi_t15.loci.orig.tsv '@gatk=../calls/gatk:gatk:gatk' && bgzip -f -l 9 corr/multi_t15.loci.orig.tsv
    # loci 51666, confident 25599, against GATK 58 of 21890
python3 scripts/expr_identify.py $GENO corr/multi_t15.loci.orig.tsv.gz corr/votes.orig.tsv.gz corr/expr_identify.orig.tsv corr/expr_identify.orig.json && bgzip -f -l 9 corr/expr_identify.orig.json
    # pairs strain x dataset with >= 20 votes: 2272, OK 2239, SWAP 24, UNCLEAR 9, between groups median 0.082
python3 scripts/expr_between.py corr/expr_identify.fixed-20261020.tsv corr/votes.tsv.gz corr/multi_t15.loci.fixed-20261020.tsv.rule.json ../calls/consensus/consensus 0.35 corr/expr_between.fixed-20261020.tsv   # samples with 35% or more genes between the B and D means (decided 2026-11-23)
    # 18 of 2252 strain x dataset pairs (all pairs median 0.083); between votes on 5 to 20 chromosomes, in the strain's consensus H 0 in 17 pairs (3 of 90 votes in BXD36 CB_M_0305_R)
    # their dataset medians 0.000-0.141 and the strain's other datasets 0.060-0.149: the pairs, not the datasets or the strains; BXD27 in 3 liver datasets (0.372-0.390), BXD83 in 2 INIA datasets (0.357-0.378), BXD1 in 2
python3 scripts/gn_info.py data/gn_catalog/info corr/multi_t15.loci.orig.tsv.gz corr/gn_dataset_info.orig.tsv main=data/api/summary.tsv extra=data/api_extra/summary.tsv
python3 scripts/case_loci.py corr/expr_identify.orig.json.gz corr/votes.orig.tsv.gz corr/gn_dataset_info.orig.tsv data/api data/api_extra corr/case_loci.orig.json && bgzip -f -l 9 corr/case_loci.orig.json
    # disagreeing votes 5294, datasets 46, probe sets 4320
python3 scripts/manhattan.py corr/votes.orig.tsv.gz corr/roles.loci.orig.tsv.gz corr/manhattan.orig.json && bgzip -f -l 9 corr/manhattan.orig.json
    # datasets 77, with used genes 72, dataset x probe set 59531, used 35681
```

## Spleen scans

Spleen cis scan per genotype source on the corrected spleen expression, with the best cis marker per probe set and the single-strain flips, for the Expression check tab:

```shell
# ISAAC
cd $c
mkdir -p spleen
for s in gn=geno:corr/BXD_current_rev050423.fixed-20261020.txt kmer_mc=seg:../calls/kmer_mc:kmer_mc:kmer_mc kmer_pggb=seg:../calls/kmer_pggb:kmer_pggb:kmer_pggb node_coverage=seg:../calls/node_coverage:node_coverage:node_coverage gatk=seg:../calls/gatk:gatk:gatk consensus=seg:../calls/consensus:consensus:consensus; do
  sbatch $A -c 3 --mem=8G -t 24:00:00 -J spl.${s%%=*} -o spleen/spl.${s%%=*}.log scripts/spleen_scan.sh spleen ${s%%=*} ${s#*=} corr/BXD_current_rev050423.fixed-20261020.txt data/api_fixed/UTHSC_SPL_RMA_1210.expr.tsv data/api/UTHSC_SPL_RMA_1210.traits.json
done
# local
cd $R/cis_eqtl
mkdir -p spleen/best spleen/flips spleen/dna
rsync -a $I/cis_eqtl/spleen/best/ spleen/best/ && rsync -a $I/cis_eqtl/spleen/flips/ spleen/flips/
for s in gn kmer_mc kmer_pggb node_coverage gatk consensus; do mkdir -p spleen/dna/$s && rsync -a $I/cis_eqtl/spleen/spl_$s/{geno,samples,snps}.txt spleen/dna/$s/; done
for f in spleen/best/*.tsv; do bgzip -c -l 9 $f > $f.gz; done
```

Tracts where a strain's spleen expression disagrees with its consensus genotype, at -logP >= 10, then the reads of the 74 spleen strains with reads over each tract and each cis gene (B- and D-specific k-mers):

```shell
python3 scripts/tracts.py data/api_fixed/UTHSC_SPL_RMA_1210.expr.tsv spleen/dna/consensus spleen/best/spl_consensus.tsv data/api/UTHSC_SPL_RMA_1210.traits.json 10 0.5 3 0.8 5 3 - spleen/tracts.tsv
    # tracts 29
python3 - <<'EOF'
import json, glob
T = {t["Name"]: t for t in json.load(open("data/api/UTHSC_SPL_RMA_1210.traits.json")) if t.get("Mb")}
keep = {p for f in glob.glob("spleen/best/spl_*.tsv") for p, v, m, mb in (l.rstrip("\n").split("\t") for l in open(f)) if v != "NA" and float(v) >= 5 and p in T}
with open("spleen/win_genes.tsv", "w") as o:
    o.write("id\tstrain\tchr\tstart_mb\tend_mb\n")
    for p in sorted(keep): o.write(f"{p}\t*\t{T[p]['Chr']}\t{T[p]['Mb']-0.1:.4f}\t{T[p]['Mb']+0.1:.4f}\n")
with open("spleen/win_tracts.tsv", "w") as o:
    o.write("id\tstrain\tchr\tstart_mb\tend_mb\n")
    for x in (l.rstrip("\n").split("\t") for l in list(open("spleen/tracts.tsv"))[1:]):
        if x[11] == "strain": o.write(f"{x[0]}:{x[1]}:{x[2]}\t{x[0]}\t{x[1]}\t{x[2]}\t{x[3]}\n")
EOF
    # gene windows 1715, tract windows 16
rsync -a spleen/win_genes.tsv spleen/win_tracts.tsv $I/cis_eqtl/spleen/
# ISAAC
cd $out
head -1 cis_eqtl/data/api/UTHSC_SPL_RMA_1210.expr.tsv | tr '\t' '\n' | tail -n +2 | sort | comm -12 - <(ls calls/kmer_mc | cut -d. -f2 | grep -v Cep290 | cut -d_ -f1 | sort) > cis_eqtl/strains74.txt
sbatch $A -c 2 --mem=15G -t 12:00:00 -J kmerdna -o cis_eqtl/spleen/kmer_dna.log --wrap 'python3 cis_eqtl/scripts/kmer_dna.py graphs/mc/mcdef.coords.tsv scores/kmer_mc_mhaesc cis_eqtl/spleen/win_tracts.tsv cis_eqtl/strains74.txt cis_eqtl/spleen/tracts_dna.tsv && python3 cis_eqtl/scripts/kmer_dna.py graphs/mc/mcdef.coords.tsv scores/kmer_mc_mhaesc cis_eqtl/spleen/win_genes.tsv cis_eqtl/strains74.txt cis_eqtl/spleen/genes_dna.tsv'
```

The data of the Expression check tab:

```shell
# local
cd $R/cis_eqtl
rsync -a $I/cis_eqtl/spleen/genes_dna.tsv $I/cis_eqtl/spleen/tracts_dna.tsv spleen/
python3 scripts/explore.py data/api_fixed/UTHSC_SPL_RMA_1210.expr.tsv data/api/UTHSC_SPL_RMA_1210.traits.json data/refGene.txt.gz spleen/best spleen/dna spleen/tracts.tsv spleen/tracts_dna.tsv spleen/genes_dna.tsv spleen/flips 5 spleen/explore.json "gn|GeneNetwork" "kmer_mc|k-mer, MC graph" "kmer_pggb|k-mer, PGGB graph" "node_coverage|node coverage" "gatk|GATK alignment" "consensus|consensus"
    # tracts 29: animals differ 16, not checked 13; known answer BXD69 at Trim12a holds, BXD65b is not in the corrected spleen data
    # probe sets with cis -logP >= 5 in any source 1715 (150-strain calls); kmer_mc, kmer_pggb and consensus spleen scans rerun (jobs 6671874-6671876)
```

## Genome annotation

mm10 centromeres, segmental duplications, repeats, GC and complex loci for the genome maps:

```shell
# local
cd $R
for f in gap genomicSuperDups rmsk; do curl -s -o annot/mm10.$f.txt.gz https://hgdownload.soe.ucsc.edu/goldenPath/mm10/database/$f.txt.gz; done
# ISAAC
cd $out
mkdir -p annot
srun -A ACF-UTHSC0007 -p short -q short -c 1 --mem=8G -t 0:30:00 python3 scripts/gc_bins.py /lustre/isaac24/proj/UTHSC0007/UCSC_Mouse_reference/refdata-UCSC_mm10/fasta/genome.fa annot/mm10.gc1mb.tsv $(echo chr{1..19} chrX | tr " " ",")
    # bins 2645
# local
cd $R
scp $I/annot/mm10.gc1mb.tsv annot/
python3 scripts/genome_annot.py annot/mm10.gap.txt.gz annot/mm10.genomicSuperDups.txt.gz cis_eqtl/data/refGene.txt.gz annot/mm10.gc1mb.tsv calls/gatk_sites annot/mm10.annot.json
    # founder SNPs 4551925 (GATK sites, chr1-19 and X); 1 Mb bins under 50: 758 of 2645 (the founders nearly identical there)
    # GC per Mb 34.95-53.69% over 2581 bins, protein-coding genes 21022, max 68 per Mb, centromeres 20 (chr1-19, X: 0.11-3 Mb), segdups merged 2779 intervals, 124175110 bp
    # MHC (H2) chr17 33974658-37483554, NK complex (Klr) chr6 128609226-131247362, rDNA: the one Rn45s copy in mm10, chr17 39842996-39848829
python3 scripts/region_annot.py cis_eqtl/data/refGene.txt.gz annot/mm10.annot.json annot/mm10.rmsk.txt.gz annot/region
    # repeats by kind: SINE 1510990, tandem 1381482, LINE 954358, LTR 930126, DNA 160597, 20 files, 3.9 MB
```

## GN errors smaller than a sample

Runs of GN markers where GATK and the consensus agree with each other and not with GN, with a verdict from the cis-eQTL genes between the flanking agreeing markers where GN and the consensus differ (>= 2 genes, >= 80% on one side).
GATK read SNP by SNP at every GN marker (chr1-19) of every strain: the call at the marker SNP (or at the nearest SNP on each side) and the length of the tract with that call (decided 2026-11-24).
A GN call on a tract of 2 kb or more means a crossover inside our 100 kb window or at a segment edge: GN right, never fixed. A GN allele on a tract under 2 kb inside our block is a marker not diagnostic in that strain.
At chr9 121.937 Mb (Cyp8b1) BXD73, BXD73a and BXD73b are D up to 121,934,008 and B from the marker on, while the 100 kb window 121.9-122.0 Mb holds 113 D SNPs and 2 B SNPs and reads D.

```shell
# local
cd $R
mkdir -p calls/gatk_sites && rsync -a "$I/cis_eqtl/gatk/sites.chr*.tsv.gz" $I/cis_eqtl/gatk/kmer_names.txt calls/gatk_sites/
scp isaac:$c/gatk/sites.chrX.tsv.gz calls/gatk_sites/   # chrX, 2026-11-25
python3 cis_eqtl/scripts/gatk_seg.py snp calls/gatk_sites calls/gatk_sites/kmer_names.txt $GENO calls/gatk_sites/gn_markers_snp.tsv && bgzip -f -l 9 calls/gatk_sites/gn_markers_snp.tsv
    # with chrX: 3032065 rows, chr1-19 rows identical to before (2945233); chrX cells B 55264, D 30859, H 230, U 479
    # GN columns 235, GATK strains among them 144; 2.94 million cells, 232 s
```

The GN genotype fixes, chosen by `scripts/gn_fixes.py` from the runs on the GN copy before any genotype fix (rules in the script), then the GN copy with them, which every step reading `$T` uses:

```shell
mkdir -p /tmp/gnfix
python3 scripts/fix_truth.py $GENO /tmp/gnfix/truth0.txt fixed-20261020 BXD194 && bgzip -f -l 9 /tmp/gnfix/truth0.txt
EXPECT_CONSENSUS=3183 python3 scripts/gn_small_errors.py /tmp/gnfix/truth0.txt.gz cis_eqtl/corr/roles.loci.fixed-20261020.tsv.gz cis_eqtl/corr/votes.tsv.gz cis_eqtl/data/refGene.txt.gz /tmp/gnfix/gn_small_errors.nofix.tsv snp=calls/gatk_sites/gn_markers_snp.tsv.gz asm=fixed/gn_markers_asm.positions-20261202.tsv.gz "gatk=calls/gatk/gatk:gatk" "consensus=calls/consensus/consensus:consensus" "kmer_mc=calls/kmer_mc/kmer_mc:kmer_mc" "kmer_pggb=calls/kmer_pggb/kmer_pggb:kmer_pggb" "bcbxd=calls/bcbxd/bcbxd:bcbxd"
    # runs 575 (938 markers; GATK SNPs stand in for an empty GATK window, user 2026-11-26); SNP check: our DNA at the SNPs 358, marker not diagnostic 151, GN right at the SNPs 46, no SNP call 11, marker not genotypable (kept as GN says) 7, mixed 2
# reviewed runs: BXD55 chr4, BXD73 chr14, BXD73a and BXD85 chr13 (user, 2026-11-23); 22 runs where GATK reads our call at the marker SNPs (decided 2026-11-30): expression-confirmed BXD19 chr5, BXD31 chr14, BXD89 chr19; BXD174 chr13 and BXD95 chr2 (both k-mer methods); GN markers Zfp358 chr8 3.500 Mb (BXD2, 12, 20, 27, 28) and AU018091 chr7 3.136 Mb, rs47865777 at its EVA position (BXD14, 29, 48a); single markers with a GATK tract of 93 kb or more (BXD1, 20, 32, 84, 102, 154, 180, 210, 214)
# and 4 short tracts in our DNA where GATK reads our call (decided 2026-11-26): BXD15 chr1 43.18-43.61 Mb Nck2 (1705 SNPs, 7 markers with rs31012703), BXD38 chr6 10.784-10.865 Ndufa4 (226 and 195 SNPs, 2 markers with rs29926568 once the GATK SNPs stand in for an empty window), BXD77 chr18 85.520 Fbxo15 (282), BXD100 chr14 119.985 Oxgr1 (621)
python3 scripts/gn_fixes.py /tmp/gnfix/truth0.txt.gz /tmp/gnfix/gn_small_errors.nofix.tsv cis_eqtl/corr/votes.tsv.gz 2026-11-23 fixed/gn_genotype_fixes.tsv fixed/gn_doubtful_regions.tsv snp=calls/gatk_sites/gn_markers_snp.tsv.gz asm=fixed/gn_markers_asm.positions-20261202.tsv.gz reviewed=BXD55:4:109874495,BXD73:14:52257299,BXD73a:13:63391552,BXD85:13:63391552,BXD15:1:43176280,BXD38:6:10783841,BXD77:18:85520123,BXD100:14:119984934,BXD19:5:23859029:2026-11-30,BXD31:14:119984934:2026-11-30,BXD89:19:21519598:2026-11-30,BXD174:13:119618154:2026-11-30,BXD95:2:162692979:2026-11-30,BXD2:8:3500000:2026-11-30,BXD12:8:3500000:2026-11-30,BXD20:8:3500000:2026-11-30,BXD27:8:3500000:2026-11-30,BXD28:8:3500000:2026-11-30,BXD14:7:3135504:2026-11-30,BXD29:7:3135504:2026-11-30,BXD48a:7:3135504:2026-11-30,BXD1:12:9742519:2026-11-30,BXD20:6:65040686:2026-11-30,BXD32:13:71352395:2026-11-30,BXD84:16:35360327:2026-11-30,BXD102:16:35360327:2026-11-30,BXD154:16:97718129:2026-11-30,BXD180:5:150597426:2026-11-30,BXD210:18:3178994:2026-11-30,BXD214:16:5606907:2026-11-30 markers=BXD53:rsm10000006616:2026-12-01,BXD69:rsm10000003939:2026-12-01,BXD69:rsm10000003940:2026-12-01,BXD141:rs13482396:2026-12-01,BXD210:rsm10000002171:2026-12-01,BXD210:rs28186732:2026-12-01,BXD210:rs13477881:2026-12-01
    # fixes 512 rows, 867 markers: GN marker error 183, GN block under 0.5 Mb smoothed 153, GN breakpoint off 108, reviewed with the user 29, sure by the six rules 22, DNA only of 0.5 Mb or more 10, reviewed marker by marker 7 (decided 2026-12-01: BXD53 rsm10000006616, BXD69 rsm10000003939 and rsm10000003940, BXD141 rs13482396, BXD210 rsm10000002171, rs28186732 and rs13477881)
    # chrX: 5 rows, BXD14 113.38-115.34 Mb 17 markers, BXD125 130.38 Mb 2, BXD210 153.50-153.55 Mb 4, BXD31 65.86 Mb 1 and 148.04 Mb 1
    # kind: GN genotype error 201, marker not genotypable (no C57BL/6J vs DBA/2J difference at the GN position) 148, marker not diagnostic in this strain 128, not checked at the SNPs 1, mixed 34
    # fix markers by assembly category: B/D SNP 549, not a B/D SNP 189, not checked 69, a C57BL/6 carries the DBA/2J base 60
    # GN markers wrong in >= 3 strains: marker errors 28, doubtful (kept as GN says) 5
python3 scripts/fix_truth.py $GENO fixed/BXD_current_rev050423.fixed-20261020.txt fixed-20261020 BXD194 fixes=fixed/gn_genotype_fixes.tsv && bgzip -l 9 -f fixed/BXD_current_rev050423.fixed-20261020.txt
```

The runs left on the corrected GN copy; `EXPECT_CONSENSUS` is the number of consensus vs GN disagreeing pairs on the page:

```shell
EXPECT_CONSENSUS=2316 python3 scripts/gn_small_errors.py $T cis_eqtl/corr/roles.loci.fixed-20261020.tsv.gz cis_eqtl/corr/votes.tsv.gz cis_eqtl/data/refGene.txt.gz fixed/gn_small_errors.fixed-20261020.tsv snp=calls/gatk_sites/gn_markers_snp.tsv.gz asm=fixed/gn_markers_asm.positions-20261202.tsv.gz "gatk=calls/gatk/gatk:gatk" "consensus=calls/consensus/consensus:consensus" "kmer_mc=calls/kmer_mc/kmer_mc:kmer_mc" "kmer_pggb=calls/kmer_pggb/kmer_pggb:kmer_pggb" "bcbxd=calls/bcbxd/bcbxd:bcbxd"
    # runs 67: SNP check: GN right at the SNPs: our breakpoint, not a GN error 47, marker not genotypable: crossover between the GATK SNPs around it, kept as GN says 7, our DNA at the SNPs 7 (6 where the expression disagrees, kept as GN says, user 2026-11-30; BXD90 chr14 119.985 Mb, new with BXD90), no SNP call 4, marker not diagnostic 2
    # the 7: BXD45, BXD55, BXD216 chr5 rsm10000002993; BXD95, BXD196 chr2 rsm10000001478; BXD152, BXD155 chr19 rsm10000013986 (decided 2026-11-25: keep as GN says)
    # DNA only by group: marker wrong in 3+ strains 27, one marker, breakpoint one marker off 19, one marker, GN double crossover 5, no second evidence 3, one marker, short tract in our DNA 1
```

Each group of runs against 10000 draws of the same runs (strain, chromosome, consecutive marker count) among the markers where the strain has a DNA call:

```shell
python3 scripts/gn_errors_perm.py $T fixed/gn_small_errors.fixed-20261020.tsv annot/mm10.annot.json annot/region "gatk=calls/gatk/gatk:gatk" "consensus=calls/consensus/consensus:consensus" 10000 1 fixed/gn_errors_perm.fixed-20261020.tsv snp=calls/gatk_sites/gn_markers_snp.tsv.gz
    # all 67 runs, observed vs random mean (p): genes per Mb 10.97 vs 8.91 (0.0785), GC 0.4366 vs 0.4240 (0.0031), segdup 0.0299 vs 0.0146 (0.255), LINE cover 12.36 vs 15.18% (0.200)
    # pairs of runs of different strains within 1 Mb 106 vs 5.27 (0.0001), runs sharing a GN marker 43 vs 0.70 (0.0001)
    # our DNA at the SNPs (7 runs): genes per Mb 12.86 vs 8.51 (0.215), GC 0.4719 vs 0.4268 (0.0008), pairs within 1 Mb 0 vs 0.03 (1.0)
```

Enrichment of the error markers in clustered gene families and segmental duplications (Rob Williams, call 2026-11-12), against all GN markers:

```shell
python3 scripts/gene_family_test.py $T cis_eqtl/data/refGene.txt.gz annot/mm10.annot.json fixed/gn_small_errors.fixed-20261020.tsv fixed/gn_genotype_fixes.tsv fixed/gn_doubtful_regions.tsv fixed/gene_family_test.fixed-20261020.tsv
    # family clusters 97, 97.1 Mb (olfactory receptors 33, Zfp 19, vomeronasal receptors 15, ...); background: in clusters 0.0288, in segdups 0.0236 of 21056 markers
    # doubtful markers 5: clusters 0, segdups 0; GN marker errors 27: clusters 3 (p more 0.0419); markers of the runs left 40: clusters 1 (p fewer 0.679), segdups 0 (p fewer 0.385); all fixed markers 556: clusters 12 (p fewer 0.187), segdups 8 (p fewer 0.0927)
```

B/D call bias among discordant calls, method B and truth D against method D and truth B, counted as runs (consecutive discordant points of one strain in one direction), exact binomial, genome-wide and per 1 Mb window (BH q):

```shell
python3 scripts/call_bias.py $T calls/bcbxd/windows.tsv.gz fixed/call_bias.fixed-20261020 "kmer_mc=calls/kmer_mc/kmer_mc:kmer_mc" "kmer_pggb=calls/kmer_pggb/kmer_pggb:kmer_pggb" "node_coverage=calls/node_coverage/node_coverage:node_coverage" "consensus=calls/consensus/consensus:consensus" "gatk=calls/gatk/gatk:gatk" "@gatk=calls/gatk/gatk:gatk"
    # runs method B / truth D vs D / B (share B, p): consensus vs GN 219 / 299 (0.4228, 0.000507), vs BC-BXD 53 / 92 (0.3655, 0.00151; BC-BXD with chrX), vs GATK 528 / 565 (0.4831, 0.276)
    # kmer_mc vs GATK 336 / 384 (0.4667, 0.0798), kmer_pggb vs GATK 228 / 246 (0.4810, 0.435), gatk vs GN 642 / 611 (0.5124, 0.397), node_coverage vs GATK 714 / 1599 (0.3087, 2.36e-77)
```

## Final calls

One value per strain at every GN marker, where the corrected GN copy and our calls agree (decided 2026-12-02: correct GN where we know it is wrong, our calls where we know they are wrong, GATK where we know it is wrong; when unsure GN, GATK or the majority). Rules in `scripts/reconcile.py`: GATK (100 kb window, else the SNPs at the marker on a tract of 2 kb or more) decides between GN and our consensus, the cis-eQTL verdict of the run breaks a tie in favour of GN, without GATK GN stays; markers at the same bp get one value. Where our call changes, the new value covers the GATK SNP tract around the marker only where the consensus already had a call (a gap stays a gap, as GAPMAX), else the marker base. The final calls (`calls/final/`) are the source of graph 3; the final GN copy is matrix 1 (decided 2026-12-03: give it to Flavia for tests).

```shell
python3 scripts/reconcile.py $T calls/consensus/consensus calls/gatk/gatk calls/gatk_sites/gn_markers_snp.tsv.gz fixed/gn_small_errors.fixed-20261020.tsv calls/gatk_sites/kmer_names.txt calls/final/final fixed/BXD_current_rev050423.final-20261202.txt fixed/final_cells.tsv && bgzip -l 9 -f fixed/BXD_current_rev050423.final-20261202.txt fixed/final_cells.tsv
    # 3,011,008 cells (152 strains, 9 without a GN column: BXD194, BXD221-227, Cep290): agree 2,974,558; our call wrong (GATK = GN) 28,828; GN wrong (GATK = ours) 2,535; tie by expression, GN kept 14; majority 640; no GATK, GN kept 2,191; same bp 16 (14 GN positions hold 2 or more markers, 23 cells where GN gives them different values); GN without a call 7; GATK wrong (GN = ours) 2,219
    # bp over 152 strains B 189.63 -> 190.06 Gb, D 188.22 -> 187.64 Gb, H 8.88 -> 8.61 Gb; segments 15,352 -> 44,547
    # final GN against GN's file: BXD194 removed, 69 positions moved, 3,824 of 4,927,104 cells changed in 143 strains: H to D 1,323, H to B 1,154, B to D 704, D to B 377, B to H 105, D to H 102, U to D 37, U to B 16, U to H 6
```

## Page

Sample and strain anomalies against the GN columns:

```shell
# local
cd $R
python3 scripts/anomalies.py $GENO calls/consensus:consensus:consensus 0.995 0.01 page/anomalies.json
    # strains 150, GN columns 198, own column not best 9: BXD194, BXD221-BXD227 and BXD24-Cep290 (no column)
```

Every method in one interactive page, strains on rows, the genome on x.
The GN errors tab needs the methods table, which comes from the built page, so we build the page twice:

```shell
# chrY (decided 2026-11-25): GATK chrY windows from $c/gatk/seg_y (gatk_seg.py on gatk/y: sites.chrY.tsv.gz from the all-chromosome VCF, 3585 founder SNPs, plus links to chr1-19 and X), chrY rows appended to calls/gatk; sex from samtools idxstats of the 158 10x BAMs (fixed/bam_idxstats.tsv)
for f in seg_y/gatk.*.seg.tsv; do g=calls/gatk/$(basename $f); grep -q -P '\tchrY\t' $g || awk -F'\t' 'BEGIN{OFS="\t"} NR>1 && $2=="chrY"{$1="gatk"; print}' $f >> $g; done   # chrY appended to calls/gatk (consensus islands on chrY need GATK to confirm)
# alignment date of each 10x BAM, the only date in the BAMs: DT of the @RG, when Long Ranger 2.1.6 aligned the reads (the animal was sequenced before; user 2026-11-24 asked for the sequencing year)
ssh isaac 'D=/lustre/isaac24/proj/UTHSC0007/DNA_seq_bam_files; ST=/lustre/isaac24/proj/UTHSC0007/guarracino/condatools/pggb/0.7.4/bin/samtools; echo -e "bam\tlongranger_rg_date"; for b in $D/*.bam; do d=$($ST view -H $b | grep ^@RG | grep -o "DT:[0-9-]*") || { echo "skip $b" >&2; continue; }; echo -e "$(basename $b _phased_possorted_bam.bam)\t${d#DT:}"; done' > fixed/bam_align_date.tsv
    # 169 BAMs (mtDNA_copy_number_SD.bam truncated, skipped): 2017-10 1, 2017-11 7, 2017-12 10, 2018-01 16, 2018-02 11, 2018-03 19, 2018-04 32, 2018-05 72, 2019-07 1 (BXD194_redo)
python3 scripts/chry.py fixed/bam_idxstats.tsv calls/gatk_sites/kmer_names.txt $EPOCHS annot/mm10.genomicSuperDups.txt.gz fixed/chry.json fixed/chry.tsv "consensus=calls/consensus:consensus" "kmer_mc=calls/kmer_mc:kmer_mc" "kmer_pggb=calls/kmer_pggb:kmer_pggb" "gatk=calls/gatk:gatk"
    # 152 strains with a BAM: male 151, female 1 (BXD31_TyJ: chrX 0.89 of the autosome depth, chrY 0.025); trusted part 0-5 Mb (the rest of chrY 0.9 or more segmental duplication)
    # consensus Y call of male strains: D 129 (all epochs), B 14 (all epoch 3: BXD71, 73, 73a, 73b, 75, 77, 79, 83, 84, 85, 87, 88_2, 95, 102); consensus, kmer_mc, kmer_pggb and GATK the same in all 142 male strains with all 4 (D 128, B 14), GATK D in the 9 GATK-only strains
    # not on chrY: node_coverage, kmer_mc_mhaesc, kmer_pggb_mhaesc (mhaESC has no Y); BC-BXD (at most 2 reads per 1 Mb window in chrY 0-5 Mb, called only at 90-91 Mb, the pseudoautosomal region)
# our genotypes at the GN markers, the page's download (decided 2026-11-30: a GN file for the 150 strains, U where the founders are identical)
EXPECT_DISAGREE=2316 python3 scripts/gn_geno.py $GENO calls/consensus/consensus annot/mm10.annot.json 50 page/bxd-consensus.geno.txt page/bxd-consensus.founder_identical.tsv truth=$T
    # 21056 markers x 152 strains: B 1587264, D 1513790, H 70091, U 29367; markers in founder-identical 1 Mb bins 1150 (U cells there 22476); B/D cells against the GN copy 2316, as the methods table
PAGE=("k-mer, MC graph, B = mhaESC|kmer_mc_mhaesc|kmer_mc_mhaesc|calls/kmer_mc_mhaesc" "k-mer, PGGB graph, B = mhaESC|kmer_pggb_mhaesc|kmer_pggb_mhaesc|calls/kmer_pggb_mhaesc" "k-mer, MC graph|kmer_mc|kmer_mc|calls/kmer_mc" "k-mer, PGGB graph|kmer_pggb|kmer_pggb|calls/kmer_pggb" "node coverage|node_coverage|node_coverage|calls/node_coverage" "GATK alignment|gatk|gatk|calls/gatk" "consensus|consensus|consensus|calls/consensus|page/bxd-consensus" cis=cis_eqtl/spleen/explore.json anom=page/anomalies.json lab=cis_eqtl/corr/expr_identify.orig.json.gz ds=cis_eqtl/corr/gn_dataset_info.orig.tsv loci=cis_eqtl/corr/case_loci.orig.json.gz mh=cis_eqtl/corr/manhattan.orig.json.gz rule=cis_eqtl/corr/roles.loci.orig.tsv.rule.json "ids=RNA-seq reads (ENA)|cis_eqtl/corr/rna_identify.tsv|cis_eqtl/corr/rna_runs.tsv|calls/rna_ena/rna_windows.tsv.gz" "ids=BC-BXD DNA|cis_eqtl/corr/bcbxd_identify.tsv|cis_eqtl/corr/bcbxd_runs.tsv|calls/bcbxd/windows_all.tsv.gz" "ids=GATK DNA|cis_eqtl/corr/gatk_bam_identify.tsv|cis_eqtl/corr/gatk_runs_bam.tsv|calls/gatk:gatk:gatk" "dna=BC-BXD|calls/bcbxd/windows.tsv.gz" chry=fixed/chry.json nogn=BXD221,BXD222,BXD223,BXD224,BXD225,BXD226,BXD227)
mkdir -p /tmp/page1 && python3 scripts/mosaic.py $T $EPOCHS scripts/mosaic.html /tmp/page1/bxdtyper-v1-mosaic.html "${PAGE[@]}" annot=annot/mm10.annot.json ranno=annot/region
python3 scripts/methods_table.py /tmp/page1/bxdtyper-v1-mosaic.html fixed/methods.main.tsv
    # genome called and GN disagreeing pairs (an H call is not compared): kmer_mc 92.07% 3889, kmer_pggb 88.59% 3406, node_coverage 97.57% 34436, gatk 50.93% 1803 (with chrX), consensus 93.25% 2316; GeneNetwork 95.97% over the strains it has a column for
python3 scripts/gn_errors_page.py page/gn-corrections-20261021.md fixed/expr_fixes.fixed-20261020.tsv fixed/gn_genotype_fixes.tsv fixed/gn_doubtful_regions.tsv $T calls/bcbxd/windows.tsv.gz calls/consensus fixed/methods.main.tsv cis_eqtl/corr/gatk_check.orig.log cis_eqtl/corr/gatk_check.fixed-20261020.log fixed/gn_small_errors.fixed-20261020.tsv cis_eqtl/corr/votes.tsv.gz cis_eqtl/data/api cis_eqtl/corr/expr_identify.fixed-20261020.tsv cis_eqtl/corr/expr_identify.fixed-20261020.json.gz fixed/call_bias.fixed-20261020.summary.tsv fixed/gn_errors_perm.fixed-20261020.tsv fixed/gene_family_test.fixed-20261020.tsv fixed/asm_check.tsv calls/gatk_sites/gn_markers_snp.tsv.gz $EPOCHS annot/region fixed/gn_markers_asm.tsv.gz fixed/bam_align_date.tsv page/gn-errors.json && bgzip -f -l 9 page/gn-errors.json
python3 scripts/mosaic.py $T $EPOCHS scripts/mosaic.html page/bxdtyper-v1-mosaic.html "${PAGE[@]}" gnerr=page/gn-errors.json.gz annot=annot/mm10.annot.json ranno=annot/region
    # interior haplotype blocks, median Mb: consensus F2 16.96, AI 13.05; GeneNetwork F2 17.57, AI 12.54; bias windows q < 0.05: 81 of 5341; dated dataset names 184 of 187
cd page && python3 ../scripts/standalone.py bxdtyper-v1-mosaic.html bxd-typer.html bxdtyper-v1-mosaic.cis.json bxdtyper-v1-mosaic.gnvotes.json bxdtyper-v1-mosaic.gnexpr.*.json bxdtyper-v1-mosaic.ranno.chr*.json bxd-consensus.geno.txt bxd-consensus.founder_identical.tsv && cd ..   # one file for the repository, opens from disk (decided 2026-12-01)
    # 41 side files embedded (16.7 MB); page 29.7 MB, gzip 6.3 MB; page/bxd-typer.html 8.4 MB
```

## Documents sent

The three documents sent on 2026-10-21 (`page/bxd-label-corrections.html`, `page/bxd-label-corrections-email.html`, `page/gn-corrections-20261021.md`) are frozen as sent; we removed their scripts (fix_page.py, arthur_md.py, static_page.py) on 2026-12-01. `page/gn-corrections-20261021.md` is in the repository since 2026-12-01 (the Corrections tab reads it); the two label pages stay only on Andrea's computer.

## Pangenome genotypes

Matrix 2, by inheritance (decided 2026-11-27): the bubbles of the founder MC graph (mm10, mhaESC, DBA/2J) on the mm10 path, then each strain the allele of the founder its consensus calls at the bubble; B from mm10 where mhaESC has no allele (mostly chrY), chrY outside 0.5-5 Mb flagged YREP:

```shell
# ISAAC
cd $out; mkdir -p pangeno; VG=/lustre/isaac24/proj/UTHSC0007/guarracino/tools/vg-1.76.1-SUBCHAIN-SCORE-SAMPLENAME/vg; BG=$CT/pggb/0.7.4/bin/bgzip
sbatch -A ACF-UTHSC0007 -p short -q short -c 16 --mem=120G -t 3:00:00 -J decon -o pangeno/decon.log --wrap "set -euxo pipefail; \time -v $VG deconstruct -P mm10 -t 16 -v graphs/mc/mcdef.gbz | $BG -l 9 -@ 8 > pangeno/mcdef.deconstruct.vcf.gz"
    # 6.5 min, 35 GB; 9557438 bubbles, samples DBA2J and mhaESC (haploid GT)
printf "BXD44_RwwJ\nBXD90_RwwJ\n" > pangeno/samp/strains_bam2.txt; cat smoothing/s152b/strains150.txt pangeno/samp/strains_bam2.txt > pangeno/samp/strains152.txt
j=$(sbatch --parsable -A ACF-UTHSC0007 -p short -q short -c 4 --mem=48G -t 3:00:00 -J pangeno -o pangeno/pangeno152.log --wrap "set -euxo pipefail; python3 scripts/pangeno.py pangeno/mcdef.deconstruct.vcf.gz calls/consensus/consensus pangeno/samp/strains152.txt pangeno/bxd152.inherited.vcf pangeno/bxd152.inherited.counts.tsv 500000-5000000; $BG -f -l 9 -@ 4 pangeno/bxd152.inherited.vcf")
sbatch --dependency=afterok:$j -A ACF-UTHSC0007 -p short -q short -c 2 --mem=32G -t 3:00:00 -J pgcheck -o pangeno/check152.log --wrap "set -euxo pipefail; python3 scripts/pangeno_check.py pangeno/bxd152.inherited.vcf.gz cis_eqtl/gatk/y cis_eqtl/gatk/kmer_names.txt pangeno/bxd152.inherited.gatk_check.tsv"
    # 6 min; bubbles 9557438: written 8878354 (founders differ; B from mm10 where mhaESC has no allele 1803304, YREP 1796943), DBA2J without an allele 425614, both the same 253470; counts and the GATK table in fixed/pangeno/
    # against GATK at 4083078 founder SNPs that are SNV bubbles (mhaESC allele = REF at 4083015; chrY 1440): strain x site 618498361, agree 0.99689, B/D only 0.99988 of 601286845
    # the disagreements are mostly ours D, GATK H at single SNPs (1554861; BXD170_RwwJ 78783, BXD29_Ty 58163), where our GATK 100 kb windows say D; per strain agree min 0.97762 (BXD170_RwwJ), median 0.99760, max 0.99910
mkdir -p pangeno/split && cd pangeno/split
zcat ../bxd152.inherited.vcf.gz | awk -F'\t' '/^#/ {h = h $0 "\n"; next} $1 != c {if (c != "") close(f); c = $1; f = "bxd152.graph." c ".vcf"; printf "%s", h > f} {print > f}'; for f in bxd152.graph.*.vcf; do $BG -f -l 9 -@ 4 $f; done
    # 23 files, 8878354 records; chr1 709470 records 14.1 MB, chrY 1799096 records 30.0 MB (decided 2026-12-02: one file is fine)
# local
rsync -a "$I/pangeno/split/bxd152.graph.*.vcf.gz" $R/matrices/graph/
```

The strain-path graph, as Macias-Velasco et al. 2026 did for the CC (decided 2026-11-27): each strain sampled from its own k-mers as paths of the founder graph, two paths (decided 2026-12-01: one path cannot carry H; vg haplotypes --preset diploid --diploid-sampling, males one path on chrX and chrY with --half-cov-contig), all 152 merged with the founders onto the same nodes in one graph; then chrY by inheritance, since the sampled chrY paths are mixed in the chrY repeats (chrY 0-0.5 Mb: one bubble per 17 bp, 28659 of 30812 bubbles of 0-5 Mb): each male gets a copy of its founder's chrY walk (mm10 for a B chrY, the 22 DBA2J chrY walks for D, by fixed/chry.tsv), a female none; one copy of chrM, and of the chrX contigs in males:

```shell
# ISAAC
cd $out; W=$SCR/samp2; T=$SCR/ygfa; mkdir -p $T pangeno/graph/logs; rsync -a $R/fixed/chry.tsv $I/pangeno/samp/chry.tsv   # the rsync from local
d=$(sbatch --parsable -A ACF-UTHSC0007 -p short -q short -c 1 --mem=2G -t 3:00:00 -J graph152 -o pangeno/graph/logs/driver.log scripts/graph152_driver.sh)   # pangeno_paths.sh in batches of 50 (QOS 56 jobs per user)
m=$(sbatch --parsable --dependency=afterok:$d -A ACF-UTHSC0007 -p short -q short -c 16 --mem=250G -t 3:00:00 -J mergeD -o pangeno/graph/logs/merge.log scripts/pangeno_merge.sh pangeno/samp/strains152.txt $W $W/bxd152d)
sbatch --dependency=afterok:$m -A ACF-UTHSC0007 -p short -q short -c 16 --mem=250G -t 3:00:00 -J graphY -o pangeno/graph/logs/graphY.log --wrap "set -euxo pipefail; $VG convert -f $W/bxd152d.gbz > $T/bxd152d.gfa; python3 scripts/pangeno_y.py pangeno/samp/chry.tsv pangeno/samp/strains152.txt < $T/bxd152d.gfa > $T/bxd152dy.gfa; $VG gbwt -G $T/bxd152dy.gfa --gbz-format -g pangeno/graph/bxd152.gbz; $VG paths -M -x pangeno/graph/bxd152.gbz | cut -f3,5 | sort | uniq -c > pangeno/graph/bxd152.paths_per_sample.txt; $VG deconstruct -P mm10 -t 16 pangeno/graph/bxd152.gbz | $BG -l 9 -@ 4 > pangeno/graph/bxd152.vcf.gz"
    # sampling 2 h 17 min (6 min per strain, test BXD124_RwwJ chr8 where the founders differ: paths B+D in its H tracts 0.991 and 0.992, B+B in B 0.954, D+D in D 0.977); merge 1 h 34 min; graphY 45 min
    # pangeno_y.py: chrY B 14, D 137 (22 DBA2J chrY walks), none for the female BXD31_TyJ; strain chrY walks dropped 405; one copy of chrM (152) and of chrX in males (151)
    # copies per strain: autosomes 2 in all 152; chrM 1; chrX 1 in the 151 males, 2 in BXD31_TyJ; chrY 1 in the 151 males; unplaced chrY contigs only in the 14 B chrY males; pangeno/graph/bxd152.gbz 1429603352 bytes, bxd152.vcf.gz 9557438 records
sbatch -A ACF-UTHSC0007 -p short -q short -c 2 --mem=96G -t 3:00:00 -J cmp152 -o pangeno/graph/logs/cmp152.log --wrap "set -euxo pipefail; python3 scripts/pangeno_cmp.py pangeno/graph/bxd152.vcf.gz pangeno/bxd152.inherited.vcf.gz cis_eqtl/gatk/y cis_eqtl/gatk/kmer_names.txt pangeno/graph/cmp152.tsv"
    # 56 min; GATK founder SNPs (chrX 3744437, chrY 212511 strain x site), 618498361 strain x site: graph 0.99636, inheritance 0.99689; where they differ GATK sides with inheritance 370556, with the graph 40602
    # per strain median graph 0.99704, inheritance 0.99761; lowest graph BXD170_RwwJ 0.9768, BXD29_Ty 0.9814 (also the lowest by inheritance)
    # agreement of the two ways: SNV 0.98677, indel 0.93633, MNV 0.97824, SV 0.95578; copied to fixed/pangeno/cmp152.tsv
```

## Matrix 1: genotypes at mm10 positions

Every GN marker and every mm10 site where the founders differ (GATK founder SNPs as above, and founder indels with the same filter), the consensus call at each; one file per chromosome in `matrices/mm10/`:

```shell
# ISAAC
cd $c/gatk
sbatch -A ACF-UTHSC0007 -p short -q short -c 2 --mem=8G -t 3:00:00 --array=1-21 -J findel -o indels_%a.log ../../scripts/founder_indels.sh
    # founder indels: chr1 58226, chr2 45650, chr3 37151, chr4 35360, chr5 27965, chr6 29361, chr7 43504, chr8 37987, chr9 26368, chr10 20293, chr11 34110, chr12 26265, chr13 21961, chr14 41958, chr15 17411, chr16 15856, chr17 25407, chr18 12884, chr19 17360, chrX 3223, chrY 672
# local
cd $R; mkdir -p calls/gatk_founder_variants
rsync -a "$I/cis_eqtl/gatk/indels.chr*.tsv.gz" calls/gatk_founder_variants/
ssh isaac 'zcat /lustre/isaac24/proj/UTHSC0007/guarracino/t2t-mouse/vg-haplotypes/cis_eqtl/gatk/y/sites.chrY.tsv.gz | cut -f1,2' | bgzip -l 9 > calls/gatk_founder_variants/snps.chrY.tsv.gz
    # 3585 chrY founder SNPs
python3 scripts/matrix_mm10.py $GENO calls/consensus/consensus calls/gatk_sites calls/gatk_founder_variants matrices/mm10 geno=page/bxd-consensus.geno.txt
    # 152 strains; rows 5135973 (GN markers 21056, founder SNP rows 4555510, founder indel rows 578972; a GN marker on a founder SNP is one row); cells B 391170297, D 369367512, H 19643359, U 486728
    # against page/bxd-consensus.geno.txt at the 21056 GN markers x 152 strains: 0 cells differ; largest file chr1 3.9 MB, all 38 MB
rsync -a $I/cis_eqtl/gatk/y/sites.chrY.tsv.gz calls/gatk_founder_variants/sites.chrY.tsv.gz   # chrY founder SNPs with the GATK genotypes
python3 scripts/matrix_check.py matrices/mm10 calls/gatk_sites calls/gatk_founder_variants $T fixed/matrix_check.tsv
    # GN markers against the corrected GN copy: B/D cells 2943627, agree 2941314 (0.99921)
    # GATK at the snp rows that are GN markers: compared 2628774, agree 2614161 (0.99444); at the other snp rows: compared 686857709, agree 684530668 (0.99661); chrX 0.99183 and 0.99494, chrY 487065 of 512669 (0.950)
    # disagreements with GATK: matrix D, GATK H 1864611 (0.796), matrix H, GATK B 207472, matrix B, GATK H 152975, matrix D, GATK B 71566, matrix B, GATK D 28843, matrix H, GATK D 16187
```
