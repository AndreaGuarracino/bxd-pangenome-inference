# bxd-typing

Genotypes of the BXD mouse strains from short reads, using a pangenome of C57BL/6J (B) and DBA/2J (D), and a check of the GeneNetwork genotypes with DNA and gene expression.

## The page

Download `page/bxd-typer.html` and open it in a browser (Chrome, Firefox, Safari). It is one self-contained file (8.4 MB) and works offline; it needs a browser from 2023 or later (Chrome 80, Firefox 113, Safari 16.4), which unpacks it on opening.

- **Genotypes**: every strain along the genome, for GeneNetwork and each of our methods.
- **Expression check**: where a strain's gene expression disagrees with its genotype, and whether each expression sample matches its strain label.
- **Open errors**: the places where our DNA and GeneNetwork still disagree, grouped by why each one stays.
- **Error detail**: the evidence for one of those places.
- **Corrections**: every correction we made, in time order.
- **Downloads** (Genotypes tab): our genotypes at the GeneNetwork markers in GeneNetwork's `.geno` format.

## The genotype file

`page/bxd-typer.html` → Downloads → `bxd-consensus.geno.txt`: our consensus genotype (B, D, H, U) for 150 strains at the 21,056 GeneNetwork markers. U where no method can tell the two parents apart, including the regions where C57BL/6J and DBA/2J are nearly identical (listed in `page/bxd-consensus.founder_identical.tsv`).

## Layout

- `calls/<method>/`: genotype segments per strain and method (`kmer_mc`, `kmer_pggb`, `kmer_mc_mhaesc`, `kmer_pggb_mhaesc`, `node_coverage`, `gatk`, `consensus`, `bcbxd`).
- `cis_eqtl/`: expression data checks.
- `fixed/`: our corrected copy of the GeneNetwork genotypes, the corrections, and results on them.
- `annot/`: mm10 annotation used by the page.
- `page/`: the page (`bxd-typer.html`) and the files it offers for download.
- `inputs/`: inputs from other projects (`inputs/genenetwork/`).
- `scripts/`: every script that makes the results; `scripts/ab_check.sh` reruns the local part of the pipeline, from the files below to the page, into one directory.

## Rerun

`pipeline.md` has every command, in order, on ISAAC and on a computer, with the numbers each step printed. The ISAAC steps read their inputs under `/lustre/isaac24/proj/UTHSC0007/guarracino/t2t-mouse/vg-haplotypes/` (`$out` in `pipeline.md`), which every member of the UTHSC0007 project can read; write your outputs into your own directory.

On a computer (python3 with numpy, pandas and numba; htslib's bgzip; google-chrome), after copying the large files of the Data section below:

```shell
bash scripts/ab_check.sh /path/to/out   # the consensus, the expression checks, the GeneNetwork errors and the page, into one directory
```

## Pangenome genotypes

Every bubble of the founder graph (mm10, mhaESC, DBA/2J) on mm10, with each strain's allele, on ISAAC:

- `/lustre/isaac24/proj/UTHSC0007/guarracino/t2t-mouse/vg-haplotypes/pangeno/bxd150.inherited.vcf.gz` (147 MB): each strain gets the allele of the parent that our consensus calls at the bubble. 7,077,303 bubbles where the parents differ, 150 strains. Counts in `fixed/pangeno/bxd150.inherited.counts.tsv`, the check against GATK in `fixed/pangeno/bxd150.inherited.gatk_check.tsv`.
- `/lustre/isaac24/proj/UTHSC0007/guarracino/t2t-mouse/vg-haplotypes/pangeno/samp/bxd150.gbz`, `bxd150.gbwt` and `bxd150.vcf.gz`: each strain as one path sampled from its own k-mers, all 150 in one graph with the founders, and the bubbles of that graph.

## Data

Small files are in this repository (path from its root). Large files are on ISAAC (absolute path, readable by the UTHSC0007 project); downloaded files also have their URL.

In this repository:

- `inputs/genenetwork/BXD_current_rev050423.txt.gz`: the GeneNetwork genotypes we check (21,056 markers, 198 BXD and 37 F1 columns, mm10; md5 of the uncompressed file faaad431ff63c79f245e20690f3c8446).
- `inputs/genenetwork/epochs_full.txt`: the breeding epoch of each strain.
- `fixed/BXD_current_rev050423.fixed-20261020.txt.gz`: our corrected copy of the GeneNetwork genotypes; `fixed/gn_genotype_fixes.tsv` and `fixed/expr_fixes.fixed-20261020.tsv`: the corrections.
- `calls/<method>/`: genotype segments per strain; `calls/bcbxd/windows.tsv.gz`: BC-BXD DNA per 1 Mb window; `calls/rna_ena/rna_windows.tsv.gz`: calls from public RNA-seq.
- `calls/gatk_sites/`: GATK founder SNPs per chromosome (`sites.chr*.tsv.gz`) and at the GeneNetwork markers (`gn_markers_snp.tsv.gz`); `calls/gatk_ad/ad_windows.tsv.gz`: GATK allele depths per window.
- `cis_eqtl/data/refGene.txt.gz`: from https://hgdownload.soe.ucsc.edu/goldenPath/mm10/database/refGene.txt.gz (2026-10-02).
- `cis_eqtl/data/ena/`: read reports of 8 RNA-seq projects from https://www.ebi.ac.uk/ena/portal/api/filereport (2026-10-03).
- `cis_eqtl/data/gn_catalog/`: the GeneNetwork expression datasets of the BXD, from https://genenetwork.org/api/v_pre1 (2026-10-02).
- `cis_eqtl/spleen/explore.json`: the spleen expression check shown in the page.
- `annot/mm10.gap.txt.gz` (from https://hgdownload.soe.ucsc.edu/goldenPath/mm10/database/gap.txt.gz), `annot/mm10.gc1mb.tsv`, `annot/mm10.annot.json` and `annot/region/`: mm10 annotation for the page.

On ISAAC, under `/lustre/isaac24/proj/UTHSC0007/guarracino/t2t-mouse/vg-haplotypes/`:

- `cis_eqtl/corr/multi_sweep.kmer_mc.votes.tsv.gz` and `cis_eqtl/corr/multi_sweep.orig.kmer_mc.votes.tsv.gz` (56 MB each): the expression votes on our corrected and on the original GeneNetwork genotypes; copy them to `cis_eqtl/corr/votes.tsv.gz` and `cis_eqtl/corr/votes.orig.tsv.gz`.
- `cis_eqtl/data/api/` and `cis_eqtl/data/api_extra/` (3.9 GB): GeneNetwork expression of 187 datasets, from https://genenetwork.org/api/v_pre1 and https://files.genenetwork.org/current (2026-10-02 to 2026-10-04); copy them to `cis_eqtl/data/`.
- `annot/mm10.rmsk.txt.gz` (142 MB) and `annot/mm10.genomicSuperDups.txt.gz` (38 MB): from https://hgdownload.soe.ucsc.edu/goldenPath/mm10/database/ (2026-11-12); copy them to `annot/`.
- `graphs/mc/mcdef.gbz`: the founder graph (mm10, mhaESC, DBA/2J).

Other data on ISAAC that the pipeline reads:

- GATK joint calls of 157 samples (David Ashbrook): `/lustre/isaac24/proj/UTHSC0007/Joint_calling/June_2020/Merged_gvcf_files_autosomes_April_2022_recalibrated_all_variants_PASSED.recode.vcf.gz`.
- BC-BXD BAMs: `/lustre/isaac24/proj/UTHSC0007/BC-BXD-WGS_Dec_2023/BXD/bam`.
