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

## The three products

1. **Matrix 1, genotypes at mm10 positions** (`matrices/mm10/bxd152.mm10.chr*.tsv.gz`, one file per chromosome): 152 strains (columns) at 5,135,973 mm10 positions (rows): all 21,056 GeneNetwork markers (marker name and cM in the row) and every site where C57BL/6J and DBA/2J differ in the GATK joint calls (4,555,510 SNP rows, 578,972 indel rows). Values: our consensus call, B (C57BL/6J), D (DBA/2J), H (both) or U (no call: no evidence, between a B and a D call, or where the two parents are nearly identical).
2. **Matrix 2, genotypes at the bubbles of the parents' graph** (`matrices/graph/bxd152.graph.chr*.vcf.gz`, one VCF per chromosome): 8,878,354 bubbles of the graph of mm10, mhaESC (C57BL/6J) and DBA/2J where the two parents carry different alleles (SNVs, indels, MNVs, structural variants), each strain with the allele of the parent our consensus calls there. On chrY, outside 0.5-5 Mb, bubbles in repeats carry the flag YREP.
3. **The parents' graph with the strains as paths** (on ISAAC: `/lustre/isaac24/proj/UTHSC0007/guarracino/t2t-mouse/vg-haplotypes/pangeno/graph/bxd152.gbz`, 1.4 GB, and its bubbles `bxd152.vcf.gz`): mm10, mhaESC, DBA/2J and the 152 strains, each strain sampled from its own reads, two paths per strain (one per chromosome copy, so heterozygous tracts carry both alleles), one path on chrX and chrY in males, chrY copied from the father's founder. Against GATK at the parents' SNPs it agrees with the strains at 0.99636, matrix 2 at 0.99689.

The page also offers our genotypes at the GeneNetwork markers in GeneNetwork's `.geno` format (`bxd-consensus.geno.txt`); they equal matrix 1 at those markers.

## Layout

- `calls/<method>/`: genotype segments per strain and method (`kmer_mc`, `kmer_pggb`, `kmer_mc_mhaesc`, `kmer_pggb_mhaesc`, `node_coverage`, `gatk`, `consensus`, `bcbxd`).
- `cis_eqtl/`: expression data checks.
- `fixed/`: our corrected copy of the GeneNetwork genotypes, the corrections, and results on them.
- `annot/`: mm10 annotation used by the page.
- `page/`: the page (`bxd-typer.html`) and the files it offers for download.
- `matrices/`: matrix 1 (`mm10/`) and matrix 2 (`graph/`).
- `inputs/`: inputs from other projects (`inputs/genenetwork/`).
- `scripts/`: every script that makes the results; `scripts/ab_check.sh` reruns the local part of the pipeline, from the files below to the page, into one directory.

## Rerun

`pipeline.md` has every command, in order, on ISAAC and on a computer, with the numbers each step printed. The ISAAC steps read their inputs under `/lustre/isaac24/proj/UTHSC0007/guarracino/t2t-mouse/vg-haplotypes/` (`$out` in `pipeline.md`), which every member of the UTHSC0007 project can read; write your outputs into your own directory.

On a computer (python3 with numpy, pandas and numba; htslib's bgzip; google-chrome), after copying the large files of the Data section below:

```shell
bash scripts/ab_check.sh /path/to/out   # the consensus, the expression checks, the GeneNetwork errors and the page, into one directory
```

## Data

Small files are in this repository (path from its root). Large files are on ISAAC (absolute path, readable by the UTHSC0007 project); downloaded files also have their URL.

In this repository:

- `inputs/genenetwork/BXD_current_rev050423.txt.gz`: the GeneNetwork genotypes we check (21,056 markers, 198 BXD and 37 F1 columns, mm10; md5 of the uncompressed file faaad431ff63c79f245e20690f3c8446).
- `inputs/genenetwork/epochs_full.txt`: the breeding epoch of each strain.
- `fixed/BXD_current_rev050423.positions-20261202.txt.gz`: the GeneNetwork genotypes with 69 marker positions corrected (checked against EVA, MUGA-family array probes and GATK; `fixed/gn_marker_positions.tsv` has every marker, its GeneNetwork position and the position used).
- `fixed/BXD_current_rev050423.fixed-20261020.txt.gz`: our corrected copy of the GeneNetwork genotypes; `fixed/gn_genotype_fixes.tsv` and `fixed/expr_fixes.fixed-20261020.tsv`: the corrections.
- `fixed/BXD_current_rev050423.final-20261202.txt.gz`: the final GeneNetwork genotypes, in GeneNetwork's format: the corrected copy where GeneNetwork, our calls and GATK agree (3,824 of 4,927,104 cells differ from GeneNetwork's file); `fixed/final_cells.tsv.gz`: every cell where they did not agree, its values and the rule that decided; `calls/final/`: the final calls of the 152 strains, which agree with it at every marker.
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
