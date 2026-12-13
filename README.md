# bxd-pangenome-inference

Genotypes of the BXD mouse strains read from short DNA reads with a pangenome of the two parents, C57BL/6J (B) and DBA/2J (D), and the GeneNetwork genotypes corrected with that DNA and with gene expression.

## The page

Open `page/bxd-typer.html` in a browser: every sequenced strain along the genome, the corrections to GeneNetwork and the evidence behind them. It is one file and works offline.

## The products

All come from the final calls (`calls/final/`), and each contains the one before it. Values: B, D, H (both), U (no call).

1. `fixed/BXD_current_rev050423.final-20261202.txt.gz`: GeneNetwork's genotype file, corrected, in its own layout. `fixed/BXD_current_rev050423.final-20261204.txt.gz`: the same, plus the 8 sequenced strains GeneNetwork has no column for (BXD24_Cep290, BXD221-227) at the end; BXD221-227 are not yet inbred and carry many H. These files are the 2026-12-04 version: an update is expected after we genotype every strain from its reads on the new pangenome graph (mm10, the C57BL/6J T2T of Keane, our DBA/2J).
2. `matrices/bxd152.graph.chr*.tsv.gz` (matrix 2): every site where the parents differ in graph 3, on mm10, with the genotype of every strain; its rows with a marker name equal the corrected GeneNetwork file.
3. Graph 3, on ISAAC (`/lustre/isaac24/proj/UTHSC0007/guarracino/t2t-mouse/vg-haplotypes/pangeno/graph3/final/`): the graph of mm10, mhaESC and DBA/2J with every strain and parent as a path, in GFA.

## Layout

- `calls/`: genotype segments per strain, one directory per method; `calls/final/` the final calls.
- `fixed/`: the corrected GeneNetwork files and every correction (`gn_genotype_fixes.tsv`, `final_cells.tsv.gz`, `expr_fixes.fixed-20261020.tsv`, `gn_marker_positions.tsv`), the GN markers on GRCm39 (`gn_markers_grcm39.tsv.gz`, with the checks of the marker base: `gn_markers_grcm39.asm_base.tsv`, `gn_markers_grcm39.base_reads.tsv`, `gn_markers_grcm39.dba_base_bxd.tsv`) and the founder SNPs near the two hand-placed GN gap markers (`gap_snps.chr2.tsv`, `gap_snps.chr14.tsv`).
- `matrices/`: matrix 2.
- `cis_eqtl/`: the gene expression checks.
- `inputs/genenetwork/`: GeneNetwork's genotype file as downloaded and the breeding epochs.
- `page/`: the page, the corrections sent to GeneNetwork on 2026-10-21, and `inversion_markers.chr3_chr6.tsv.gz` (sent 2026-12-11): the matrix 2 rows over the DBA/2J inversions on chr3 (28,849,036-31,719,001) and chr6 (132,799,312-132,987,566) and 5 Mb on each side, with a column region (left, inside, right).
- `cis_eqtl/inv/`: the chr3 and chr6 DBA/2J inversions (`inversions.tsv`), their genotype from the 10x barcodes at the breakpoints (`inv_bp_reads.tsv`), the D vs B expression test of every probe set within 5 Mb (`inv_expr.tsv.gz`), the GN probe sequences and the founder SNPs inside them, and the data of the page tab Inversions (`inv_page.json`).
- `scripts/`: every script; `pipeline.md`: every command in order, with the numbers each step printed.

## Rerun

`bash scripts/ab_check.sh <out_dir>` reruns the local part of the pipeline, from the calls to the page, and writes the md5 of every output. The cluster steps are in `pipeline.md`; their inputs are on ISAAC under `/lustre/isaac24/proj/UTHSC0007/guarracino/t2t-mouse/vg-haplotypes/`, readable by the UTHSC0007 project. It needs python3 (numpy, pandas, numba), bgzip and google-chrome, and these files from ISAAC:

- `cis_eqtl/corr/multi_sweep.kmer_mc.votes.tsv.gz` and `multi_sweep.orig.kmer_mc.votes.tsv.gz`, as `cis_eqtl/corr/votes.tsv.gz` and `votes.orig.tsv.gz`;
- `cis_eqtl/data/api/` and `cis_eqtl/data/api_extra/`: GeneNetwork expression of 187 datasets;
- `annot/mm10.rmsk.txt.gz` and `annot/mm10.genomicSuperDups.txt.gz`.
