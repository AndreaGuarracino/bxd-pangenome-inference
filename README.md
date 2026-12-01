# bxd-typing

Genotypes of the BXD mouse strains from short reads, using a pangenome of C57BL/6J (B) and DBA/2J (D), and a check of the GeneNetwork genotypes with DNA and gene expression.

## The page

Download `delivery/bxd-typer.html` and open it in a browser (Chrome, Firefox, Safari). It is one self-contained file (about 30 MB) and works offline.

- **Genotypes**: every strain along the genome, for GeneNetwork and each of our methods.
- **Expression check**: where a strain's gene expression disagrees with its genotype, and whether each expression sample matches its strain label.
- **Open errors**: the places where our DNA and GeneNetwork still disagree, grouped by why each one stays.
- **Error detail**: the evidence for one of those places.
- **Corrections**: every correction we made, in time order.
- **Downloads** (Genotypes tab): our genotypes at the GeneNetwork markers in GeneNetwork's `.geno` format.

## The genotype file

`delivery/bxd-typer.html` → Downloads → `bxd-consensus.geno.txt`: our consensus genotype (B, D, H, U) for 150 strains at the 21,056 GeneNetwork markers. U where no method can tell the two parents apart, including the regions where C57BL/6J and DBA/2J are nearly identical (listed in `delivery/bxd-consensus.founder_identical.tsv`).

## Layout

- `calls/<method>/`: genotype segments per strain and method (`kmer_mc`, `kmer_pggb`, `kmer_mc_mhaesc`, `kmer_pggb_mhaesc`, `node_coverage`, `gatk`, `consensus`, `bcbxd`).
- `cis_eqtl/`: expression data checks.
- `fixed/`: our corrected copy of the GeneNetwork genotypes, the corrections, and results on them.
- `annot/`: mm10 annotation used by the page.
- `delivery/`: the page (`bxd-typer.html`) and the files it offers for download.
- `scripts/`: every script that makes the results.
