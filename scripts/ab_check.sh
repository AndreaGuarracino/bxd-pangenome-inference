#!/usr/bin/env bash
# A/B harness: rerun the current local pipeline into one directory, then md5 of every output.
# Usage: ab_check.sh <out_dir>; compare two runs with: diff <(cut -d' ' -f1,3- A/md5.txt) <(cut -d' ' -f1,3- B/md5.txt)
set -euxo pipefail
R=/home/guarracino/git/bxd-typer
O=$(realpath -m "$1"); mkdir -p "$O"/{consensus_pre,consensus,cis,page}
GENO=/home/guarracino/git/panQTL_paper/3_smoothing/BXD_current_rev050423.txt
T=fixed/BXD_current_rev050423.fixed-20261020.txt.gz   # relative, as in code.md: the path ends up in outputs
cd $R
date '+%F %T start'
python3 scripts/consensus.py $O/consensus_pre consensus "kmer_mc=calls/kmer_mc/kmer_mc:kmer_mc" "kmer_mc_mhaesc=calls/kmer_mc_mhaesc/kmer_mc_mhaesc:kmer_mc_mhaesc" "kmer_pggb_mhaesc=calls/kmer_pggb_mhaesc/kmer_pggb_mhaesc:kmer_pggb_mhaesc" "kmer_pggb=calls/kmer_pggb/kmer_pggb:kmer_pggb" "node_coverage=calls/node_coverage/node_coverage:node_coverage" island=500000 confirm=calls/gatk/gatk:gatk gn=$GENO gnskip=BXD194
python3 scripts/gatk_bp.py $O/consensus_pre calls/gatk_sites $O/consensus 500000 1 100000 0.2
python3 scripts/per_strain.py $T calls/bcbxd/windows.tsv.gz $O/per_strain.tsv $O/per_strain_summary.tsv "kmer_mc=calls/kmer_mc/kmer_mc:kmer_mc" "kmer_pggb=calls/kmer_pggb/kmer_pggb:kmer_pggb" "node_coverage=calls/node_coverage/node_coverage:node_coverage" "consensus=calls/consensus/consensus:consensus" "gatk=calls/gatk/gatk:gatk"
python3 scripts/genome_annot.py annot/mm10.gap.txt.gz annot/mm10.genomicSuperDups.txt.gz cis_eqtl/data/refGene.txt.gz annot/mm10.gc1mb.tsv calls/gatk_sites $O/mm10.annot.json
python3 scripts/region_annot.py cis_eqtl/data/refGene.txt.gz annot/mm10.annot.json annot/mm10.rmsk.txt.gz $O/region
cd $R/cis_eqtl
A=('kmer_mc=../calls/kmer_mc:kmer_mc:kmer_mc' 'kmer_pggb=../calls/kmer_pggb:kmer_pggb:kmer_pggb' 'node_coverage=../calls/node_coverage:node_coverage:node_coverage' 'consensus=../calls/consensus:consensus:consensus')
python3 scripts/roles_loci.py corr/votes.tsv.gz GN1051 1 15,3 10,1 30,3 1 ../$T $O/cis/roles.loci.fixed.tsv "${A[@]}" '@gatk=../calls/gatk:gatk:gatk' '@bcbxd=../calls/bcbxd:bcbxd:bcbxd'
python3 scripts/gatk_check.py $O/cis/roles.loci.fixed.tsv - "gatk=../calls/gatk:gatk:gatk" "bcbxd=../calls/bcbxd:bcbxd:bcbxd" > $O/cis/gatk_check.fixed.log
python3 scripts/roles_loci.py corr/votes.orig.tsv.gz GN1051 1 15,3 10,1 30,3 1 $GENO $O/cis/roles.loci.orig.tsv "${A[@]}" '@gatk=../calls/gatk:gatk:gatk' '@bcbxd=../calls/bcbxd:bcbxd:bcbxd'
python3 scripts/gatk_check.py $O/cis/roles.loci.orig.tsv - "gatk=../calls/gatk:gatk:gatk" "bcbxd=../calls/bcbxd:bcbxd:bcbxd" > $O/cis/gatk_check.orig.log
python3 scripts/roles_loci.py corr/votes.tsv.gz GN1051 1 15,3 15,3 15,3 2 ../$T $O/cis/multi_t15.loci.fixed.tsv '@gatk=../calls/gatk:gatk:gatk' 2> $O/cis/multi_t15.fixed.log
zcat ../$T > $O/cis/truth.txt
python3 scripts/expr_identify.py $O/cis/truth.txt $O/cis/multi_t15.loci.fixed.tsv corr/votes.tsv.gz $O/cis/expr_identify.tsv $O/cis/expr_identify.json && bgzip -f -l 9 $O/cis/expr_identify.json
python3 scripts/roles_loci.py corr/votes.orig.tsv.gz GN1051 1 15,3 15,3 15,3 2 $GENO $O/cis/multi_t15.loci.orig.tsv '@gatk=../calls/gatk:gatk:gatk' 2> $O/cis/multi_t15.orig.log
python3 scripts/expr_identify.py $GENO $O/cis/multi_t15.loci.orig.tsv corr/votes.orig.tsv.gz $O/cis/expr_identify.orig.tsv $O/cis/expr_identify.orig.json && bgzip -f -l 9 $O/cis/expr_identify.orig.json
python3 scripts/gn_info.py data/gn_catalog/info $O/cis/multi_t15.loci.orig.tsv $O/cis/gn_dataset_info.orig.tsv main=data/api/summary.tsv extra=data/api_extra/summary.tsv
python3 scripts/case_loci.py $O/cis/expr_identify.orig.json.gz corr/votes.orig.tsv.gz $O/cis/gn_dataset_info.orig.tsv data/api data/api_extra $O/cis/case_loci.orig.json
python3 scripts/manhattan.py corr/votes.orig.tsv.gz $O/cis/roles.loci.orig.tsv $O/cis/manhattan.orig.json
cd $R
# the genotype fixes, chosen again from the runs on the GN copy before any fix
python3 scripts/fix_truth.py $GENO $O/truth0.txt fixed-20261020 BXD194 && bgzip -f -l 9 $O/truth0.txt
EXPECT_CONSENSUS=3203 python3 scripts/gn_small_errors.py $O/truth0.txt.gz $O/cis/roles.loci.fixed.tsv cis_eqtl/corr/votes.tsv.gz cis_eqtl/data/refGene.txt.gz $O/gn_small_errors.nofix.tsv snp=calls/gatk_sites/gn_markers_snp.tsv.gz asm=fixed/gn_markers_asm.tsv.gz "gatk=calls/gatk/gatk:gatk" "consensus=calls/consensus/consensus:consensus" "kmer_mc=calls/kmer_mc/kmer_mc:kmer_mc" "kmer_pggb=calls/kmer_pggb/kmer_pggb:kmer_pggb" "bcbxd=calls/bcbxd/bcbxd:bcbxd"
python3 scripts/gn_fixes.py $O/truth0.txt.gz $O/gn_small_errors.nofix.tsv cis_eqtl/corr/votes.tsv.gz 2026-11-23 $O/gn_genotype_fixes.tsv $O/gn_doubtful_regions.tsv snp=calls/gatk_sites/gn_markers_snp.tsv.gz asm=fixed/gn_markers_asm.tsv.gz reviewed=BXD55:4:109874495,BXD73:14:52257299,BXD73a:13:63391552,BXD85:13:63391552,BXD15:1:43176280,BXD38:6:10783841,BXD77:18:85520123,BXD100:14:119984934
cmp $O/gn_genotype_fixes.tsv fixed/gn_genotype_fixes.tsv && cmp $O/gn_doubtful_regions.tsv fixed/gn_doubtful_regions.tsv
rm -f $O/truth0.txt.gz
EXPECT_CONSENSUS=2394 python3 scripts/gn_small_errors.py $T $O/cis/roles.loci.fixed.tsv cis_eqtl/corr/votes.tsv.gz cis_eqtl/data/refGene.txt.gz $O/gn_small_errors.tsv snp=calls/gatk_sites/gn_markers_snp.tsv.gz asm=fixed/gn_markers_asm.tsv.gz "gatk=calls/gatk/gatk:gatk" "consensus=calls/consensus/consensus:consensus" "kmer_mc=calls/kmer_mc/kmer_mc:kmer_mc" "kmer_pggb=calls/kmer_pggb/kmer_pggb:kmer_pggb" "bcbxd=calls/bcbxd/bcbxd:bcbxd"
python3 scripts/call_bias.py $T calls/bcbxd/windows.tsv.gz $O/call_bias "kmer_mc=calls/kmer_mc/kmer_mc:kmer_mc" "kmer_pggb=calls/kmer_pggb/kmer_pggb:kmer_pggb" "node_coverage=calls/node_coverage/node_coverage:node_coverage" "consensus=calls/consensus/consensus:consensus" "gatk=calls/gatk/gatk:gatk" "@gatk=calls/gatk/gatk:gatk"
python3 scripts/gn_errors_perm.py $T $O/gn_small_errors.tsv annot/mm10.annot.json annot/region "gatk=calls/gatk/gatk:gatk" "consensus=calls/consensus/consensus:consensus" 200 1 $O/gn_errors_perm200.tsv snp=calls/gatk_sites/gn_markers_snp.tsv.gz
python3 scripts/gene_family_test.py $T cis_eqtl/data/refGene.txt.gz annot/mm10.annot.json $O/gn_small_errors.tsv fixed/gn_genotype_fixes.tsv fixed/gn_doubtful_regions.tsv $O/gene_family_test.tsv
python3 scripts/anomalies.py $GENO calls/consensus:consensus:consensus 0.995 0.01 $O/anomalies.json
# the methods table comes from the page; the GN errors tab data need it; then the page again with them
mkdir -p $O/page1 && python3 scripts/mosaic.py $T /home/guarracino/git/panQTL_paper/3_smoothing/epochs_full.txt scripts/mosaic.html $O/page1/bxdtyper-v1-mosaic.html "k-mer, MC graph, B = mhaESC|kmer_mc_mhaesc|kmer_mc_mhaesc|calls/kmer_mc_mhaesc" "k-mer, PGGB graph, B = mhaESC|kmer_pggb_mhaesc|kmer_pggb_mhaesc|calls/kmer_pggb_mhaesc" "k-mer, MC graph|kmer_mc|kmer_mc|calls/kmer_mc" "k-mer, PGGB graph|kmer_pggb|kmer_pggb|calls/kmer_pggb" "node coverage|node_coverage|node_coverage|calls/node_coverage" "GATK alignment|gatk|gatk|calls/gatk" "consensus|consensus|consensus|calls/consensus" cis=cis_eqtl/spleen/explore.json anom=$O/anomalies.json lab=$O/cis/expr_identify.orig.json.gz ds=$O/cis/gn_dataset_info.orig.tsv loci=$O/cis/case_loci.orig.json mh=$O/cis/manhattan.orig.json rule=$O/cis/roles.loci.orig.tsv.rule.json "ids=RNA-seq reads (ENA)|cis_eqtl/corr/rna_identify.tsv|cis_eqtl/corr/rna_runs.tsv|calls/rna_ena/rna_windows.tsv.gz" "ids=BC-BXD DNA|cis_eqtl/corr/bcbxd_identify.tsv|cis_eqtl/corr/bcbxd_runs.tsv|calls/bcbxd/windows_all.tsv.gz" "ids=GATK DNA|cis_eqtl/corr/gatk_bam_identify.tsv|cis_eqtl/corr/gatk_runs_bam.tsv|calls/gatk:gatk:gatk" "dna=BC-BXD|calls/bcbxd/windows.tsv.gz" chry=fixed/chry.json nogn=BXD221,BXD222,BXD223,BXD224,BXD225,BXD226,BXD227 annot=annot/mm10.annot.json ranno=annot/region
python3 scripts/methods_table.py $O/page1/bxdtyper-v1-mosaic.html $O/methods.tsv
python3 scripts/gn_errors_page.py delivery/gn-corrections-20261021.md fixed/expr_fixes.fixed-20261020.tsv fixed/gn_genotype_fixes.tsv fixed/gn_doubtful_regions.tsv $T calls/bcbxd/windows.tsv.gz calls/consensus $O/methods.tsv $O/cis/gatk_check.orig.log $O/cis/gatk_check.fixed.log $O/gn_small_errors.tsv cis_eqtl/corr/votes.tsv.gz cis_eqtl/data/api $O/cis/expr_identify.tsv $O/cis/expr_identify.json.gz $O/call_bias.summary.tsv fixed/gn_errors_perm.fixed-20261020.tsv $O/gene_family_test.tsv fixed/asm_check.tsv calls/gatk_sites/gn_markers_snp.tsv.gz /home/guarracino/git/panQTL_paper/3_smoothing/epochs_full.txt annot/region fixed/gn_markers_asm.tsv.gz fixed/bam_align_date.tsv $O/gn-errors.json && bgzip -f -l 9 $O/gn-errors.json
python3 scripts/mosaic.py $T /home/guarracino/git/panQTL_paper/3_smoothing/epochs_full.txt scripts/mosaic.html $O/page/bxdtyper-v1-mosaic.html "k-mer, MC graph, B = mhaESC|kmer_mc_mhaesc|kmer_mc_mhaesc|calls/kmer_mc_mhaesc" "k-mer, PGGB graph, B = mhaESC|kmer_pggb_mhaesc|kmer_pggb_mhaesc|calls/kmer_pggb_mhaesc" "k-mer, MC graph|kmer_mc|kmer_mc|calls/kmer_mc" "k-mer, PGGB graph|kmer_pggb|kmer_pggb|calls/kmer_pggb" "node coverage|node_coverage|node_coverage|calls/node_coverage" "GATK alignment|gatk|gatk|calls/gatk" "consensus|consensus|consensus|calls/consensus" cis=cis_eqtl/spleen/explore.json anom=$O/anomalies.json lab=$O/cis/expr_identify.orig.json.gz ds=$O/cis/gn_dataset_info.orig.tsv loci=$O/cis/case_loci.orig.json mh=$O/cis/manhattan.orig.json rule=$O/cis/roles.loci.orig.tsv.rule.json "ids=RNA-seq reads (ENA)|cis_eqtl/corr/rna_identify.tsv|cis_eqtl/corr/rna_runs.tsv|calls/rna_ena/rna_windows.tsv.gz" "ids=BC-BXD DNA|cis_eqtl/corr/bcbxd_identify.tsv|cis_eqtl/corr/bcbxd_runs.tsv|calls/bcbxd/windows_all.tsv.gz" "ids=GATK DNA|cis_eqtl/corr/gatk_bam_identify.tsv|cis_eqtl/corr/gatk_runs_bam.tsv|calls/gatk:gatk:gatk" "dna=BC-BXD|calls/bcbxd/windows.tsv.gz" chry=fixed/chry.json nogn=BXD221,BXD222,BXD223,BXD224,BXD225,BXD226,BXD227 gnerr=$O/gn-errors.json.gz annot=annot/mm10.annot.json ranno=annot/region
rm -rf $O/page1
rm -f $O/cis/truth.txt
cd $O && find . -type f ! -name md5.txt -print0 | sort -z | xargs -0 md5sum > md5.txt
wc -l $O/md5.txt
date '+%F %T end'
