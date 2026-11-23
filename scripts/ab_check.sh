#!/usr/bin/env bash
# A/B harness: rerun the current local pipeline into one directory, then md5 of every output.
# Usage: ab_check.sh <out_dir>; compare two runs with: diff <(cut -d' ' -f1,3- A/md5.txt) <(cut -d' ' -f1,3- B/md5.txt)
set -euxo pipefail
R=/home/guarracino/git/bxd-typer
O=$(realpath -m "$1"); mkdir -p "$O"/{consensus,cis,page}
GENO=/home/guarracino/git/panQTL_paper/3_smoothing/BXD_current_rev050423.txt
T=fixed/BXD_current_rev050423.fixed-20261020.txt.gz   # relative, as in code.md: the path ends up in outputs
cd $R
date '+%F %T start'
python3 scripts/consensus.py $O/consensus consensus "kmer_mc=calls/kmer_mc/kmer_mc:kmer_mc" "kmer_mc_mhaesc=calls/kmer_mc_mhaesc/kmer_mc_mhaesc:kmer_mc_mhaesc" "kmer_pggb_mhaesc=calls/kmer_pggb_mhaesc/kmer_pggb_mhaesc:kmer_pggb_mhaesc" "kmer_pggb=calls/kmer_pggb/kmer_pggb:kmer_pggb" "node_coverage=calls/node_coverage/node_coverage:node_coverage"
python3 scripts/per_strain.py $T calls/bcbxd/windows.tsv.gz $O/per_strain.tsv $O/per_strain_summary.tsv "kmer_mc=calls/kmer_mc/kmer_mc:kmer_mc" "kmer_pggb=calls/kmer_pggb/kmer_pggb:kmer_pggb" "node_coverage=calls/node_coverage/node_coverage:node_coverage" "consensus=calls/consensus/consensus:consensus" "gatk=calls/gatk/gatk:gatk"
python3 scripts/genome_annot.py annot/mm10.gap.txt.gz annot/mm10.genomicSuperDups.txt.gz cis_eqtl/data/refGene.txt.gz annot/mm10.gc1mb.tsv $O/mm10.annot.json
python3 scripts/region_annot.py cis_eqtl/data/refGene.txt.gz annot/mm10.annot.json annot/mm10.rmsk.txt.gz $O/region
cd $R/cis_eqtl
A=('kmer_mc=../calls/kmer_mc:kmer_mc:kmer_mc' 'kmer_pggb=../calls/kmer_pggb:kmer_pggb:kmer_pggb' 'node_coverage=../calls/node_coverage:node_coverage:node_coverage' 'consensus=../calls/consensus:consensus:consensus')
python3 scripts/roles_loci.py corr/votes.tsv.gz GN1051 1 15,3 10,1 30,3 1 ../$T $O/cis/roles.loci.fixed.tsv "${A[@]}" '@gatk=../calls/gatk:gatk:gatk' '@bcbxd=../calls/bcbxd:bcbxd:bcbxd'
python3 scripts/gatk_check.py $O/cis/roles.loci.fixed.tsv - "gatk=../calls/gatk:gatk:gatk" "bcbxd=../calls/bcbxd:bcbxd:bcbxd" > $O/cis/gatk_check.fixed.log
python3 scripts/roles_loci.py corr/votes.orig.tsv.gz GN1051 1 15,3 10,1 30,3 1 $GENO $O/cis/roles.loci.orig.tsv "${A[@]}" '@gatk=../calls/gatk:gatk:gatk' '@bcbxd=../calls/bcbxd:bcbxd:bcbxd'
python3 scripts/gatk_check.py $O/cis/roles.loci.orig.tsv - "gatk=../calls/gatk:gatk:gatk" "bcbxd=../calls/bcbxd:bcbxd:bcbxd" > $O/cis/gatk_check.orig.log
python3 scripts/roles_loci.py corr/votes.tsv.gz GN1051 1 15,3 15,3 15,3 2 ../$T $O/cis/multi_t15.loci.fixed.tsv '@gatk=../calls/gatk:gatk:gatk'
zcat ../$T > $O/cis/truth.txt
python3 scripts/expr_identify.py $O/cis/truth.txt $O/cis/multi_t15.loci.fixed.tsv $O/cis/expr_identify.tsv $O/cis/expr_identify.json
cd $R
EXPECT_CONSENSUS=5163 python3 scripts/gn_small_errors.py $T cis_eqtl/corr/roles.loci.fixed-20261020.tsv.gz cis_eqtl/corr/votes.tsv.gz cis_eqtl/data/refGene.txt.gz $O/gn_small_errors.tsv "gatk=calls/gatk/gatk:gatk" "consensus=calls/consensus/consensus:consensus" "kmer_mc=calls/kmer_mc/kmer_mc:kmer_mc" "kmer_pggb=calls/kmer_pggb/kmer_pggb:kmer_pggb"
python3 scripts/call_bias.py $T calls/bcbxd/windows.tsv.gz $O/call_bias "kmer_mc=calls/kmer_mc/kmer_mc:kmer_mc" "kmer_pggb=calls/kmer_pggb/kmer_pggb:kmer_pggb" "node_coverage=calls/node_coverage/node_coverage:node_coverage" "consensus=calls/consensus/consensus:consensus" "gatk=calls/gatk/gatk:gatk" "@gatk=calls/gatk/gatk:gatk"
python3 scripts/gn_errors_perm.py $T fixed/gn_small_errors.fixed-20261020.tsv annot/mm10.annot.json annot/region "gatk=calls/gatk/gatk:gatk" "consensus=calls/consensus/consensus:consensus" 200 1 $O/gn_errors_perm200.tsv
python3 scripts/anomalies.py $GENO calls/consensus:consensus:consensus 0.995 0.01 $O/anomalies.json
# the methods table comes from the page; the GN errors tab data need it; then the page again with them
mkdir -p $O/page1 && python3 scripts/mosaic.py $T /home/guarracino/git/panQTL_paper/3_smoothing/epochs_full.txt scripts/mosaic.html $O/page1/bxdtyper-v1-mosaic.html "k-mer, MC graph, B = mhaESC|kmer_mc_mhaesc|kmer_mc_mhaesc|calls/kmer_mc_mhaesc" "k-mer, PGGB graph, B = mhaESC|kmer_pggb_mhaesc|kmer_pggb_mhaesc|calls/kmer_pggb_mhaesc" "k-mer, MC graph|kmer_mc|kmer_mc|calls/kmer_mc" "k-mer, PGGB graph|kmer_pggb|kmer_pggb|calls/kmer_pggb" "node coverage|node_coverage|node_coverage|calls/node_coverage" "GATK alignment|gatk|gatk|calls/gatk" "consensus|consensus|consensus|calls/consensus" cis=cis_eqtl/explore_spl.json anom=delivery/anomalies.json lab=cis_eqtl/corr/expr_identify.orig.json.gz ds=cis_eqtl/corr/gn_dataset_info.orig.tsv loci=cis_eqtl/corr/case_loci.orig.json.gz mh=cis_eqtl/corr/manhattan.orig.json.gz rule=cis_eqtl/corr/roles.loci.orig.tsv.rule.json "ids=RNA-seq reads (ENA)|cis_eqtl/corr/rna_identify.tsv|cis_eqtl/corr/rna_runs.tsv|calls/rna_ena/rna_windows.tsv.gz" "ids=BC-BXD DNA|cis_eqtl/corr/bcbxd_identify.tsv|cis_eqtl/corr/bcbxd_runs.tsv|calls/bcbxd/windows_all.tsv.gz" "ids=GATK DNA|cis_eqtl/corr/gatk_bam_identify.tsv|cis_eqtl/corr/gatk_runs_bam.tsv|calls/gatk:gatk:gatk" "dna=BC-BXD|calls/bcbxd/windows.tsv.gz" annot=annot/mm10.annot.json ranno=annot/region
python3 scripts/methods_table.py $O/page1/bxdtyper-v1-mosaic.html $O/methods.tsv
python3 scripts/gn_errors_page.py delivery/gn-corrections-20261021.md fixed/expr_fixes.fixed-20261020.tsv $T calls/bcbxd/windows.tsv.gz calls/kmer_mc_mhaesc $O/methods.tsv $O/cis/gatk_check.orig.log $O/cis/gatk_check.fixed.log $O/gn_small_errors.tsv cis_eqtl/corr/votes.tsv.gz cis_eqtl/data/api cis_eqtl/corr/expr_identify.fixed-20261020.tsv cis_eqtl/corr/expr_identify.fixed-20261020.json.gz $O/call_bias.summary.tsv fixed/gn_errors_perm.fixed-20261020.tsv $O/gn-errors.json && bgzip -f -l 9 $O/gn-errors.json
python3 scripts/mosaic.py $T /home/guarracino/git/panQTL_paper/3_smoothing/epochs_full.txt scripts/mosaic.html $O/page/bxdtyper-v1-mosaic.html "k-mer, MC graph, B = mhaESC|kmer_mc_mhaesc|kmer_mc_mhaesc|calls/kmer_mc_mhaesc" "k-mer, PGGB graph, B = mhaESC|kmer_pggb_mhaesc|kmer_pggb_mhaesc|calls/kmer_pggb_mhaesc" "k-mer, MC graph|kmer_mc|kmer_mc|calls/kmer_mc" "k-mer, PGGB graph|kmer_pggb|kmer_pggb|calls/kmer_pggb" "node coverage|node_coverage|node_coverage|calls/node_coverage" "GATK alignment|gatk|gatk|calls/gatk" "consensus|consensus|consensus|calls/consensus" cis=cis_eqtl/explore_spl.json anom=delivery/anomalies.json lab=cis_eqtl/corr/expr_identify.orig.json.gz ds=cis_eqtl/corr/gn_dataset_info.orig.tsv loci=cis_eqtl/corr/case_loci.orig.json.gz mh=cis_eqtl/corr/manhattan.orig.json.gz rule=cis_eqtl/corr/roles.loci.orig.tsv.rule.json "ids=RNA-seq reads (ENA)|cis_eqtl/corr/rna_identify.tsv|cis_eqtl/corr/rna_runs.tsv|calls/rna_ena/rna_windows.tsv.gz" "ids=BC-BXD DNA|cis_eqtl/corr/bcbxd_identify.tsv|cis_eqtl/corr/bcbxd_runs.tsv|calls/bcbxd/windows_all.tsv.gz" "ids=GATK DNA|cis_eqtl/corr/gatk_bam_identify.tsv|cis_eqtl/corr/gatk_runs_bam.tsv|calls/gatk:gatk:gatk" "dna=BC-BXD|calls/bcbxd/windows.tsv.gz" gnerr=$O/gn-errors.json.gz annot=annot/mm10.annot.json ranno=annot/region
rm -rf $O/page1
rm -f $O/cis/truth.txt
cd $O && find . -type f ! -name md5.txt -print0 | sort -z | xargs -0 md5sum > md5.txt
wc -l $O/md5.txt
date '+%F %T end'
