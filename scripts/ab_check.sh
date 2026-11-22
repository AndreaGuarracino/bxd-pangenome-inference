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
python3 scripts/consensus.py $O/consensus consensus "MC mm10=calls/mc_mm10/mcdef:n10_b3_s16_r0.25" "MC=calls/kmer_mhaesc/mcdef:hmm_scaled_neff20_bl" "PGGB=calls/kmer_mhaesc/pggbcut:hmm_scaled_neff20_bl" "PGGB mm10=calls/pggb_mm10/pggbcut:n10_b3_s8_r0.5" "node coverage=calls/nodecov/nodecov:e0.1_r1e-6_mb1000000"
python3 scripts/per_strain.py $T calls/bcbxd/rna_windows.tsv.gz $O/per_strain.tsv $O/per_strain_summary.tsv "MC mm10=calls/mc_mm10/mcdef:n10_b3_s16_r0.25" "PGGB mm10=calls/pggb_mm10/pggbcut:n10_b3_s8_r0.5" "node coverage=calls/nodecov/nodecov:e0.1_r1e-6_mb1000000" "consensus fill2=calls/consensus/consensus:consensus" "GATK=calls/gatk/gatk:gatk_w100k"
python3 scripts/genome_annot.py annot/mm10.gap.txt.gz annot/mm10.genomicSuperDups.txt.gz cis_eqtl/data/refGene.txt.gz annot/mm10.gc1mb.tsv $O/mm10.annot.json
python3 scripts/region_annot.py cis_eqtl/data/refGene.txt.gz annot/mm10.annot.json annot/mm10.rmsk.txt.gz $O/region
cd $R/cis_eqtl
A=('k-mer MC mm10=../calls/mc_mm10:mcdef:n10_b3_s16_r0.25' 'k-mer PGGB mm10=../calls/pggb_mm10:pggbcut:n10_b3_s8_r0.5' 'node coverage=../calls/nodecov:nodecov:e0.1_r1e-6_mb1000000' 'consensus fill2=../calls/consensus:consensus:consensus')
python3 scripts/roles_loci.py corr/multi_sweep.votes.fixed-20261020.tsv.gz GN1051 1 15,3 10,1 30,3 1 ../$T $O/cis/roles.loci.fixed.tsv "${A[@]}" '@GATK=../calls/gatk:gatk:gatk_w100k' '@BC-BXD=../calls/bcbxd:rna:rna_w1000k'
python3 scripts/gatk_check.py $O/cis/roles.loci.fixed.tsv corr/v2dna_mcdef.log.tsv "GATK=../calls/gatk:gatk:gatk_w100k" "BC-BXD=../calls/bcbxd:rna:rna_w1000k" > $O/cis/gatk_check.fixed.log
python3 scripts/roles_loci.py corr/multi_sweep.votes.fixed-20261020.tsv.gz GN1051 1 15,3 15,3 15,3 2 ../$T $O/cis/multi_t15.loci.fixed.tsv '@GATK=../calls/gatk:gatk:gatk_w100k'
zcat ../$T > $O/cis/truth.txt
python3 scripts/expr_identify.py $O/cis/truth.txt $O/cis/multi_t15.loci.fixed.tsv $O/cis/expr_identify.tsv $O/cis/expr_identify.json
cd $R
EXPECT_FILL2=5163 python3 scripts/gn_small_errors.py $T cis_eqtl/corr/roles.loci.fixed-20261020.tsv.gz cis_eqtl/corr/multi_sweep.votes.fixed-20261020.tsv.gz cis_eqtl/data/refGene.txt.gz $O/gn_small_errors.tsv "GATK=calls/gatk/gatk:gatk_w100k" "fill2=calls/consensus/consensus:consensus" "MCmm10=calls/mc_mm10/mcdef:n10_b3_s16_r0.25" "PGGBmm10=calls/pggb_mm10/pggbcut:n10_b3_s8_r0.5"
python3 scripts/call_bias.py $T calls/bcbxd/rna_windows.tsv.gz $O/call_bias "MC mm10=calls/mc_mm10/mcdef:n10_b3_s16_r0.25" "PGGB mm10=calls/pggb_mm10/pggbcut:n10_b3_s8_r0.5" "node coverage=calls/nodecov/nodecov:e0.1_r1e-6_mb1000000" "consensus fill2=calls/consensus/consensus:consensus" "GATK (method)=calls/gatk/gatk:gatk_w100k" "@GATK=calls/gatk/gatk:gatk_w100k"
python3 scripts/gn_errors_perm.py $T fixed/gn_small_errors.fixed-20261020.tsv annot/mm10.annot.json annot/region "gatk=calls/gatk/gatk:gatk_w100k" "fill2=calls/consensus/consensus:consensus" 200 1 $O/gn_errors_perm200.tsv
python3 scripts/gn_errors_page.py delivery/gn-corrections-20261021.md fixed/expr_fixes.fixed-20261020.tsv $T calls/bcbxd/rna_windows.tsv.gz calls/kmer_mhaesc fixed/methods.main.tsv cis_eqtl/corr/gatk_check.orig.log cis_eqtl/corr/gatk_check.fixed-20261020.log fixed/gn_small_errors.fixed-20261020.tsv cis_eqtl/corr/multi_sweep.votes.fixed-20261020.tsv.gz cis_eqtl/data/api cis_eqtl/corr/expr_identify.fixed-20261020.tsv cis_eqtl/corr/expr_identify.fixed-20261020.json.gz fixed/call_bias.fixed-20261020.summary.tsv fixed/gn_errors_perm.fixed-20261020.tsv $O/gn-errors.json
python3 scripts/anomalies.py $GENO calls/consensus:consensus:consensus 0.995 0.01 $O/anomalies.json
python3 scripts/mosaic.py $T /home/guarracino/git/panQTL_paper/3_smoothing/epochs_full.txt scripts/mosaic.html $O/page/bxdtyper-v1-mosaic.html "k-mer, MC|mcdef|hmm_scaled_neff20_bl|calls/kmer_mhaesc" "k-mer, PGGB|pggbcut|hmm_scaled_neff20_bl|calls/kmer_mhaesc" "k-mer MC mm10|mcdef|n10_b3_s16_r0.25|calls/mc_mm10" "k-mer PGGB mm10|pggbcut|n10_b3_s8_r0.5|calls/pggb_mm10" "node coverage, tuned|nodecov|e0.1_r1e-6_mb1000000|calls/nodecov" "GATK, alignment|gatk|gatk_w100k|calls/gatk" "consensus, MC mm10 + 2 agreeing|consensus|consensus|calls/consensus" cis=cis_eqtl/explore_spl.json anom=delivery/anomalies.json lab=cis_eqtl/corr/expr_identify.json.gz ds=cis_eqtl/corr/gn_dataset_info.tsv loci=cis_eqtl/corr/case_loci.json.gz mh=cis_eqtl/corr/manhattan.json.gz rule=cis_eqtl/corr/roles.rule.json "ids=RNA-seq reads (ENA)|cis_eqtl/corr/rna_identify.tsv|cis_eqtl/corr/rna_runs.tsv|calls/rna_ena/rna_windows.tsv.gz" "ids=BC-BXD DNA|cis_eqtl/corr/bcbxd_identify.tsv|cis_eqtl/corr/bcbxd_runs.tsv|calls/bcbxd/rna_windows_all.tsv.gz" "ids=GATK DNA|cis_eqtl/corr/gatk_bam_identify.tsv|cis_eqtl/corr/gatk_runs_bam.tsv|calls/gatk:gatk:gatk_w100k" "dna=BC-BXD|calls/bcbxd/rna_windows.tsv.gz" gnerr=delivery/gn-errors.json.gz annot=annot/mm10.annot.json ranno=annot/region
rm -f $O/cis/truth.txt
cd $O && find . -type f ! -name md5.txt -print0 | sort -z | xargs -0 md5sum > md5.txt
wc -l $O/md5.txt
date '+%F %T end'
