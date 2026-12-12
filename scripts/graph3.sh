#!/bin/bash
# Graph 3 and matrices 2 and 1 (user 2026-12-02/03: 1 in 2 in 3; a graph that reflects corrected GN, corrected GATK and the corrected genotypes
# of every strain and of the parents; the graph as GFA, the GBZ only for vg deconstruct): founder sequence fixed at the GATK founder SNPs
# (founder_fix.py; B paths follow mm10 where the population does not carry mhaESC's allele, all three parents kept), the founder graph cut into its connected components (odgi explode, one per chromosome, plus the unplaced contigs); per
# component, the strain and parent paths from the final calls (consensus_paths.py), then the normalization of the final graph (user 2026-12-03:
# odgi sort -p gYs, odgi unchop, gfaffix, odgi validate; the sequence of every path checked unchanged), GBZ, vg deconstruct on mm10 and matrix 2
# (matrix_graph.py, every GN marker cell checked against the final GN copy); the components joined in one GFA (odgi squeeze, paths checked
# again). The GN marker rows of matrix 2 are checked against the final GN file (no separate matrix 1, user 2026-12-04).
# Usage (ISAAC, from the repo copy): graph3.sh <founders.gfa> <founder.vcf.gz[,...]> <gatk sites_dir> <b6alt.bed> <names.txt> <final dir/prefix> <chry.tsv>
#   <final GN copy> <out_dir> <parallel components> <threads per component> [chroms]
set -euxo pipefail
GFA=$1; FV=$2; SD=$3; B6=$4; NM=$5; PRE=$6; CHRY=$7; GN=$8; OUT=$9; NP=${10}; TH=${11}; CH=${12:-}
export VG=/lustre/isaac24/proj/UTHSC0007/guarracino/tools/vg-1.76.1-SUBCHAIN-SCORE-SAMPLENAME/vg
export OB=/lustre/isaac24/proj/UTHSC0007/guarracino/condatools/pggb/0.7.4/bin
export PATH=/lustre/isaac24/proj/UTHSC0007/guarracino/condatools/htslib/1.21/bin:$PATH
export T=/lustre/isaac24/scratch/aguarra1/tmp/bxd-typer/graph3.$$ N=bxd$(grep -c . $NM) NM PRE CHRY GN OUT TH
mkdir -p $OUT/logs $OUT/vcf $T
if [ -n "$CH" ]; then CS=$(echo $CH | tr "," " "); else CS=$(echo chr{1..19} chrX chrY chrM); fi
\time -v python3 scripts/founder_fix.py $GFA $FV $SD $PRE $NM 100000 0.5 $B6 $T/founders_fix.gfa $OUT/bmm10.bed $OUT/founder_sites.tsv.gz ${CH:+chroms=$CH}
\time -v $OB/odgi build -g $T/founders_fix.gfa -o $T/f.og -t 16
( cd $T; \time -v $OB/odgi explode -i f.og -g -p cc -t 16 -P 2> explode.log )   # odgi 0.9.2 writes nothing, without an error, when the prefix is an absolute path
NC=$(tr '\r' '\n' < $T/explode.log | grep -oP '[0-9]+(?= connected component)'); W=$(ls $T | grep -c '^cc\.[0-9]*\.gfa$')
echo "connected components $NC, written $W"; [ "$W" = "$NC" ] || { echo "FATAL: odgi explode wrote $W of $NC components"; exit 1; }
rm $T/founders_fix.gfa $T/f.og
# component -> its chromosome (chr1-19, X, Y, M: one per component, each in one component) or "-" (unplaced contigs only)
for g in $T/cc.*.gfa; do
    c=$(awk -F'\t' '$1 == "P" {n = $2; sub(/\[.*/, "", n); if (n ~ /^mm10#[^#]*#chr([0-9]+|X|Y|M)$/) {sub(/^mm10#[^#]*#/, "", n); h[n]}} END {for (x in h) printf "%s%s", (k++ ? "," : ""), x}' $g)
    [[ $c != *,* ]] || { echo "FATAL: $g holds chromosomes $c"; exit 1; }
    echo -e "$(stat -c %s $g)\t$g\t${c:--}"
done | sort -k1,1nr > $T/comps.tsv
echo "components $(grep -c . $T/comps.tsv), with a chromosome $(awk '$3 != "-"' $T/comps.tsv | wc -l)"
for c in $CS; do [ $c = - ] || [ $(awk -v c=$c '$3 == c' $T/comps.tsv | wc -l) -eq 1 ] || { echo "FATAL: $c not in exactly one component"; exit 1; }; done   # '-' in [chroms]: the components of the unplaced contigs
if [ -n "$CH" ]; then awk -v cs=" $CS " 'index(cs, " " $3 " ")' $T/comps.tsv > $T/comps.sel; mv $T/comps.sel $T/comps.tsv; fi
comp() {   # one component: paths, normalization, checks; with a chromosome, GBZ, vg deconstruct, matrix 2
    set -euxo pipefail
    g=$1; c=$2; k=$(basename $g .gfa); W=$T/$k; mkdir -p $W; s=$g
    if [ $c != - ]; then
        \time -v python3 scripts/consensus_paths.py $PRE $CHRY $NM bmm10=$OUT/bmm10.bed parents=1 chroms=$c < $g > $W/s.gfa; s=$W/s.gfa
    fi
    \time -v $OB/odgi build -g $s -o $W/s.og -t $TH -O
    \time -v $OB/odgi sort -i $W/s.og -p gYs -o $W/so.og -t $TH -C $W; [ -s $W/so.og ] || { echo "FATAL: $k: odgi sort wrote nothing"; exit 1; }   # -C: own temp dir per component; odgi 0.9.2 names the path index temp files the same in every run, so two sorts in one directory clobber each other (crash of test 6727174; fixed in odgi master 11d7d160, #493, not released)
    \time -v $OB/odgi unchop -i $W/so.og -o $W/u.og -t $TH; [ -s $W/u.og ] || { echo "FATAL: $k: odgi unchop wrote nothing"; exit 1; }
    $OB/odgi view -i $W/u.og -g > $W/u.gfa
    \time -v $OB/gfaffix $W/u.gfa -o $W/n.gfa; [ -s $W/n.gfa ] || { echo "FATAL: $k: gfaffix wrote nothing"; exit 1; }
    $OB/odgi build -g $W/n.gfa -o $W/n.og -t $TH
    $OB/odgi validate -i $W/n.og -t $TH
    for x in s n; do $OB/odgi paths -i $W/$x.og -f | python3 -c '
import sys, hashlib
for h in sys.stdin.buffer:
    assert h[:1] == b">", "FATAL: fasta not one line per sequence"
    print(h.decode().strip(), hashlib.md5(sys.stdin.buffer.readline().strip().upper()).hexdigest())' | sort > $W/$x.md5; done
    cmp $W/s.md5 $W/n.md5 || { echo "FATAL: $k: the normalization changed a path sequence"; exit 1; }
    echo -e "$k\t$c\t$($OB/odgi stats -i $W/s.og -S | tail -n 1)\t$($OB/odgi stats -i $W/n.og -S | tail -n 1)" > $W/stats.tsv
    rm $W/so.og $W/u.og $W/u.gfa $W/s.og $W/s.md5 $g; [ $s = $g ] || rm $s
    [ $c != - ] || { rm $W/n.gfa; return; }
    \time -v $VG gbwt -G $W/n.gfa --path-regex '([^#]+)#([^#]+)#([^[]+)(\[([0-9]+)-[0-9]+\])?' --path-fields _SHC_F --set-reference mm10 --gbz-format -g $W/n.gbz
    rm $W/n.gfa
    # -a, then the records without an ancestor record (LV=0): a top-level snarl with a boundary off mm10 (a founder tip, e.g. a 6.1 Mb Keane-only node on chr14)
    # gets no record, and without -a its children vanish too (chr14 0-19 Mb, 2026-12-07); where the parent has a record, LV=0 gives the same records as without -a
    \time -v $VG deconstruct -P mm10 -a -t $TH $W/n.gbz | awk -F'\t' '/^#/ || $8 ~ /(^|;)LV=0(;|$)/' | bgzip -l 9 -@ 4 > $OUT/vcf/$N.final.$c.vcf.gz
    rm $W/n.gbz
    \time -v python3 scripts/matrix_graph.py $OUT/vcf/$N.final.$c.vcf.gz $GN - $PRE $CHRY $OUT/matrix chroms=$c sites=$OUT/founder_sites.tsv.gz truth=$GN
}
export -f comp
cut -f2,3 $T/comps.tsv | xargs -P $NP -L 1 bash -c 'comp "$0" "$1" 2> "$OUT/logs/$(basename "$0" .gfa).log"' || { grep -h FATAL $OUT/logs/*.log; echo "FATAL: a component failed (logs in $OUT/logs)"; exit 1; }   # comp outside a || list, so its set -e holds
# stats per component: name, chromosome, then odgi stats -S (length, nodes, edges, paths, steps) before and after the normalization
( echo -e "component\tchrom\tbp\tnodes\tedges\tpaths\tsteps\tbp_norm\tnodes_norm\tedges_norm\tpaths_norm\tsteps_norm"; cat $T/cc.*/stats.tsv | sort -k2,2V ) > $OUT/normalization.tsv
awk -F'\t' 'NR > 1 {for (i = 3; i <= 12; i++) s[i] += $i} END {printf "total: bp %d -> %d, nodes %d -> %d, edges %d -> %d, paths %d\n", s[3], s[8], s[4], s[9], s[5], s[10], s[6]}' $OUT/normalization.tsv
# one GFA: the components joined (chromosomes first), every path sequence checked against the components
{ for c in $(echo $CS - | tr ' ' '\n' | awk '!s[$0]++'); do awk -v c=$c '$3 == c {print $2}' $T/comps.tsv; done; } | sed "s|^$T/\(cc\.[0-9]*\)\.gfa$|$T/\1/n.og|" > $T/og.txt
\time -v $OB/odgi squeeze -f $T/og.txt -o $T/g.og -t 16
$OB/odgi validate -i $T/g.og -t 16
$OB/odgi paths -i $T/g.og -f | python3 -c '
import sys, hashlib
for h in sys.stdin.buffer:
    assert h[:1] == b">", "FATAL: fasta not one line per sequence"
    print(h.decode().strip(), hashlib.md5(sys.stdin.buffer.readline().strip().upper()).hexdigest())' | sort > $OUT/paths.md5
sort $T/cc.*/n.md5 | cmp - $OUT/paths.md5 || { echo "FATAL: odgi squeeze changed a path"; exit 1; }
echo "paths in the joined graph, sequence unchanged: $(grep -c . $OUT/paths.md5)"
$OB/odgi view -i $T/g.og -g | bgzip -l 9 -@ 16 > $OUT/$N.final.gfa.gz
rm -r $T
