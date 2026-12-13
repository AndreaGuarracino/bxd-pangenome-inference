#!/bin/bash
# Inversion calls on forward contigs (user 2026-12-11): every contig of an assembly is turned to the reference's forward strand (reverse-complemented when most of its
# aligned bp are on the - strand in <W>/asm/<name>.paf), then aligned again to the reference with CIGAR by three aligners (user 2026-12-11: minimap2 --eqx asm20 and wfmash). On forward contigs any - alignment
# is an inversion candidate; inv_scan.py flank keeps those where the contig reaches >= 2 kb past both breakpoints (>= 1 kb at identity >= 99%).
# On a synthetic test (scratch invtest: 200 bp, 1 kb, 5 kb, 50 kb inversions) no aligner alone found all: asm20 found 1 kb and 50 kb, asm20 -z100,30 -s 40
# found 200 bp, 5 kb and 50 kb, wfmash -s 1k found 5 kb and 50 kb; the three together found all four.
# Reference: REF=mm10 (work dir fpos, asm/ PAFs from founder_pos.sh) or REF=mm39 = GRCm39 (work dir fpos/grcm39; user 2026-12-12: all assembly comparisons on GRCm39);
#   set in the environment of sbatch, no default.
# Usage: REF=mm39 sbatch --array=1-22 inv_orient.sh '' <step> (assembly i of fpos/assemblies.tsv; step asm (minimap2 asm5 PAF without CIGAR, for orient), orient, mm2, mm2small, wfm or bam (minimap2 -ax asm5 sorted BAM, whole assembly only): one step per job fits the 3 h short queue; optional K: the job aligns part k of K of the contigs,
#   array index = i * K + k - 1, the last part joins them; user 2026-12-11: coordinates from minimap2, Keane mm2 whole ran > 2 h 28 min); output fpos/fwd/<name>.fa.gz, <name>.orient.tsv, <name>.mm2.paf, <name>.mm2small.paf, <name>.wfm.paf
set -euxo pipefail
: ${REF:?FATAL: set REF=mm10 or REF=mm39}; F=/lustre/isaac24/scratch/aguarra1/tmp/bxd-typer/fpos
case $REF in mm10) X=$F ;; mm39) X=$F/grcm39 ;; *) echo "FATAL: REF $REF"; exit 1 ;; esac; mkdir -p $X/fwd $X/asm; cd $X
CT=/lustre/isaac24/proj/UTHSC0007/guarracino/condatools; MM=$CT/minimap2/2.30/bin/minimap2; WF=$CT/wfmash/0.13.1/bin/wfmash; A=/lustre/isaac24/proj/UTHSC0007/guarracino/t2t-mouse/assemblies; BG=$CT/htslib/1.21/bin/bgzip; ST=$CT/pggb/0.7.4/bin/samtools
T=${SLURM_CPUS_PER_TASK:-4}
STEP=$2; K=${3:-1}; I=${1:-$((SLURM_ARRAY_TASK_ID / K))}; k=$(( ${SLURM_ARRAY_TASK_ID:-0} % K + 1 )); read -r n p f < <(sed -n "${I}p" $F/assemblies.tsv); R=$A/$REF.fa.gz; [ -s $R.fai ] || { echo "FATAL: no $R.fai"; exit 1; }
date '+%F %T %Z start'; echo "assembly $n parent $p $f step $STEP reference $R work dir $X"
if [ "$STEP" = asm ]; then
  [ $REF = mm39 ] || { echo "FATAL: mm10 asm PAFs belong to founder_pos.sh"; exit 1; }
  $MM -x asm5 -t $T --secondary=no $R $f > asm/$n.paf.tmp; [ -s asm/$n.paf.tmp ] || { echo "FATAL: empty PAF"; exit 1; }; mv asm/$n.paf.tmp asm/$n.paf; echo "$n asm alignments $(wc -l < asm/$n.paf)"
elif [ "$STEP" = orient ]; then
  [ -s asm/$n.paf ] || { echo "FATAL: no asm/$n.paf, run step asm first"; exit 1; }
python3 - $f asm/$n.paf fwd/$n.orient.tsv <<'EOF' | $BG -l 9 -@ $T > fwd/$n.fa.gz
import sys, gzip, collections
fa, paf, ot = sys.argv[1:4]; bp = collections.defaultdict(collections.Counter)
for l in open(paf):
    t = l.split("\t"); bp[t[0]][t[4]] += int(t[9])            # matching bases per strand
rc = str.maketrans("ACGTNacgtn", "TGCANtgcan"); n = flipped = 0
def emit(name, seq):
    global n, flipped
    s = "".join(seq); c = bp.get(name, collections.Counter()); flip = c["-"] > c["+"]
    if flip: s = s.translate(rc)[::-1]; flipped += 1
    n += 1; o.write(f"{name}\t{len(s)}\t{c['+']}\t{c['-']}\t{'-' if flip else '+'}\n")
    for i in range(0, len(s), 80): sys.stdout.write(s[i:i + 80] + "\n")
with open(ot, "w") as o:
    o.write("contig\tlength\tmatches_plus\tmatches_minus\tturned\n"); name, seq = None, []
    for l in gzip.open(fa, "rt"):
        if l[0] == ">":
            if name: emit(name, seq)
            name, seq = l[1:].split()[0], []; sys.stdout.write(f">{name}\n")
        else: seq.append(l.strip())
    if name: emit(name, seq)
print(f"contigs {n}, turned to forward {flipped}", file=sys.stderr)
EOF
$ST faidx fwd/$n.fa.gz; echo "fwd $n: $(wc -l < fwd/$n.fa.gz.fai) contigs, $(awk '{s += $2} END {print s}' fwd/$n.fa.gz.fai) bp"
[ $(wc -l < fwd/$n.fa.gz.fai) -eq $(($(wc -l < fwd/$n.orient.tsv) - 1)) ] || { echo "FATAL: contig count changed"; exit 1; }
else
[ -s fwd/$n.fa.gz.fai ] || { echo "FATAL: no fwd/$n.fa.gz, run step orient first"; exit 1; }
Q=fwd/$n.fa.gz; O=fwd/$n.$STEP
if [ $K -gt 1 ]; then   # part k of K: contigs dealt longest first to the part with the fewest bp, so the parts have about equal bp
  Q=fwd/$n.$STEP.p$k.fa; O=fwd/$n.$STEP.p$k
  sort -k2,2nr fwd/$n.fa.gz.fai | awk -v K=$K -v k=$k '{m = 1; for (j = 2; j <= K; j++) if (b[j] < b[m]) m = j; b[m] += $2; if (m == k) print $1}' > $Q.list
  xargs $ST faidx fwd/$n.fa.gz < $Q.list > $Q; echo "part $k of $K: $(wc -l < $Q.list) contigs, $(grep -v '>' $Q | tr -d '\n' | wc -c) bp"
fi
case $STEP in
  mm2) $MM -c --eqx -x asm20 -t $T --secondary=no $R $Q > $O.tmp ;;   # index built here with the asm20 k-mer settings, not the asm5 mm10.mmi
  mm2small) $MM -c --eqx -x asm20 -z100,30 -s 40 -t $T --secondary=no $R $Q > $O.tmp ;;   # lower z-drop and peak score: small inversions
  wfm) $WF $R $Q -t $T -s 1k > $O.tmp ;;
  bam) $MM -ax asm5 --eqx --cs -t $T $R $Q | $ST sort -@ 4 -m 2G -T $O.sorttmp -o $O.bam.tmp; mv $O.bam.tmp $O.bam; $ST index $O.bam   # for SVIM-asm (user 2026-12-12: assembly SV tools)
       echo "$n bam: $($ST view -c -F 0x904 $O.bam) primary alignments, $($ST view -c -F 0x904 $O.bam chr3) on chr3"; [ $($ST view -c -F 0x904 $O.bam) -gt 0 ] || { echo "FATAL: empty BAM"; exit 1; }
       date '+%F %T %Z end'; exit 0 ;;
  *) echo "FATAL: unknown step $STEP"; exit 1 ;;
esac
echo "$n $STEP part $k/$K alignments $(wc -l < $O.tmp), on - strand $(awk '$5 == "-"' $O.tmp | wc -l), with CIGAR $(grep -c 'cg:Z:' $O.tmp)"
[ -s $O.tmp ] && [ $(grep -c 'cg:Z:' $O.tmp) -eq $(wc -l < $O.tmp) ] || { echo "FATAL: $STEP PAF empty or without CIGAR"; exit 1; }
mv $O.tmp $O.paf   # written under its final name only when complete and checked
if [ $K -gt 1 ]; then rm $Q $Q.list   # the last part to finish joins all K parts into fwd/$n.$STEP.paf
  exec 9> fwd/$n.$STEP.lock; flock 9
  if [ $(ls fwd/$n.$STEP.p*.paf | wc -l) -eq $K ] && [ ! -s fwd/$n.$STEP.paf ]; then
    q=$(cut -f1 fwd/$n.$STEP.p*.paf | sort -u | wc -l); cat $(seq -f "fwd/$n.$STEP.p%g.paf" 1 $K) > fwd/$n.$STEP.paf.tmp
    [ $(wc -l < fwd/$n.$STEP.paf.tmp) -eq $(cat fwd/$n.$STEP.p*.paf | wc -l) ] || { echo "FATAL: join lost lines"; exit 1; }
    mv fwd/$n.$STEP.paf.tmp fwd/$n.$STEP.paf; rm fwd/$n.$STEP.p*.paf; echo "joined $K parts: $(wc -l < fwd/$n.$STEP.paf) alignments, $q contigs aligned"
  fi
fi
fi
date '+%F %T %Z end'
