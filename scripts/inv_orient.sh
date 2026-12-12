#!/bin/bash
# Inversion calls on forward contigs (user 2026-12-11): every contig of an assembly is turned to mm10's forward strand (reverse-complemented when most of its
# aligned bp are on the - strand in fpos/asm/<name>.paf), then aligned again to mm10 with CIGAR by three aligners (user 2026-12-11: minimap2 --eqx asm20 and wfmash). On forward contigs any - alignment
# is an inversion candidate; inv_scan.py flank keeps those where the contig reaches one inversion length past both breakpoints.
# On a synthetic test (scratch invtest: 200 bp, 1 kb, 5 kb, 50 kb inversions) no aligner alone found all: asm20 found 1 kb and 50 kb, asm20 -z100,30 -s 40
# found 200 bp, 5 kb and 50 kb, wfmash -s 1k found 5 kb and 50 kb; the three together found all four.
# Usage: sbatch --array=1-22 inv_orient.sh '' <step> (assembly i of fpos/assemblies.tsv; step orient, mm2, mm2small or wfm: one step per job fits the 3 h short queue); output fpos/fwd/<name>.fa.gz, <name>.orient.tsv, <name>.mm2.paf, <name>.mm2small.paf, <name>.wfm.paf
set -euxo pipefail
X=/lustre/isaac24/scratch/aguarra1/tmp/bxd-typer/fpos; cd $X; mkdir -p fwd
CT=/lustre/isaac24/proj/UTHSC0007/guarracino/condatools; MM=$CT/minimap2/2.30/bin/minimap2; WF=$CT/wfmash/0.13.1/bin/wfmash; A=/lustre/isaac24/proj/UTHSC0007/guarracino/t2t-mouse/assemblies; BG=$CT/htslib/1.21/bin/bgzip; ST=$CT/pggb/0.7.4/bin/samtools
T=${SLURM_CPUS_PER_TASK:-4}
STEP=$2; read -r n p f < <(sed -n "${1:-$SLURM_ARRAY_TASK_ID}p" assemblies.tsv); [ -s asm/$n.paf ] || { echo "FATAL: no asm/$n.paf"; exit 1; }
date '+%F %T %Z start'; echo "assembly $n parent $p $f step $STEP"
if [ "$STEP" = orient ]; then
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
case $STEP in
  mm2) $MM -c --eqx -x asm20 -t $T --secondary=no $A/mm10.fa.gz fwd/$n.fa.gz > fwd/$n.mm2.tmp ;;   # index built here with the asm20 k-mer settings, not the asm5 mm10.mmi
  mm2small) $MM -c --eqx -x asm20 -z100,30 -s 40 -t $T --secondary=no $A/mm10.fa.gz fwd/$n.fa.gz > fwd/$n.mm2small.tmp ;;   # lower z-drop and peak score: small inversions
  wfm) $WF $A/mm10.fa.gz fwd/$n.fa.gz -t $T -s 1k > fwd/$n.wfm.tmp ;;
  *) echo "FATAL: unknown step $STEP"; exit 1 ;;
esac
echo "$n $STEP alignments $(wc -l < fwd/$n.$STEP.tmp), on - strand $(awk '$5 == "-"' fwd/$n.$STEP.tmp | wc -l), with CIGAR $(grep -c 'cg:Z:' fwd/$n.$STEP.tmp)"
[ -s fwd/$n.$STEP.tmp ] && [ $(grep -c 'cg:Z:' fwd/$n.$STEP.tmp) -eq $(wc -l < fwd/$n.$STEP.tmp) ] || { echo "FATAL: $STEP PAF empty or without CIGAR"; exit 1; }
mv fwd/$n.$STEP.tmp fwd/$n.$STEP.paf   # written under its final name only when complete and checked
fi
date '+%F %T %Z end'
