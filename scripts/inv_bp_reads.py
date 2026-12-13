#!/usr/bin/env python3
# Genotype of each inversion in each strain from its own reads at the breakpoints (user 2026-12-11), independent of the B/D segments.
# Reads: the 10x linked-read BAMs on mm10 (one per strain, two for a few strains and the parents, pooled; BX tag = barcode of the long DNA molecule). Reads kept: MAPQ >= 20, not secondary, supplementary, duplicate or QC-fail.
# Inversion with breakpoints l < r on mm10, windows of W bp: A = [l-W, l), Il = [l, l+W), Ir = [r-W, r), Bw = [r, r+W).
#   linked reads: barcodes seen in two windows = molecules joining them. Normal order joins A-Il and Ir-Bw; inverted order joins A-Ir and Il-Bw.
#   read pairs: both mates on the same strand, one within P bp of l and the other within P bp of r (an inversion junction); SA: a read within P bp of one breakpoint split to within P bp of the other.
# Call: inverted molecules (A-Ir plus Il-Bw) >= MINMOL: "inv" (carries the inverted order, D or H), fewer: B (2026-12-11 run: B strains 0-3 on chr3, 0-8 on chr6, C57BL/6J 5 on chr6; D and H strains 12 or more).
#   The normal order cannot separate D from H: at the chr3 breakpoints ~110 kb inverted repeats make the normal-order windows share barcodes also in D (2026-12-11 run: DBA/2J 636 normal, 76 inverted).
# Check: the C57BL/6J BAM must be B and the DBA/2J BAM "inv" at every inversion (FATAL otherwise); the calls are compared with the final B/D/H segment call over each inversion (calls/final).
# The parent check runs on rows with a 5th column "known" or without one; "nocheck" rows (events also in B assemblies or not yet known, user 2026-12-11: every event) are only reported.
# Usage: inv_bp_reads.py <bam dir> <samtools> <calls/final dir> <inversions.tsv: name chrom l r [known|nocheck]> <out.tsv> [W 20000] [P 5000] [MINMOL 10]
import sys, os, re, glob, subprocess, collections
bd, ST, fd, invf, out = sys.argv[1:6]; W = int(sys.argv[6]) if len(sys.argv) > 6 else 20_000; P = int(sys.argv[7]) if len(sys.argv) > 7 else 5_000
MINMOL = int(sys.argv[8]) if len(sys.argv) > 8 else 10
print(f"bams {bd}, calls {fd}, inversions {invf}, W {W}, P {P}, min molecules {MINMOL}", file=sys.stderr)
INV = [(x[0], x[1], int(x[2]), int(x[3]), x[4] if len(x) > 4 else "known") for x in (l.split() for l in open(invf) if l.strip())]
strains = sorted(os.path.basename(f)[6:-8] for f in glob.glob(f"{fd}/final.*.seg.tsv"))
short = lambda n: "BXD24_Cep290" if "Cep290" in n else re.sub(r"^BXD0*", "BXD", n.split("_")[0])   # strain naming of cis_eqtl/scripts/gatk_seg.py
CALL = {short(x): x for x in strains}
if len(CALL) != len(strains): sys.exit("FATAL: two call names share a short name")
bams = {}
for f in sorted(glob.glob(f"{bd}/*_phased_possorted_bam.bam")):
    b = os.path.basename(f)[:-len("_phased_possorted_bam.bam")]; n = re.sub(r"^4512-JFI-\d+_", "", b)
    if "Tlr4" in n: print(f"BAM {b}: BXD29-Tlr4 substrain, not one of our strains, not used", file=sys.stderr); continue
    s = "C57BL/6J" if n.startswith("C57BL") else "DBA/2J" if n.startswith("DBA") else CALL.get("BXD128a" if b.startswith("4512-JFI-0457_") else short(n))
    if s is None: sys.exit(f"FATAL: BAM {b} matches no strain")
    bams.setdefault(s, []).append(f)
for s, v in bams.items():
    if len(v) > 1: print(f"{s}: {len(v)} BAMs, barcodes pooled: {[os.path.basename(x) for x in v]}", file=sys.stderr)
miss = [s for s in strains if s not in bams]
if miss: sys.exit(f"FATAL: {len(miss)} strains without a BAM: {miss}")
if "C57BL/6J" not in bams: sys.exit("FATAL: no C57BL/6J BAM, the known answer cannot run")
print(f"strains {len(strains)}, BAMs used {len(bams)} (with parents: {sorted(set(bams) - set(strains))})", file=sys.stderr)

def reads(bam, c, a, b):  # (barcode, pos, flag, mate chrom, mate pos, SA) of kept reads in [a, b)
    p = subprocess.run([ST, "view", "-q", "20", "-F", "0xF04", bam, f"{c}:{max(1, a)}-{b}"], capture_output=True, text=True, check=True)
    for l in p.stdout.splitlines():
        t = l.split("\t"); tags = t[11:]
        bx = next((x[5:] for x in tags if x.startswith("BX:Z:")), None); sa = next((x[5:] for x in tags if x.startswith("SA:Z:")), "")
        yield bx, int(t[3]), int(t[1]), t[6], int(t[7]), sa

def seg_call(s, c, a, b):
    bp = collections.Counter()
    for l in open(f"{fd}/final.{s}.seg.tsv"):
        t = l.rstrip("\n").split("\t")
        if t[0] == "final" and t[1] == c: bp[t[4]] += max(0, min(int(t[3]), b) - max(int(t[2]), a))
    k, n = bp.most_common(1)[0] if bp else (".", 0)
    return k if n >= 0.95 * (b - a) else "."

with open(out, "w") as o:
    o.write("inversion\tstrain\tnormal_left\tnormal_right\tinverted_left\tinverted_right\tsame_strand_pairs\tsplit_reads\tinverted_share\tcall_reads\tcall_segments\n")
    for n, c, l, r, chk in INV:
        conf = collections.Counter()
        for s in sorted(bams):
            bx = {}
            for k, (a, b) in {"A": (l - W, l), "Il": (l, l + W), "Ir": (r - W, r), "Bw": (r, r + W)}.items():
                bx[k] = {(i, x[0]) for i, f in enumerate(bams[s]) for x in reads(f, c, a, b) if x[0]}   # barcodes kept apart per library
            nl, nr, il, ir = len(bx["A"] & bx["Il"]), len(bx["Ir"] & bx["Bw"]), len(bx["A"] & bx["Ir"]), len(bx["Il"] & bx["Bw"])
            pairs = split = 0
            for x0, (a, b), other in (("l", (l - P, l + P), r), ("r", (r - P, r + P), l)):
                for _, pos, fl, mc, mp, sa in (x for f in bams[s] for x in reads(f, c, a, b)):
                    if mc == "=" and abs(mp - other) <= P and bool(fl & 16) == bool(fl & 32): pairs += 1
                    if any(e.split(",")[0] == c and abs(int(e.split(",")[1]) - other) <= P for e in sa.split(";") if e): split += 1
            tot = nl + nr + il + ir; sh = (il + ir) / tot if tot else float("nan")
            call = "inv" if il + ir >= MINMOL else "B"
            sc = seg_call(s, c, l, r) if s in strains else "parent"
            conf[sc, call] += 1
            o.write(f"{n}\t{s}\t{nl}\t{nr}\t{il}\t{ir}\t{pairs}\t{split}\t{sh:.3f}\t{call}\t{sc}\n"); o.flush()
            if chk == "known" and (s, call) in (("C57BL/6J", "inv"), ("DBA/2J", "B")): sys.exit(f"FATAL: {s} is {call} at {n} (molecules normal {nl}+{nr}, inverted {il}+{ir}): the method or the breakpoints are wrong")
        print(f"{n} {c}:{l:,}-{r:,} segment call x read call: " + ", ".join(f"{k[0]}>{k[1]} {v}" for k, v in sorted(conf.items())), file=sys.stderr)
