#!/usr/bin/env python3
# For mm10 positions, the base each assembly has there (user 2026-12-12: do the other C57BL/6J assemblies carry the mm10 or the GRCm39 base at the 21 GN SNPs where the two differ?).
# Input alignments: assembly forward contigs (query) vs mm10 (target), minimap2 -c --eqx (fpos/fwd/<asm>.mm2small.paf); every primary alignment covering the position is walked through its CIGAR.
# Output per marker and assembly: mm10 (assembly base = mm10 base), grcm39 (= GRCm39 base), other, deleted (in a deletion of the assembly), unaligned, or a list when 2+ primary alignments disagree. Counts only, no sequence.
# Known answer: a planted + alignment with an indel must map 3 test positions to hand-computed contig offsets.
# Usage: asm_base.py <base_diff.tsv> <samtools> <mm10.fa.gz> <mm39.fa.gz> <fwd dir> <asm>...
import sys, re, subprocess, collections
def walk(t, p):  # p 0-based on the target (mm10); returns 0-based query offset, -1 if deleted in the query, None if not covered
    ts, te = int(t[7]), int(t[8])
    if not ts <= p < te: return None
    x, q = ts, int(t[2])
    for n, op in re.findall(r"(\d+)([=XID])", next(c[5:] for c in t[12:] if c.startswith("cg:Z:"))):
        n = int(n)
        if op in "=X":
            if x <= p < x + n: return q + p - x
            x += n; q += n
        elif op == "D":
            if x <= p < x + n: return -1
            x += n
        else: q += n
T = "q\t100\t10\t60\t+\tchr\t1000\t500\t551\t49\t51\t60\ttp:A:P\tcg:Z:20=2I10=3D18=".split("\t")
if [walk(T, 505), walk(T, 525), walk(T, 531), walk(T, 540)] != [15, 37, -1, 49]: sys.exit(f"FATAL: walk known answer {[walk(T, p) for p in (505, 525, 531, 540)]}")
bd, ST, F10, F39, D = sys.argv[1:6]; A = sys.argv[6:]
ref = lambda fa, r: subprocess.run([ST, "faidx", fa, r], capture_output=True, text=True, check=True).stdout.split("\n", 1)[1].replace("\n", "").upper()
M = [l.rstrip("\n").split("\t") for l in open(bd)]
B = {i: (ref(F10, f"{c}:{p}-{p}"), ref(F39, f"{c3}:{p3}-{p3}")) for i, c, p, c3, p3, sd, nd in M}
if any(a == b for a, b in B.values()): sys.exit("FATAL: a marker has the same base in mm10 and GRCm39")
print("assembly\t" + "\t".join(m[0] for m in M))
for a in A:
    hits = collections.defaultdict(list)
    for l in open(f"{D}/{a}.mm2small.paf"):
        t = l.split("\t", 9)
        if not any(t[5] == m[1] and int(t[7]) < int(m[2]) <= int(t[8]) for m in M): continue
        t = l.rstrip("\n").split("\t")
        if "tp:A:P" not in t[12:]: continue
        for m in M:
            if t[5] == m[1]:
                o = walk(t, int(m[2]) - 1)
                if o is not None: hits[m[0]].append((t[0], o))
    row = []
    for m in M:
        v = set()
        for ctg, o in hits[m[0]]:
            if o < 0: v.add("deleted"); continue
            b = ref(f"{D}/{a}.fa.gz", f"{ctg}:{o + 1}-{o + 1}")
            v.add("mm10" if b == B[m[0]][0] else "grcm39" if b == B[m[0]][1] else "other")
        row.append("/".join(sorted(v)) or "unaligned")
    print(a + "\t" + "\t".join(row), flush=True)
