"""Deletions of an assembly against a reference, from a wfmash PAF without CIGAR: gaps between consecutive blocks.

Per contig, blocks in query order; two consecutive blocks on the same chromosome and strand, collinear, whose target gap
exceeds the query gap by >= min_bp: the reference span between them is missing in the assembly (query gap <= max_q bp).
Usage: asm_deletions.py <aln.paf> <min_bp> <max_q> <out.tsv>
A gap covered by another block of the same contig is not a deletion and is skipped.
"""
import collections, sys

PAF, MIN, MAXQ, OUT = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
B = collections.defaultdict(list)
for l in open(PAF):
    f = l.split("\t")
    B[f[0]].append((int(f[2]), int(f[3]), f[4], f[5], int(f[7]), int(f[8])))
out = []
for q, L in B.items():
    L.sort()
    for x, y in zip(L, L[1:]):
        if x[3] != y[3] or x[2] != y[2]:
            continue
        qg = y[0] - x[1]
        a, b = (x[5], y[4]) if x[2] == "+" else (y[5], x[4])   # target gap, in reference order
        if 0 <= qg <= MAXQ and b - a - qg >= MIN:
            if any(t == x[3] and s < b and e > a for _, _, _, t, s, e in L):
                continue                                       # target gap covered by another block of this contig
            out.append((x[3], a, b, b - a, q, x[1], y[0]))
out.sort()
with open(OUT, "w") as o:
    o.write("chr\tstart\tend\tlength\tcontig\tq_end\tq_start_next\n")
    o.writelines("\t".join(map(str, r)) + "\n" for r in out)
print(f"contigs {len(B)}, blocks {sum(map(len, B.values()))}, deletions >= {MIN} bp with query gap <= {MAXQ}: {len(out)}; "
      f"total {sum(r[3] for r in out)} bp, largest {max((r[3] for r in out), default=0)} bp", file=sys.stderr)
