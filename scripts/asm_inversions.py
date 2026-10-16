"""Inversions of an assembly against a reference, from a wfmash PAF.

Per contig and target chromosome: main strand = strand with most aligned bp. An inversion = consecutive blocks (query order)
on the other strand, same chromosome, with main-strand blocks of the same chromosome before and after it in the contig,
and target start inside the flanks' target span (not a translocated copy).
Usage: asm_inversions.py <aln.paf> <min_bp> <out.tsv>
"""
import collections, sys

PAF, MIN, OUT = sys.argv[1], int(sys.argv[2]), sys.argv[3]
B = collections.defaultdict(list)
for l in open(PAF):
    f = l.split("\t")
    B[f[0]].append((int(f[2]), int(f[3]), f[4], f[5], int(f[7]), int(f[8])))
inv, nblk = [], 0
for q, L in B.items():
    L.sort(); nblk += len(L)
    bp = collections.Counter()
    for a, b, s, t, x, y in L:
        bp[(t, s)] += b - a
    for t in {z[3] for z in L}:
        main = max("+-", key=lambda s: bp[(t, s)])
        T = [z for z in L if z[3] == t]
        i = 0
        while i < len(T):
            if T[i][2] == main:
                i += 1; continue
            j = i
            while j + 1 < len(T) and T[j + 1][2] != main:
                j += 1
            if 0 < i and j + 1 < len(T):   # main-strand flanks on both sides
                lo, hi = min(T[i - 1][4], T[j + 1][4]), max(T[i - 1][5], T[j + 1][5])
                ts, te = min(z[4] for z in T[i:j + 1]), max(z[5] for z in T[i:j + 1])
                al = sum(z[5] - z[4] for z in T[i:j + 1])   # inverted bp aligned, over the span
                if lo <= ts and te <= hi and te - ts >= MIN:
                    inv.append((t, ts, te, q, T[i][0], T[j][1], j - i + 1, al))
            i = j + 1
print(f"contigs {len(B)}, blocks {nblk}, inversions >= {MIN} bp: {len(inv)}")
if nblk == 0:
    sys.exit("FATAL: empty PAF")
for t, ts, te, *_, al in inv:
    if te <= ts:
        sys.exit(f"FATAL: empty interval {t}:{ts}-{te}")
inv.sort(key=lambda z: (z[0], z[1]))
with open(OUT, "w") as f:
    f.write("chr\tstart\tend\tlength\tcontig\tq_start\tq_end\tblocks\taligned_fraction\n")
    f.writelines(f"{t}\t{ts}\t{te}\t{te - ts}\t{q}\t{a}\t{b}\t{n}\t{al / (te - ts):.3f}\n" for t, ts, te, q, a, b, n, al in inv)
ok = [z for z in inv if z[7] >= 0.5 * (z[2] - z[1])]
print(f"with >= 50% of the span aligned inverted (clean): {len(ok)}")
for t, ts, te, q, a, b, n, al in sorted(ok, key=lambda z: z[1] - z[2])[:15]:
    print(f"{t}\t{ts / 1e6:.3f}-{te / 1e6:.3f} Mb\t{(te - ts) / 1e6:.2f} Mb\t{q}\t{n} blocks\taligned {al / (te - ts):.3f}")
