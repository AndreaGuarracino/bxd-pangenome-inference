#!/usr/bin/env python3
# Markers of the chr3 and chr6 DBA/2J inversions and their surroundings, for association tests (user 2026-12-11, for Flavia).
# Rows of matrix 2 (matrices/bxd152.graph.<chr>.tsv.gz: every site where the parents differ in graph 3, on mm10, genotype B/D/H of every strain;
# rows with a gn_marker name equal the corrected GN file) from FLANK bp before the inversion to FLANK bp after it, with a column region = left, inside, right.
# Check: inside each inversion, every row's strain genotypes are compared with the strain's final call over the inversion (calls/final, >= 95% of it);
# FATAL if more than 1% of the strain cells inside disagree, or if a strain lacks a call.
# Usage: inv_region_markers.py <repo> <out.tsv> [flank bp, default 5000000]
import sys, gzip, glob, os, collections
R, out = sys.argv[1:3]; FLANK = int(sys.argv[3]) if len(sys.argv) > 3 else 5_000_000
INV = {"chr3": (28849036, 31719001), "chr6": (132799312, 132987566)}
print(f"repo {R}, out {out}, flank {FLANK} bp, inversions {INV}", file=sys.stderr)
call = collections.defaultdict(dict)
for f in glob.glob(f"{R}/calls/final/final.*.seg.tsv"):
    s = os.path.basename(f)[6:-8]; bp = collections.defaultdict(collections.Counter)
    for l in open(f):
        t = l.rstrip("\n").split("\t")
        if t[0] == "final" and t[1] in INV:
            a, b = INV[t[1]]; bp[t[1]][t[4]] += max(0, min(int(t[3]), b) - max(int(t[2]), a))
    for c, (a, b) in INV.items():
        k, n = bp[c].most_common(1)[0]
        if n < 0.95 * (b - a): sys.exit(f"FATAL: {s} {c} has no call over 95% of the inversion: {dict(bp[c])}")
        call[c][s] = k
with open(out, "w") as o:
    for i, (c, (a, b)) in enumerate(INV.items()):
        n = collections.Counter(); cells = bad = 0
        with gzip.open(f"{R}/matrices/bxd152.graph.{c}.tsv.gz", "rt") as f:
            h = f.readline().rstrip("\n").split("\t"); S = h[7:]
            if set(S) != set(call[c]): sys.exit(f"FATAL: {c} strains in matrix and calls differ: {sorted(set(S) ^ set(call[c]))}")
            if i == 0: o.write("region\t" + "\t".join(h) + "\n")
            for l in f:
                t = l.rstrip("\n").split("\t"); p = int(t[1])
                if p < a - FLANK or p > b + FLANK: continue
                r = "left" if p < a else "right" if p > b else "inside"; n[r] += 1
                if r == "inside":
                    for s, g in zip(S, t[7:]): cells += 1; bad += g != call[c][s]
                o.write(f"{r}\t{l}")
        print(f"{c} {a:,}-{b:,}: rows left {n['left']}, inside {n['inside']}, right {n['right']}; strain cells inside {cells}, different from the strain's call over the inversion {bad} ({bad / max(cells, 1):.2%})", file=sys.stderr)
        if not n["inside"] or bad > 0.01 * cells: sys.exit(f"FATAL: {c} inside rows {n['inside']}, disagreeing cells {bad} of {cells}")
print("strains carrying each inversion (final call over it): " + "; ".join(f"{c} {dict(collections.Counter(call[c].values()))}" for c in INV), file=sys.stderr)
