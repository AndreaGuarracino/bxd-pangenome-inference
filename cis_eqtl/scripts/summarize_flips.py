"""Summarise greedy flips across sources: gains, strains, regions, agreement.

Usage: summarize_flips.py <refGene.txt.gz> <name=flip.tsv>...
"""
import gzip, sys
from collections import defaultdict

genes = defaultdict(list)
for l in gzip.open(sys.argv[1], "rt"):
    f = l.split("\t")
    genes[f[2]].append((int(f[4]), int(f[5]), f[12]))


def gene(sym, c, mb):
    """symbol, or nearest refGene gene for unnamed probe sets"""
    if not sym.startswith(("Affy", "LTR")):
        return sym
    p, best = int(float(mb) * 1e6), None
    for a, b, g in genes.get("chr" + c, []):
        d = 0 if a <= p <= b else min(abs(p - a), abs(p - b))
        if best is None or d < best[0]:
            best = (d, g)
    return f"{sym}~{best[1]}" if best else sym


F = {}
for spec in sys.argv[2:]:
    name, path = spec.split("=", 1)
    rows = [l.rstrip("\n").split("\t") for l in open(path)][1:]
    F[name] = rows
    if not rows:
        sys.exit(f"FATAL: {path} has no flips")

for name, rows in F.items():
    g = sorted(float(r[11]) for r in rows if r[6] == "1")
    q = lambda x: g[int(x * (len(g) - 1))]
    print(f"\n== {name}: genes with a first flip {len(g)}; first-flip gain median {q(.5):.2f}, "
          f"90% {q(.9):.2f}, max {g[-1]:.2f}; >=1 {sum(x >= 1 for x in g)}, >=5 {sum(x >= 5 for x in g)}, >=10 {sum(x >= 10 for x in g)}")
    first = [r for r in rows if r[6] == "1" and float(r[11]) >= 5]
    by = defaultdict(list)
    for r in first:
        by[r[7]].append(r)
    print(f"   strains with first flips gaining >= 5 (genes, chromosomes):")
    for s, L in sorted(by.items(), key=lambda x: -len(x[1]))[:12]:
        chroms = sorted({r[2] for r in L}, key=lambda c: (len(c), c))
        print(f"     {s:8s} {len(L):3d} genes on {len(chroms):2d} chr: " +
              ", ".join(f"{gene(r[1], r[2], r[3])}(chr{r[2]} {float(r[3]):.1f} {r[8]}>{r[9]} +{float(r[11]):.1f})" for r in L[:6]))
    # same strain, same chromosome, within 5 Mb, same direction: a segment
    print(f"   regions (same strain and direction, >= 2 genes within 5 Mb):")
    seen = 0
    for s, L in by.items():
        L = sorted(L, key=lambda r: (r[2], float(r[3])))
        i = 0
        while i < len(L):
            j = i
            while j + 1 < len(L) and L[j + 1][2] == L[i][2] and float(L[j + 1][3]) - float(L[j][3]) <= 5 and L[j + 1][8] == L[i][8]:
                j += 1
            if j > i:
                seen += 1
                print(f"     {s:8s} chr{L[i][2]} {float(L[i][3]):.2f}-{float(L[j][3]):.2f} Mb {L[i][8]}>{L[i][9]}: " +
                      ", ".join(f"{gene(r[1], r[2], r[3])}(+{float(r[11]):.1f})" for r in L[i:j + 1]))
            i = j + 1
    if not seen:
        print("     none")
