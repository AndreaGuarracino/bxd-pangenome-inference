"""Combine two arms' segments per strain: fill gaps each way, union, intersection.

Where both call and disagree, union and intersection say unknown.
Usage: combine_seg.py <a_src> <a_method> <b_src> <b_method> <seg_dir> <out_dir>
"""
import glob, os, sys
from collections import defaultdict

AS, AM, BS, BM, SEG, OUT = sys.argv[1:7]
os.makedirs(OUT, exist_ok=True)
RULES = ("afill", "bfill", "union", "inter")


def load(src, m):
    out = {}
    for f in glob.glob(f"{SEG}/{src}.*.seg.tsv"):
        d = defaultdict(list)
        for line in open(f):
            k, c, a, b, v = line.rstrip("\n").split("\t")
            if k == m:
                d[c].append((int(a), int(b), v))
        out[os.path.basename(f).split(".")[1]] = d
    return out


A, B = load(AS, AM), load(BS, BM)
strains = sorted(set(A) & set(B))
if not strains or len(strains) != len(A) or len(strains) != len(B):
    sys.exit(f"FATAL: strains {len(A)} in {AS}, {len(B)} in {BS}, {len(strains)} shared")


for s in strains:
    rows = []
    for c in sorted(set(A[s]) | set(B[s])):
        a, b = sorted(A[s].get(c, [])), sorted(B[s].get(c, []))
        cuts = sorted({x for L in (a, b) for p, q, _ in L for x in (p, q + 1)})
        ia = ib = 0
        segs = {r: [] for r in RULES}
        for lo, hi in zip(cuts, cuts[1:]):
            while ia < len(a) and a[ia][1] < lo: ia += 1
            while ib < len(b) and b[ib][1] < lo: ib += 1
            x = a[ia][2] if ia < len(a) and a[ia][0] <= lo else None
            y = b[ib][2] if ib < len(b) and b[ib][0] <= lo else None
            call = dict(afill=x or y, bfill=y or x,
                        union=x if x == y else (x or y) if not (x and y) else None,
                        inter=x if x and x == y else None)
            for r, v in call.items():
                if v is None:
                    continue
                L = segs[r]
                if L and L[-1][2] == v and L[-1][1] == lo - 1:
                    L[-1][1] = hi - 1
                else:
                    L.append([lo, hi - 1, v])
        for r, L in segs.items():
            for x, y in zip(L, L[1:]):
                if y[0] <= x[1]:
                    sys.exit(f"FATAL: {s} {c} {r}: overlap {x} {y}")
            rows += [f"{r}\t{c}\t{p}\t{q}\t{v}\n" for p, q, v in L]
    # a rule may never call more than both inputs together
    bp = lambda d: sum(q - p + 1 for L in d.values() for p, q, _ in L)
    got = defaultdict(int)
    for line in rows:
        r, c, p, q, v = line.split("\t"); got[r] += int(q) - int(p) + 1
    if got["inter"] > min(bp(A[s]), bp(B[s])) or got["union"] > bp(A[s]) + bp(B[s]):
        sys.exit(f"FATAL: {s}: combined span exceeds the inputs")
    with open(f"{OUT}/combo.{s}.seg.tsv", "w") as o:
        o.write("method\tchr\tstart\tend\tcall\n")
        o.writelines(rows)
print(f"combined {len(strains)} strains: {', '.join(RULES)}", file=sys.stderr)
