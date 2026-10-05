"""Combine two arms' segments per strain: each fills the other's gaps.

<A>_patched keeps A and fills its gaps with B; <B>_patched the reverse.
Usage: combine_seg.py <a_src> <a_method> <b_src> <b_method> <seg_dir> <out_dir>
"""
import glob, os, sys
from collections import defaultdict
import builtins as _b, gzip as _gz
open = lambda p, m="r", **k: _gz.open(p, m if "b" in m else m.replace("r", "rt").replace("w", "wt"), **k) if str(p).endswith(".gz") else _b.open(p, m, **k)   # .gz read and written transparently

AS, AM, BS, BM, SEG, OUT = sys.argv[1:7]
os.makedirs(OUT, exist_ok=True)
RA, RB = f"{AS}_patched", f"{BS}_patched"
RULES = (RA, RB)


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
empty = [s for X in (A, B) for s, d in X.items() if not d]
if empty:
    sys.exit(f"FATAL: no {AM}/{BM} segments for {sorted(set(empty))}")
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
            call = {RA: x or y, RB: y or x}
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
    # a fill covers each input, never more than both
    bp = lambda d: sum(q - p + 1 for L in d.values() for p, q, _ in L)
    got = defaultdict(int)
    for line in rows:
        r, c, p, q, v = line.split("\t"); got[r] += int(q) - int(p) + 1
    lo, hi = max(bp(A[s]), bp(B[s])), bp(A[s]) + bp(B[s])
    if got[RA] != got[RB] or not lo <= got[RA] <= hi:
        sys.exit(f"FATAL: {s}: fill span {dict(got)} outside [{lo}, {hi}] or unequal")
    with open(f"{OUT}/patched.{s}.seg.tsv", "w") as o:
        o.write("method\tchr\tstart\tend\tcall\n")
        o.writelines(rows)
print(f"combined {len(strains)} strains: {', '.join(RULES)}", file=sys.stderr)
