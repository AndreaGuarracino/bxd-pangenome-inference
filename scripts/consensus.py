"""Consensus genotype per strain: the base method's call; where the base method makes no call, the call of the other methods
when at least 2 of them call and all that call agree. No truth enters the calls.

Elementary intervals come from the union of segment edges; contiguous equal calls are joined.
Usage: consensus.py <out_dir> <name> <base=dir/prefix:method> <other=dir/prefix:method>...   (writes <out_dir>/<name>.<strain>.seg.tsv)
Checks: same strain set in every method; output not overlapping; the rule on a known table.
"""
import bisect, glob, os, re, sys
from collections import defaultdict

OUT, NAME = sys.argv[1:3]
ARMS = [(a.split("=")[0], *a.split("=")[1].split(":")) for a in sys.argv[3:]]
os.makedirs(OUT, exist_ok=True)


def read(p, m):
    d = defaultdict(list)
    for l in list(open(p))[1:]:
        x, c, a, b, v = l.rstrip("\n").split("\t")
        if x == m and v in ("B", "D", "H"):
            d[c].append((int(a), int(b), v))
    return {c: sorted(L) for c, L in d.items()}


def strains(pre):
    return {re.match(rf"{re.escape(os.path.basename(pre))}\.(.+)\.seg\.tsv$", os.path.basename(f)).group(1): f for f in glob.glob(pre + ".*.seg.tsv")}


def rule(calls):   # calls[0] = base method
    o = [x for x in calls[1:] if x]
    return calls[0] or (o[0] if len(o) >= 2 and len(set(o)) == 1 else None)


KNOWN = {("H", "B", "B", "B", None): "H", (None, "H", "H", None, None): "H", (None, "H", "B", None, None): None, ("B", "D", "D", "D", None): "B", (None, "D", "D", None, None): "D", (None, "D", None, None, None): None, (None, "B", "D", None, None): None, (None, "B", "B", "D", None): None, (None, None, None, None, None): None}
for k, v in KNOWN.items():
    if rule(list(k)) != v:
        sys.exit(f"FATAL: rule {k} gives {rule(list(k))}, expected {v}")


def merge(L):
    o = []
    for c, a, b, v in L:
        if o and o[-1][0] == c and o[-1][3] == v and a == o[-1][2] + 1:
            o[-1] = (c, o[-1][1], b, v)
        else:
            o.append((c, a, b, v))
    return o


def at(d, c, p):
    st, L = d.get(c, ((), ()))
    k = bisect.bisect_right(st, p) - 1
    return L[k][2] if k >= 0 and L[k][1] >= p else None


S = [strains(p) for _, p, _ in ARMS]
common = sorted(set.intersection(*map(set, S)))
if any(set(s) != set(common) for s in S):
    sys.exit(f"FATAL: strain sets differ: {[len(s) for s in S]}")
print(f"base {ARMS[0][0]}, others {', '.join(a for a, *_ in ARMS[1:])}; strains {len(common)}", file=sys.stderr)
for si, s in enumerate(common):
    A = [read(S[i][s], m) for i, (_, _, m) in enumerate(ARMS)]
    AI = [{c: ([x[0] for x in L], L) for c, L in a.items()} for a in A]
    R = []
    for c in sorted({c for a in A for c in a}, key=lambda c: (len(c), c)):
        e = sorted({x for a in A for a2, b2, _ in a.get(c, []) for x in (a2, b2 + 1)})
        for lo, hi in zip(e, e[1:]):
            v = rule([at(a, c, lo) for a in AI])
            if v:
                R.append((c, lo, hi - 1, v))
    segs = merge(R)
    for x, y in zip(segs, segs[1:]):
        if x[0] == y[0] and y[1] <= x[2]:
            sys.exit(f"FATAL: {s} overlap {x} {y}")
    with open(f"{OUT}/{NAME}.{s}.seg.tsv", "w") as o:
        o.write("method\tchr\tstart\tend\tcall\n"); o.writelines(f"{NAME}\t{c}\t{a}\t{b}\t{v}\n" for c, a, b, v in segs)
    if si % 20 == 0:
        print(f"{si + 1}/{len(common)} {s}: segments {len(segs)}, bp {sum(b - a + 1 for _, a, b, _ in segs)}", file=sys.stderr)
print(f"wrote {len(common)} files {OUT}/{NAME}.*.seg.tsv", file=sys.stderr)
