"""Consensus of several arms per strain, by vote only: no truth enters the calls.

Elementary intervals come from the union of segment edges. Rules, fixed before scoring:
  maj3  B or D where at least 3 of the arms agree
  maj   B or D where more than half of the arms that call agree, at least 2 of them
  unan  B or D where every arm that calls agrees, at least 2 of them
  unan1 as unan, at least 1
  maj1  as maj, at least 1
  mm10  as unan1; where arms conflict, the call of the arms named "MC mm10" and "PGGB mm10" when both agree
  fill1 the "MC mm10" call; in its gaps, every other arm that calls agrees, at least 1
  fill2 as fill1, at least 2 in the gaps
Scoring, after: GeneNetwork markers (called, disagree) and GATK segments (bp both, bp disagree), on strains split
by sorted index into tune (even) and holdout (odd).
Usage: consensus.py <truth.txt> <gatk_dir:method> <out_dir> <label=dir/prefix:method>...
Checks: same strain set in every arm; output not overlapping; vote rules on a known table.
"""
import bisect, glob, gzip, os, re, sys
from collections import defaultdict

TRUTH, GK, OUT = sys.argv[1:4]
ARMS = [(a.split("=")[0], *a.split("=")[1].split(":")) for a in sys.argv[4:]]
os.makedirs(OUT, exist_ok=True)


def read(p, m):
    d = defaultdict(list)
    for l in list(open(p))[1:]:
        x, c, a, b, v = l.rstrip("\n").split("\t")
        if x == m and v in ("B", "D"):
            d[c].append((int(a), int(b), v))
    return {c: sorted(L) for c, L in d.items()}


def strains(pre):
    return {re.match(rf"{re.escape(os.path.basename(pre))}\.(.+)\.seg\.tsv$", os.path.basename(f)).group(1): f for f in glob.glob(pre + ".*.seg.tsv")}


S = [strains(p) for _, p, _ in ARMS]
common = sorted(set.intersection(*map(set, S)))
if any(set(s) != set(common) for s in S):
    sys.exit(f"FATAL: strain sets differ: {[len(s) for s in S]}")
print(f"arms {len(ARMS)}: {', '.join(a for a, *_ in ARMS)}; strains {len(common)}", file=sys.stderr)
RULES = ("maj3", "maj", "unan", "unan1", "maj1", "mm10", "fill1", "fill2")
BASE = [i for i, a in enumerate(ARMS) if a[0] == "MC mm10"]
M10 = [i for i, a in enumerate(ARMS) if a[0] in ("MC mm10", "PGGB mm10")]


def vote(calls):
    b, d = calls.count("B"), calls.count("D")
    n = b + d
    out = {"maj3": "B" if b >= 3 else "D" if d >= 3 else None,
           "maj": ("B" if b > d else "D") if n >= 2 and max(b, d) * 2 > n else None,
           "unan": ("B" if b else "D") if n >= 2 and min(b, d) == 0 else None,
           "unan1": ("B" if b else "D") if n >= 1 and min(b, d) == 0 else None,
           "maj1": ("B" if b > d else "D") if n >= 1 and max(b, d) * 2 > n else None}
    m = {calls[i] for i in M10}
    o = [x for i, x in enumerate(calls) if i not in BASE and x]
    rest = o[0] if o and len(set(o)) == 1 else None
    base = calls[BASE[0]] if BASE else None
    out["fill1"] = base or rest
    out["fill2"] = base or (rest if len(o) >= 2 else None)
    out["mm10"] = out["unan1"] or (m.pop() if n and len(M10) == 2 and len(m) == 1 and None not in m else None)
    return out


def merge(L):   # contiguous equal calls joined
    o = []
    for c, a, b, v in L:
        if o and o[-1][0] == c and o[-1][3] == v and a == o[-1][2] + 1:
            o[-1] = (c, o[-1][1], b, v)
        else:
            o.append((c, a, b, v))
    return o


def at(d, c, p):   # d[c] = (starts, segments)
    st, L = d.get(c, ((), ()))
    k = bisect.bisect_right(st, p) - 1
    return L[k][2] if k >= 0 and L[k][1] >= p else None


ix = lambda d: {c: ([x[0] for x in L], L) for c, L in d.items()}
KNOWN = {("B", "B", "B", "D", "D"): ("B", "B", None, None, "B", None, "B", "B"), ("B", "D", "D", "D", None): ("D", "D", None, None, "D", "D", "D", "D"), ("B", None, None, None, None): (None, None, None, "B", "B", "B", "B", None),
         ("D", "D", None, None, None): (None, "D", "D", "D", "D", "D", "D", "D"), ("B", "D", None, None, None): (None, None, None, None, None, None, None, None),
         ("B", "B", "D", None, None): (None, "B", None, None, "B", None, "D", "D")}
for k, v in (KNOWN.items() if M10 == [2, 3] else ()):   # table assumes mm10 arms 3rd and 4th
    if tuple(vote(list(k))[r] for r in RULES) != v:
        sys.exit(f"FATAL: vote {k} gives {vote(list(k))}, expected {v}")


rows = [l.rstrip("\n").split("\t") for l in (gzip.open(TRUTH, "rt") if TRUTH.endswith(".gz") else open(TRUTH)) if not l.startswith(("#", "@"))]
col = {s: j for j, s in enumerate(rows[0])}
gn = [("chr" + f[0], int(round(float(f[3]) * 1e6)), f) for f in rows[1:]]
gdir, gm = GK.split(":")
score = defaultdict(lambda: [0] * 6)   # (method, group): markers called, disagree, GATK bp both, disagree, bp called, changes
for si, s in enumerate(common):
    A = [read(S[i][s], m) for i, (_, _, m) in enumerate(ARMS)]
    AI = [ix(a) for a in A]
    R = {r: [] for r in RULES}
    for c in sorted({c for a in A for c in a}, key=lambda c: (len(c), c)):
        e = sorted({x for a in A for a2, b2, _ in a.get(c, []) for x in (a2, b2 + 1)})
        for lo, hi in zip(e, e[1:]):
            calls = [at(a, c, lo) for a in AI]
            for r, v in vote(calls).items():
                if v:
                    R[r].append((c, lo, hi - 1, v))
    grp = "tune" if si % 2 == 0 else "holdout"
    j = None if "Cep290" in s else col.get(s.split("_")[0])   # as mosaic.py: the Cep290 line has no column
    gp = f"{gdir}/gatk.{s}.seg.tsv"
    G = read(gp, gm) if os.path.exists(gp) else None
    if G is None:
        print(f"{s}: no GATK segments", file=sys.stderr)
    for name, segs in [(a[0], [(c, x, y, v) for c, L in A[i].items() for x, y, v in L]) for i, a in enumerate(ARMS)] + [(r, merge(R[r])) for r in RULES]:
        segs = sorted(segs, key=lambda t: (len(t[0]), t[0], t[1]))
        for x, y in zip(segs, segs[1:]):
            if x[0] == y[0] and y[1] <= x[2]:
                sys.exit(f"FATAL: {name} {s} overlap {x} {y}")
        d = {}
        for c, a, b, v in segs:
            d.setdefault(c, []).append((a, b, v))
        di = ix(d)
        sc = score[(name, grp)]
        if j is not None:
            for c, p, f in gn:
                if f[j] in ("B", "D"):
                    v = at(di, c, p)
                    if v:
                        sc[0] += 1; sc[1] += v != f[j]
        if G:
            for c, L in d.items():
                for a, b, v in L:
                    for a2, b2, v2 in G.get(c, []):
                        o = min(b, b2) - max(a, a2) + 1
                        if o > 0:
                            sc[2] += o; sc[3] += o * (v != v2)
        sc[4] += sum(b - a + 1 for _, a, b, _ in segs)
        sc[5] += sum(1 for x, y in zip(segs, segs[1:]) if x[0] == y[0] and x[3] != y[3])
        if name in RULES:
            with open(f"{OUT}/{name}.{s}.seg.tsv", "w") as o:
                o.write("method\tchr\tstart\tend\tcall\n"); o.writelines(f"{name}\t{c}\t{a}\t{b}\t{v}\n" for c, a, b, v in segs)
    if si % 20 == 0:
        print(f"{si + 1}/{len(common)} {s}: segments " + ", ".join(f"{r} {len(merge(R[r]))}" for r in RULES), file=sys.stderr)
print("method\tgroup\tGN called\tGN disagree\tGN disagree rate\tGATK bp both\tGATK bp disagree\tGATK disagree rate\tbp called\tB/D changes")
for (name, grp), (a, b, c, d, e, f) in sorted(score.items(), key=lambda x: (x[0][1], x[0][0])):
    print(f"{name}\t{grp}\t{a}\t{b}\t{b / a:.5f}\t{c}\t{d}\t{d / c if c else 0:.6f}\t{e}\t{f}")
