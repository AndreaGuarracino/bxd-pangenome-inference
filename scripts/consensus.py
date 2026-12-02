"""Consensus genotype per strain: the base method's call; where the base method makes no call, the call of the other methods
when at least 2 of them call and all that call agree. No truth enters the calls.

Elementary intervals come from the union of segment edges; contiguous equal calls are joined.
Islands (island=<bp>, confirm=dir/prefix:method, gn=<geno.txt>, gnskip=<GN columns>): a block shorter than <bp> with the same other call on both
sides (one side at a chromosome end) takes that call unless a second source agrees with the island (Rob Williams, call
2026-11-12), the shortest block first, then the next on the merged calls (user 2026-11-26): the confirming method calls the island's call on more bp of it than the sides' call (GATK calls half of the genome,
so its gaps count for neither), or more GN markers inside it say the island's call than the sides' call (GN as published, other animals;
gnskip: columns that hold another strain). GN only keeps a DNA call, never makes one.
chrY (sex=<chry.tsv>, the sex column of scripts/chry.py, from read depth on chrX and chrY): a female has no Y, so her chrY calls are dropped; a male
has one Y, so an H call on chrY is dropped.
Usage: consensus.py <out_dir> <name> <base=dir/prefix:method> <other=dir/prefix:method>... [island=<bp> confirm=dir/prefix:method gn=<geno.txt> gnskip=<a,b>] [sex=<chry.tsv>]
Checks: same strain set in every method; output not overlapping; the rule and the island step on known tables; every strain has a sex of male or female.
"""
import bisect, csv, glob, gzip, os, re, sys
from collections import defaultdict

OUT, NAME = sys.argv[1:3]
KEYS = ("island=", "confirm=", "gn=", "gnskip=", "sex=")
OPT = dict(a.split("=", 1) for a in sys.argv[3:] if a.startswith(KEYS))
ARMS = [(a.split("=")[0], *a.split("=")[1].split(":")) for a in sys.argv[3:] if not a.startswith(KEYS)]
SEXF = OPT.pop("sex", None)
if OPT and set(OPT) != {"island", "confirm", "gn", "gnskip"}:
    sys.exit(f"FATAL: island=, confirm=, gn= and gnskip= go together, got {sorted(OPT)}")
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


def islands(segs, minlen, confirmed):
    """segs: merged (chr, start, end, call); the shortest block flanked by one same other call takes it unless confirmed(chr, a, b, call, side call);
    merge, then the next shortest, until none is left to judge (all at once, a short block between two short islands swapped with them)"""
    out, n, kept = merge(list(segs)), defaultdict(int), set()
    while True:
        best = None
        for c in dict.fromkeys(x[0] for x in out):
            blocks = []   # [first index, last index, start, end, call], same-call segments joined across gaps
            for i in (i for i, x in enumerate(out) if x[0] == c):
                if blocks and blocks[-1][4] == out[i][3]:
                    blocks[-1][1], blocks[-1][3] = i, out[i][2]
                else:
                    blocks.append([i, i, out[i][1], out[i][2], out[i][3]])
            for k, (i0, i1, a, b, v) in enumerate(blocks):
                side = {blocks[j][4] for j in (k - 1, k + 1) if 0 <= j < len(blocks)}   # one side at a chromosome end
                f = side.pop() if len(side) == 1 else None
                if b - a + 1 < minlen and f not in (None, v) and (c, a, b, v) not in kept and (best is None or b - a < best[2] - best[1]):
                    best = (c, a, b, v, f, i0, i1)
        if best is None:
            return out, n
        c, a, b, v, f, i0, i1 = best
        why = confirmed(c, a, b, v, f)
        if why:
            n[f"{v} island kept, {why}"] += 1
            kept.add((c, a, b, v))
        else:
            n[f"{v} island to {f}"] += 1
            out = merge(out[:i0] + [x[:3] + (f,) for x in out[i0:i1 + 1]] + out[i1 + 1:])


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


T0 = [("1", 1, 9_999_999, "B"), ("1", 10_000_000, 10_099_999, "D"), ("1", 10_100_000, 20_000_000, "B"), ("1", 20_000_001, 20_100_000, "H")]
T1 = [("1", 1, 9_999_999, "B"), ("1", 10_000_000, 10_019_999, "H"), ("1", 10_020_000, 10_419_999, "B"), ("1", 10_420_000, 10_599_999, "H"), ("1", 10_600_000, 20_000_000, "B")]   # chrY of BXD73b: B between two short H islands
if islands(T0, 500000, lambda *a: None)[0] != [("1", 1, 20_100_000, "B")] or islands(T0, 500000, lambda *a: "test")[0] != T0 or \
        islands(T1, 500000, lambda *a: None)[0] != [("1", 1, 20_000_000, "B")]:
    sys.exit("FATAL: island step fails its known table")
if OPT:
    cp, cm = OPT["confirm"].rsplit(":", 1)
    CONF = strains(cp)
    GN, skip = defaultdict(lambda: defaultdict(list)), set(OPT["gnskip"].split(","))
    head = None
    for l in (gzip.open(OPT["gn"], "rt") if OPT["gn"].endswith(".gz") else open(OPT["gn"])):
        if l.startswith(("#", "@")):
            continue
        f = l.rstrip("\n").split("\t")
        if head is None:
            head = f
            if not skip <= set(head):
                sys.exit(f"FATAL: gnskip columns not in {OPT['gn']}: {sorted(skip - set(head))}")
            continue
        for j in range(4, len(f)):
            if f[j] in ("B", "D", "H") and head[j] not in skip:
                GN[head[j]]["chr" + f[0]].append((round(float(f[3]) * 1e6), f[j]))
    print(f"GN {OPT['gn']}: columns {len(GN)} (skipped {sorted(skip)}), B/D/H calls {sum(len(L) for d in GN.values() for L in d.values())}", file=sys.stderr)
S = [strains(p) for _, p, _ in ARMS]
common = sorted(set.intersection(*map(set, S)))
if any(set(s) != set(common) for s in S):
    sys.exit(f"FATAL: strain sets differ: {[len(s) for s in S]}")
SEX = {}
if SEXF:
    SEX = {r["strain"]: r["sex"] for r in csv.DictReader(open(SEXF), delimiter="\t")}
    bad = [s for s in common if SEX.get(s) not in ("male", "female")]
    if bad:
        sys.exit(f"FATAL: no male/female sex in {SEXF} for {bad}")
    print(f"sex {SEXF}: female {[s for s in common if SEX[s] == 'female']}", file=sys.stderr)
print(f"base {ARMS[0][0]}, others {', '.join(a for a, *_ in ARMS[1:])}; strains {len(common)}", file=sys.stderr)
NI = defaultdict(int)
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
    if OPT:
        G = read(CONF[s], cm) if s in CONF else {}
        M = GN.get(s.split("_")[0], {}) if "Cep290" not in s else {}
        def confirmed(c, a, b, v, f):
            bp, mk = defaultdict(int), defaultdict(int)
            for x, y, w in G.get(c, []):
                if y >= a and x <= b:
                    bp[w] += min(b, y) - max(a, x) + 1
            for p, w in M.get(c, []):
                mk[w] += a <= p <= b
            return cm if bp[v] > bp[f] else "GN" if mk[v] > mk[f] else None
        segs, n = islands(segs, int(OPT["island"]), confirmed)
        for k, v in n.items():
            NI[k] += v
    if SEX:
        k = [x for x in segs if x[0] == "chrY" and (SEX[s] == "female" or x[3] == "H")]
        if k:
            segs = [x for x in segs if x not in k]
            NI[f"chrY dropped ({SEX[s]})"] += sum(b - a + 1 for _, a, b, _ in k)
            print(f"{s} ({SEX[s]}): chrY dropped {len(k)} segments, {sum(b - a + 1 for _, a, b, _ in k)} bp", file=sys.stderr)
    for x, y in zip(segs, segs[1:]):
        if x[0] == y[0] and y[1] <= x[2]:
            sys.exit(f"FATAL: {s} overlap {x} {y}")
    with open(f"{OUT}/{NAME}.{s}.seg.tsv", "w") as o:
        o.write("method\tchr\tstart\tend\tcall\n"); o.writelines(f"{NAME}\t{c}\t{a}\t{b}\t{v}\n" for c, a, b, v in segs)
    if si % 20 == 0:
        print(f"{si + 1}/{len(common)} {s}: segments {len(segs)}, bp {sum(b - a + 1 for _, a, b, _ in segs)}", file=sys.stderr)
print(f"wrote {len(common)} files {OUT}/{NAME}.*.seg.tsv" + (f"; islands and chrY: " + ", ".join(f"{k} {v}" for k, v in sorted(NI.items())) if NI else ""), file=sys.stderr)
