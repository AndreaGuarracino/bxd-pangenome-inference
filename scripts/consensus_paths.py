"""Graph 3: the strains and the parents as paths of the founder graph, built from the final calls (user 2026-12-02/03: the corrected genotypes
of every strain and of the parents expressed as a variation graph). Per strain and chromosome copy: a B block follows the mhaESC walk, or the
mm10 walk (C57BL/6J) where mhaESC has no walk, on chrY, and in the intervals of bmm10= (founder_fix.py: where mhaESC carries another
haplotype or a base the C57BL/6J reads do not); a D block follows the DBA2J_fix walks (founder_fix.py: DBA2J with the DBA/2J bases of the
reads) when the graph has them, else DBA2J; an H block B on copy 1 and D on copy 2; where the calls make no call the path breaks, as an
assembly in contigs (user: rule a), except where the parents carry the same sequence (user 2026-12-03): between two blocks the path follows
the D walk over the edges that mm10 and B (mhaESC, or mm10 where B follows mm10) also take, and breaks at every bubble where they differ (the
call there is unknown; a piece of one node is dropped). Two copies on autosomes; one copy of chrX and chrY in a male (a second one only over an H call), no chrY in a female (sex from chry.tsv).
With parents=1, C57BL_6J (B everywhere) and DBA_2J (D everywhere), one copy, by the same rules.
Positions: founder walks are turned to the mm10 direction (by their anchors, the nodes they share with the mm10 walk of their chromosome; every
mm10 node is an anchor of the mm10 walk) and cut at anchors; a run of one founder over [a, b] (0-based) takes the walk steps from the anchor that
starts at or before a to the anchor that covers b and goes past it, or the next one when b falls in a bubble, or when b is the last base of a
node both parents share and the bubble after it is an indel (the two parents' and mm10's stretches to the next shared node differ in length:
its VCF position is b; a SNP or MNP after b has the VCF position b + 1 and belongs to the next block), each moved outward to the nearest anchor that the other parent
there also carries (a node both parents share, never an allele of a bubble), so a bubble at a block edge is traversed whole and the next one is
not touched (user 2026-12-02: the matrix carries every marker); without such a node within 1000 anchors, the first anchor >= a and the last
<= b; contigs that overlap are cut once per chromosome, the same for every path; two runs that touch (a B block next to a D block, a mhaESC stretch next to a mm10 one), or whose anchors overlap, are joined at the first
node at or after the boundary that both walks carry, so the path switches walk inside the graph.
Streams the founder GFA (W or P lines) from stdin, writes it to stdout with one P line per path fragment, named strain#haplotype#chromosome[start-end]
(start = mm10 position of the first anchor, end = start + path length).
Usage: consensus_paths.py <calls dir/prefix> <chry.tsv> <strains.txt> [bmm10=<bed>] [parents=1] [chroms=chr1,...] [only_walks] < founders.gfa > out.gfa
Checks: every strain has a calls file and a sex; every founder walk has anchors on one chromosome; at least one fragment; logged: bp per call,
fragments, joins and breaks.
"""
import bisect, collections, csv, re, sys, time
from array import array

PRE, CHRY, STR = sys.argv[1:4]
OPT = dict(a.split("=", 1) if "=" in a else (a, "1") for a in sys.argv[4:])
log = lambda m: print(f"{time.strftime('%F %T')} {m}", file=sys.stderr, flush=True)
strains = [l.strip() for l in open(STR) if l.strip()]
SEX = {r["strain"]: r["sex"] for r in csv.DictReader(open(CHRY), delimiter="\t")}
bad = [s for s in strains if SEX.get(s) not in ("male", "female")]
if bad:
    sys.exit(f"FATAL: no sex for {bad}")
CONS = {}
for s in strains:
    d = collections.defaultdict(list)
    for l in list(open(f"{PRE}.{s}.seg.tsv"))[1:]:
        _, c, a, b, v = l.rstrip("\n").split("\t")
        d[c].append((int(a) - 1, int(b) - 1, v))   # 1-based blocks to the 0-based positions of the GFA walks
    CONS[s] = {c: sorted(L) for c, L in d.items()}
ONLY = set(OPT["chroms"].split(",")) if "chroms" in OPT else None
BMM = collections.defaultdict(list)
if "bmm10" in OPT:
    for l in open(OPT["bmm10"]):
        c, a, b = l.split("\t")[:3]; BMM[c].append((int(a), int(b) - 1))
log(f"strains {len(strains)}; chroms {sorted(ONLY) if ONLY else 'all'}; B from mm10 intervals {sum(map(len, BMM.values()))}")
STEP = re.compile(r"([<>])(\d+)")
PNAME = re.compile(r"^([^#]+)#([^#]+)#([^\[]+)(?:\[(\d+)(?:-\d+)?\])?$")
ln = array("I")
mm10 = {}        # chrom -> [steps, positions]
walks = []       # (sample, [(orient, node)])
out = sys.stdout
for l in sys.stdin:
    t = l[0]
    if t == "S":
        _, i, s = l.split("\t", 3)[:3]; i = int(i)
        if i >= len(ln):
            ln.extend([0] * (i + 1 - len(ln)))
        ln[i] = len(s.rstrip("\n"))
    elif t in "WP":   # founder walks as W lines, or P lines named sample#haplotype#contig[start-end] (founder_fix.py, odgi)
        f = l.rstrip("\n").split("\t")
        if t == "P":
            x = PNAME.match(f[1])
            if not x:
                sys.exit(f"FATAL: P line name not sample#haplotype#contig[start-end]: {f[1]}")
            steps = [(">" if y[-1] == "+" else "<", int(y[:-1])) for y in f[2].split(",")]
            f = ["W", x[1], x[2], x[3], x[4] or "0"]
        else:
            steps = [(o, int(n)) for o, n in STEP.findall(f[6])]
        if f[1] == "mm10":
            p = int(f[4]); S, P = mm10.setdefault(f[3], [[], []])
            for o, m in steps:
                S.append((o, m)); P.append(p); p += ln[m]
        elif f[1] != "mm10":
            walks.append((f[1], steps))
    if "only_walks" not in OPT:
        out.write(l)
DF = "DBA2J_fix" if any(x == "DBA2J_fix" for x, _ in walks) else "DBA2J"
BNS = {x for x, _ in walks} - {"DBA2J", "DBA2J_fix"}   # the B founder: the one walk sample besides mm10 and DBA2J (mhaESC in mcdef, C57BL6J_T2T in the 2026-12-04 graph)
if len(BNS) > 1 or "DBA2J" not in {x for x, _ in walks}:
    sys.exit(f"FATAL: founder walk samples {sorted({x for x, _ in walks})}: need DBA2J and at most one B founder besides mm10")
BN = BNS.pop() if BNS else "no B founder walk"   # none on a chromosome the B assembly lacks (Keane: chrX, chrY, chrM): B follows mm10 there, through the no-B-walk intervals below
walks = [w for w in walks if w[0] in (BN, DF)]
log(f"nodes {len(ln) - 1}; mm10 chromosomes {len(mm10)}; founder walks {len(walks)}; B founder {BN}; D founder {DF}")
POS = {}   # node -> (chrom, mm10 position)
MCNT = collections.Counter(m for S, P in mm10.values() for o, m in S)
for c, (S, P) in mm10.items():
    for (o, m), p in zip(S, P):
        POS.setdefault(m, (c, p))
UNI = {m for m, k in MCNT.items() if k == 1}   # anchors only on nodes the mm10 walks visit once (a PGGB graph has loops: a node visited twice has no single position)
log(f"mm10 nodes visited more than once (not anchors): {len(MCNT) - len(UNI)}")
# founder walks in the mm10 direction, with anchors: per founder and chromosome, a list of (steps, anchor step indices, anchor positions)
FW = collections.defaultdict(list)
for c, (S, P) in mm10.items():
    FW[("mm10", c)].append((S, list(range(len(S))), P))
for smp, steps in walks:
    wc = collections.Counter(m for o, m in steps)
    an = [(k, POS[m]) for k, (o, m) in enumerate(steps) if m in UNI and wc[m] == 1]   # and that this walk visits once
    if not an:
        continue
    c = collections.Counter(x for _, (x, _) in an).most_common(1)[0][0]
    an = [(k, p) for k, (x, p) in an if x == c]
    if an[-1][1] < an[0][1]:   # reverse: flip the walk to the mm10 direction
        steps = [("<" if o == ">" else ">", m) for o, m in reversed(steps)]
        an = [(len(steps) - 1 - k, p) for k, p in reversed(an)]
    FW[(smp, c)].append((steps, [k for k, _ in an], [p for _, p in an]))
SH = bytearray(len(ln))   # per node: 1 on a mhaESC walk, 2 on a D walk, 4 on the mm10 walk
for smp, steps in walks:
    for o, m in steps:
        SH[m] |= 1 if smp == BN else 2
for S, P in mm10.values():
    for o, m in S:
        SH[m] |= 4
for c in mm10:   # B from mm10 also where mhaESC has no walk (chrY among them): the complement of the mhaESC anchor spans
    cov = sorted((ps[0], ps[-1] + ln[st[ks[-1]][1]] - 1) for st, ks, ps in FW.get((BN, c), []))
    e = 0; end = mm10[c][1][-1] + ln[mm10[c][0][-1][1]] - 1
    for a, b in cov + [(end + 1, end + 1)]:
        if a > e:
            BMM[c].append((e, a - 1))
        e = max(e, b + 1)
for c in BMM:
    BMM[c] = sorted(BMM[c])
log("founder walks with anchors: " + ", ".join(f"{k[0]}:{k[1]} {len(v)}" for k, v in sorted(FW.items()) if k[0] != "mm10" and (ONLY is None or k[1] in ONLY)))
log(f"B from mm10 bp (bmm10= and no {BN} walk): {sum(b - a + 1 for c, L in BMM.items() if ONLY is None or c in ONLY for a, b in L)}")


def bound(steps, ks, i, d, bit):   # from anchor index i, step by d to the first anchor whose node the other parent there carries (None within 1000)
    for x in range(i, i + 1000 * d, d):
        if not 0 <= x < len(ks):
            return None
        if SH[steps[ks[x]][1]] & bit:
            return x
    return None


def oidx(F, c):   # node -> (walk, step) of founder F on chromosome c, every step
    if (F, c) not in OIX:
        OIX[(F, c)] = {m: (w, k) for w, (st, ks, ps) in enumerate(FW.get((F, c), [])) for k, (o, m) in enumerate(st)}
    return OIX[(F, c)]


def indel_after(F, OF, c, steps, ks, ps, j0, bit):   # the bubble after anchor j0 (a node both parents share): an indel?
    k2 = bound(steps, ks, j0 + 1, 1, bit)
    if k2 is None:
        return True
    m1, m2 = steps[ks[j0]][1], steps[ks[k2]][1]
    g = ps[k2] - (ps[j0] + ln[m1])
    t = sum(ln[m] for _, m in steps[ks[j0] + 1:ks[k2]])
    X = oidx(OF, c); x1, x2 = X.get(m1), X.get(m2)
    if not x1 or not x2 or x1[0] != x2[0]:
        return True
    st = FW[(OF, c)][x1[0]][0]; lo, hi = sorted((x1[1], x2[1]))
    return not (t == g == sum(ln[m] for _, m in st[lo + 1:hi]))


def tile(F, c):   # one contig order per founder and chromosome, the same for every strain and parent: the walk with most anchors first, the others trimmed to what is not covered
    if (F, c) not in TILE:
        keep = []
        for w, (steps, ks, ps) in sorted(enumerate(FW.get((F, c), [])), key=lambda x: (-len(x[1][1]), x[0])):
            parts = [(ps[0], ps[-1])]
            for q0, q1, _ in keep:
                parts = [y for x0, x1 in parts for y in ((x0, min(x1, q0 - 1)), (max(x0, q1 + 1), x1)) if y[0] <= y[1]]
            if parts != [(ps[0], ps[-1])]:
                n["overlapping contigs trimmed or covered"] += 1
            for x0, x1 in parts:
                i, j = bisect.bisect_left(ps, x0), bisect.bisect_right(ps, x1) - 1
                if i <= j and ks[i] <= ks[j]:
                    keep.append((ps[i], ps[j], w))
        TILE[(F, c)] = sorted(keep)
    return TILE[(F, c)]


def piece(F, c, a, b, bit, OF):   # the walk pieces of founder F on chromosome c around [a, b] (see the header), OF the other parent there; contigs as tile()
    out = []
    for x0, x1, w in tile(F, c):
        if x1 + ln[FW[(F, c)][w][0][FW[(F, c)][w][1][-1]][1]] - 1 < a or x0 > b:
            continue
        steps, ks, ps = FW[(F, c)][w]
        lo, hi = bisect.bisect_left(ps, x0), bisect.bisect_right(ps, x1) - 1
        i, j = lo, hi
        if a > x0:   # the run starts inside this contig piece: from the anchor at or before a, out to a node the other parent shares
            i = bound(steps, ks, max(bisect.bisect_right(ps, a) - 1, 0), -1, bit)
            if i is None:
                i = bisect.bisect_left(ps, a); n["run starts without a shared node"] += 1
        if b < x1:
            j0 = bisect.bisect_right(ps, b) - 1
            e0 = ps[j0] + ln[steps[ks[j0]][1]] - 1 if j0 >= 0 else -1
            j1 = j0 if e0 > b or (e0 == b and SH[steps[ks[j0]][1]] & bit and not indel_after(F, OF, c, steps, ks, ps, j0, bit)) else j0 + 1
            j = bound(steps, ks, j1, 1, bit)
            if j is None:
                j = max(j0, 0); n["run ends without a shared node"] += 1
        i, j = max(i, lo), min(j, hi)
        if i <= j and ps[i] <= b and ps[j] + ln[steps[ks[j]][1]] - 1 >= a and ks[i] <= ks[j]:
            out.append((ps[i], ps[j], w, ks[i], ks[j]))
    return sorted(out)


def joint(K1, w1, j1, K2, w2, i2, a):   # the first anchor node of w2 from its step i2 that w1 carries at or after its step j1 (the nearest such step, within 10000): (k1, k2)
    s1, k1s, p1s = FW[K1][w1]; s2, k2s, p2s = FW[K2][w2]
    if (K1, w1) not in IDX:
        d = collections.defaultdict(list)
        for k in k1s:
            d[s1[k][1]].append(k)
        IDX[(K1, w1)] = d
    d = IDX[(K1, w1)]
    for x in range(bisect.bisect_left(k2s, i2), len(k2s)):
        k2 = k2s[x]; L = d.get(s2[k2][1])
        if L:
            y = bisect.bisect_left(L, j1)
            if y < len(L) and L[y] - j1 <= 10000:
                return L[y], k2
        if p2s[x] > a + 1000000:
            break
    return None


def inmm(c, a, b):   # [a, b] cut into stretches that follow mhaESC or mm10 for B
    out, L = [], BMM.get(c, [])
    for x, y in L[max(bisect.bisect_right(L, (a, a)) - 1, 0):]:
        if x > b:
            break
        if y < a:
            continue
        if x > a:
            out.append((BN, a, x - 1))
        out.append(("mm10", max(a, x), min(b, y))); a = min(b, y) + 1
        if a > b:
            return out
    return out + [(BN, a, b)] if a <= b else out


def runs(segs, copy, c, fill):   # the blocks of one copy as runs of one walk: (call, founder, a, b); H gives B on copy 1, D on copy 2; with fill, the gaps between blocks as S runs
    R = []
    for a, b, v in segs:
        v = v if v != "H" else ("B" if copy == 1 else "D")
        if R and R[-1][0] == v and a <= R[-1][2] + 1:
            R[-1][2] = b
        else:
            if fill and R and a > R[-1][2] + 1:
                R.append(["S", R[-1][2] + 1, a - 1])
            R.append([v, a, b])
    return [(v, F, x, y) for v, a, b in R for F, x, y in (inmm(c, a, b) if v == "B" else [("gap" if v == "S" else DF, a, b)])]


def keep(c, w):   # per edge of the D walk w on chromosome c: 1 when mm10 and B (mhaESC, or mm10 in the B-from-mm10 intervals) take it too
    if (c, w) not in KEEP:
        E = lambda st: {(st[k][1], st[k][0], st[k + 1][1], st[k + 1][0]) for k in range(len(st) - 1)}
        if c not in EDG:
            U = []
            for x, y in BMM.get(c, []):
                if U and x <= U[-1][1] + 1:
                    U[-1][1] = max(U[-1][1], y)
                else:
                    U.append([x, y])
            EDG[c] = (E(mm10[c][0]), set().union(*(E(st) for st, _, _ in FW.get((BN, c), []))), [x for x, _ in U], [y for _, y in U])
        EM, EH, U0, U1 = EDG[c]; st = FW[(DF, c)][w][0]; kp = bytearray(len(st) - 1)
        for k in range(len(st) - 1):
            e = (st[k][1], st[k][0], st[k + 1][1], st[k + 1][0])
            if e in EM and st[k][1] in UNI and st[k + 1][1] in UNI:   # a gap piece only over nodes with one mm10 position
                i = bisect.bisect_right(U0, POS[st[k][1]][1]) - 1
                kp[k] = e in EH or (i >= 0 and POS[st[k][1]][1] <= U1[i])
        KEEP[(c, w)] = kp
    return KEEP[(c, w)]


def split(P, c):   # the D walk pieces of a gap cut at every edge the parents do not share; pieces of one node dropped
    out = []
    for p0, p1, K, w, i, j in P:
        kp = keep(c, w); st = FW[K][w][0]; x = i
        while x < j:
            e = kp.find(0, x, j)
            e = j if e < 0 else e
            if e > x:
                out.append((POS[st[x][1]][1], POS[st[e][1]][1], K, w, x, e)); n["gap bp kept"] += POS[st[e][1]][1] + ln[st[e][1]] - POS[st[x][1]][1]
            else:
                n["gap one-node pieces dropped"] += 1
            x = e + 1
    return out


IDX, OIX, TILE, KEEP, EDG = {}, {}, {}, {}, {}
for c in mm10:
    if (DF, c) in FW:
        FW[("gap", c)] = FW[(DF, c)]
n = collections.Counter()
paths = [(s, CONS[s], SEX[s]) for s in strains]
if "parents" in OPT:
    for s, v in (("C57BL_6J", "B"), ("DBA_2J", "D")):
        paths.append((s, {c: [(0, P[-1] + ln[S[-1][1]] - 1, v)] for c, (S, P) in mm10.items() if re.fullmatch(r"chr([0-9]+|X|Y|M)", c)}, "parent"))
for s, CS, sex in paths:
    for c, segs in CS.items():
        if (ONLY and c not in ONLY) or c not in mm10:
            continue
        if c == "chrY" and sex == "female":
            n["female chrY blocks skipped"] += 1
            continue
        copies = (1,) if sex == "parent" or (c in ("chrX", "chrY", "chrM") and sex == "male") else (1, 2)
        hseg = [x for x in segs if x[2] == "H"] if copies == (1,) and sex == "male" else []   # a male H call: a second copy over it
        for cp in copies + ((2,) if hseg else ()):
            use = hseg if cp not in copies else segs
            frags = []   # [start position, [(founder key, walk, i, j), ...]]
            prev = None
            for v, F, a, b in runs(use, cp, c, cp in copies):
                OF = DF if v == "B" else inmm(c, b, b)[0][0]   # the other parent at the end of the run
                bit = 2 if v == "B" else (4 if OF == "mm10" else 1)
                P = [(p0, p1, (F, c), w, i, j) for p0, p1, w, i, j in piece(F, c, a, b, bit, OF)]
                if F == BN:   # the stretches of a B run that no chosen mhaESC piece covers follow mm10
                    e, G = a, []
                    for p0, p1, K, w, i, j in P:
                        if p0 > e:
                            G.append((e, p0 - 1))
                        e = max(e, p1 + ln[FW[K][w][0][j][1]])   # to the end of the last node
                    if e <= b:
                        G.append((e, b))
                    for x, y in G:
                        P += [(p0, p1, ("mm10", c), w, i, j) for p0, p1, w, i, j in piece("mm10", c, x, y, bit, OF)]
                        n[f"bp B mm10 (no chosen {BN} piece)"] += y - x + 1
                    P.sort()
                if v == "S":
                    P = split(P, c)
                if not P:
                    n["runs without a founder walk"] += 1; prev = None
                    continue
                for q, (p0, p1, K2, w2, i2, j2) in enumerate(P):   # each piece joins the path so far at a shared node when they touch
                    touch = prev is not None and ((q == 0 and prev + 1 >= a) or p0 <= pend)
                    J = None
                    if touch and frags:
                        K1, w1, i1, j1 = frags[-1][1][-1]
                        J = joint(K1, w1, j1, K2, w2, i2, max(a, p0))
                        if J and ((K2[0] == "gap" and J[0] != j1) or (K1[0] == "gap" and keep(c, w1).find(0, j1, J[0]) >= 0)):
                            J = None; n["gap joins refused (a bubble between)"] += 1   # a block never extends into a gap, a gap piece only over shared edges
                        if J and J[1] <= j2:
                            frags[-1][1][-1] = (K1, w1, i1, J[0]); frags[-1][1].append((K2, w2, J[1] + 1, j2)); n["switches joined"] += 1
                        else:
                            J = None; n["switches without a shared node (break)"] += 1
                    if J is None:
                        frags.append([p0, [(K2, w2, i2, j2)]])
                    prev, pend = b, p1
                n[f"bp {v} {F}"] += b - a + 1
            FR = sorted(((p, [x for K, w, i, j in parts for x in FW[K][w][0][i:j + 1]]) for p, parts in frags), key=lambda f: (f[0], -len(f[1])))
            kept, used = [], set()   # fragments may overlap (a piece runs on to a node the other parent shares); two from the same mm10 position would share a name: the shorter
            for p, st in FR:         # one then starts at its next node with one mm10 position (a founder walk without anchors over a long stretch, e.g. DBA2J chr7 105.19-106.42 Mb)
                while p in used:
                    k = next((k for k, (_, m) in enumerate(st) if m in UNI and POS[m][1] > p), None)
                    n["fragments sharing a start with a longer one, moved to their next anchor"] += 1
                    if k is None:
                        n["fragments sharing a start, no later anchor: dropped"] += 1; n["fragments sharing a start, dropped bp"] += sum(ln[m] for _, m in st); st = None
                        break
                    n["fragments sharing a start, bp before the next anchor"] += sum(ln[m] for _, m in st[:k]); st = st[k:]; p = POS[st[0][1]][1]
                if st is not None:
                    used.add(p); kept.append((p, st))
            for p, st in kept:
                L = sum(ln[m] for _, m in st)
                out.write(f"P\t{s}#{cp}#{c}[{p}-{p + L}]\t" + ",".join(f"{m}{'+' if o == '>' else '-'}" for o, m in st) + "\t*\n")
                n["fragments"] += 1; n["fragment bp"] += L
log("; ".join(f"{k} {v}" for k, v in sorted(n.items())))
if n["fragments"] == 0:
    sys.exit("FATAL: no strain fragment written")
