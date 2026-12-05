"""Founder sequence fixes (user 2026-12-03: a graph that reflects corrected GN, corrected GATK and the corrected genotypes of every strain and
of the parents). At every GATK founder SNP (C57BL/6J 0/0, DBA/2J 1/1, PASS; REF = mm10 = C57BL/6J base, ALT = DBA/2J base) that segregates
in the BXD (the strain GATK genotype follows the final-call parent in >= 95% of >= 20 strains with a call), the base each founder walk carries at
that mm10 position, read through its anchors (the nodes it shares with the mm10 walk; between two anchors, a walk stretch as long as the mm10
stretch maps base by base, else the site is 'complex' and left alone), on every walk that reads it (contigs overlap):
  mhaESC (B): a base other than REF puts the site on the B-from-mm10 list; per <W> bp window, when >= <F> of the sites read on mhaESC are
    wrong, the whole window goes there (mhaESC carries another haplotype there: its indels and SVs too), a single site with 50 bp on each side
    (the whole bubble that holds it: one bubble cannot follow two walks); out BED: mm10 intervals where the
    B paths follow mm10 (consensus_paths.py bmm10=);
  DBA2J (D): a base other than ALT gets a new 1 bp node with ALT; the node holding the site is cut at that base (every walk spells the same
    sequence through the pieces) and a copy of each DBA2J walk, sample DBA2J_fix, goes through the new nodes; mm10, mhaESC and the DBA2J
    walks keep their sequence.
B from the population (David Ashbrook, meeting 2026-12-04: define B and D from the BXD strains and see which of the three parents they match;
keep all three parental choices in the graph): between two consecutive anchors of a mhaESC walk where mhaESC alone differs (its steps differ
from mm10's while DBA2J takes mm10's) and no strain of the GATK joint calls carries it (b6alt.bed: C57BL/6J homozygous non-reference in either
library), the B paths follow mm10 there too (out BED, 50 bp on each side); the mhaESC walk keeps its sequence. 98.9% of the 85,242 autosome
SNP rows of that kind had no GATK record or C57BL/6J 0/0 (2026-12-04).
Usage: founder_fix.py <founders.gfa> <founder.vcf.gz[,...]> <sites_dir (sites.chrN.tsv.gz)> <final dir/prefix> <names.txt> <W> <F>
       <b6alt.bed[.gz]> <out.gfa> <out_bmm10.bed> <out_sites.tsv.gz> [chroms=chr19,...]
  out.gfa: every walk as a P line (sample#haplotype#contig, [start-end] when it does not start at 0)
Checks: every cut node spells its old sequence through its pieces; every DBA2J_fix walk has the length of its DBA2J walk and differs from it at
as many bases as it has fixed sites; counts logged per founder and outcome.
"""
import bisect, collections, gzip, re, sys, time
from array import array
import numpy as np

GFA, VCFS, SD, FP, NM, W, FR, B6F, OUT, BED, OST = sys.argv[1:12]
W, FR = int(W), float(FR)
OPT = dict(a.split("=", 1) for a in sys.argv[12:])
ONLY = set(OPT["chroms"].split(",")) if "chroms" in OPT else None
log = lambda m: print(f"{time.strftime('%F %T')} {m}", file=sys.stderr, flush=True)
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
n = collections.Counter()


def strain_of(s):   # GATK sample -> GN strain name (as gatk_seg.py)
    x = re.sub(r"^4512-JFI-\d+_", "", s).replace("_phased_possorted_bam", "")
    if "Tlr4" in x or x.startswith(("C57BL", "DBA")):
        return None
    if "Cep290" in x:
        return "BXD24_Cep290"
    return "BXD128a" if s.startswith("4512-JFI-0457_") else re.sub(r"^BXD0*", "BXD", x.split("_")[0])


# GATK founder SNPs and their bases
AL = {}
for v in VCFS.split(","):
    for l in gzip.open(v, "rt"):
        if l[0] == "#":
            continue
        c, p, _, r, a = l.split("\t", 5)[:5]
        if (ONLY is None or c in ONLY) and len(r) == len(a) == 1:
            AL[(c, int(p))] = (r, a)
log(f"GATK founder SNPs {len(AL)}")
# segregation in the BXD: GATK strain genotype against the final-call parent
NAME = {}
for l in open(NM):
    x = l.strip(); NAME["BXD24_Cep290" if "Cep290" in x else re.sub(r"^BXD0*", "BXD", x.split("_")[0])] = x
FC = {}
for k, x in NAME.items():
    d = collections.defaultdict(list)
    for l in list(open(f"{FP}.{x}.seg.tsv"))[1:]:
        _, c, a, b, v = l.rstrip("\n").split("\t"); d[c].append((int(a), int(b), v))
    FC[k] = {c: (L, [y[0] for y in L]) for c, L in ((c, sorted(L)) for c, L in d.items())}
GT = {"0/0": "B", "1/1": "D", "0|0": "B", "1|1": "D"}
REAL = set()
for c in sorted({c for c, _ in AL}):
    f = gzip.open(f"{SD}/sites.{c}.tsv.gz", "rt"); H = f.readline().rstrip("\n").split("\t")
    cols = [(j, strain_of(h)) for j, h in enumerate(H) if j >= 2 and strain_of(h) in FC]
    for l in f:
        x = l.rstrip("\n").split("\t"); p = int(x[1])
        if (c, p) not in AL:
            continue
        a = t = 0
        for j, k in cols:
            g = GT.get(x[j])
            if g:
                L, st = FC[k].get(c, ([], [])); i = bisect.bisect_right(st, p) - 1
                v = L[i][2] if i >= 0 and L[i][1] >= p else None
                if v in ("B", "D"):
                    t += 1; a += g == v
        k = "segregates" if t >= 20 and a >= .95 * t else "fewer than 20 strains with a call" if t < 20 else "does not segregate"
        n[f"GATK SNP {k}"] += 1
        if k == "segregates":
            REAL.add((c, p))
log("; ".join(f"{k} {v}" for k, v in sorted(n.items())))
# the graph: node sequences, the mm10 walk positions, the founder walks
SEQ = {}; ln = array("I"); mm10 = {}; FW = collections.defaultdict(list); RAW = []
STEP = re.compile(r"([<>])(\d+)")
for l in open(GFA):
    if l[0] == "S":
        _, i, s = l.rstrip("\n").split("\t")[:3]; i = int(i)
        if i >= len(ln):
            ln.extend([0] * (i + 1 - len(ln)))
        ln[i] = len(s); SEQ[i] = s
    elif l[0] == "W":
        f = l.rstrip("\n").split("\t"); st = [(o, int(m)) for o, m in STEP.findall(f[6])]
        if f[1] == "mm10":
            p = int(f[4]); L = mm10.setdefault(f[3], [])
            for o, m in st:
                L.append((m, p)); p += ln[m]
        else:
            RAW.append((f, st))
MAXID = len(ln) - 1
BNS = {f[1] for f, _ in RAW} - {"DBA2J"}   # the B founder: the one walk sample besides mm10 and DBA2J (mhaESC in mcdef, C57BL6J_T2T in the 2026-12-04 graph)
if len(BNS) != 1 or "DBA2J" not in {f[1] for f, _ in RAW}:
    sys.exit(f"FATAL: founder walk samples {sorted({f[1] for f, _ in RAW})}: need DBA2J and exactly one B founder besides mm10")
BN = BNS.pop()
log(f"B founder {BN}")
POS, MI = {}, {}   # node -> (chrom, mm10 position); node -> index in the mm10 walk
for c, L in mm10.items():
    for i, (m, p) in enumerate(L):
        POS.setdefault(m, (c, p)); MI.setdefault(m, i)
MCNT = collections.Counter(m for L in mm10.values() for m, _ in L)
UNI = {m for m, k in MCNT.items() if k == 1}   # nodes the mm10 walks visit once: the only anchors (a PGGB graph has loops)
log(f"mm10 nodes visited more than once (not anchors): {len(MCNT) - len(UNI)}")
for w, (f, st) in enumerate(RAW):   # walks in the mm10 direction, with their anchors
    wc = collections.Counter(m for o, m in st)
    an = [(k, POS[m]) for k, (o, m) in enumerate(st) if m in UNI and wc[m] == 1]   # anchors on nodes the mm10 walks and this walk visit once (a PGGB graph has loops)
    if not an:
        continue
    c = collections.Counter(x for _, (x, _) in an).most_common(1)[0][0]
    an = [(k, p) for k, (x, p) in an if x == c]
    flip = an[-1][1] < an[0][1]
    s2 = [("<" if o == ">" else ">", m) for o, m in reversed(st)] if flip else st
    an = [(len(st) - 1 - k, p) for k, p in reversed(an)] if flip else an
    FW[(f[1], c)].append((w, flip, s2, [k for k, _ in an], [p for _, p in an]))
log(f"nodes {MAXID}; founder walks {len(RAW)}; with anchors " + ", ".join(f"{k} {sum(len(v) for (F, _), v in FW.items() if F == k)}" for k in (BN, "DBA2J")))


def base_at(F, c, p0):   # every founder walk reading 0-based mm10 p0 on F (contigs may overlap): [(base, walk, step, node, offset in the node, orientation)]
    out = []
    for w, flip, s2, ks, ps in FW.get((F, c), []):
        if not ps[0] <= p0 <= ps[-1] + ln[s2[ks[-1]][1]] - 1:
            continue
        i = bisect.bisect_right(ps, p0) - 1
        o, m = s2[ks[i]]
        if p0 <= ps[i] + ln[m] - 1:
            if o == ">":
                out.append((SEQ[m][p0 - ps[i]].upper(), w, ks[i], m, p0 - ps[i], o))
            continue
        if i + 1 >= len(ks):
            continue
        g0, g1 = ps[i] + ln[m], ps[i + 1]   # the mm10 stretch between the anchors, and the walk steps between them
        mid = range(ks[i] + 1, ks[i + 1])
        if sum(ln[s2[k][1]] for k in mid) != g1 - g0:
            continue
        d = p0 - g0
        for k in mid:
            o, m = s2[k]
            if d < ln[m]:
                q = d if o == ">" else ln[m] - 1 - d
                b = SEQ[m][q].upper()
                out.append(((b if o == ">" else b.translate(COMP)), w, k, m, q, o))
                break
            d -= ln[m]
    return out


# read every site on both founders
FIX = collections.defaultdict(list)   # node -> [(seq offset, ALT in the node's forward strand, walk, step in the mm10 direction)]
BW = collections.defaultdict(lambda: [0, 0]); BS = []
with gzip.open(OST, "wt") as o:
    o.write(f"chr\tpos\tref\talt\tsegregates\t{BN}\tDBA2J\taction\n")
    for (c, p), (r, a) in sorted(AL.items()):
        rb, rd = base_at(BN, c, p - 1), base_at("DBA2J", c, p - 1)
        act = []
        bad_b = any(x[0] != r for x in rb)
        if (c, p) in REAL:
            if rb:
                BW[(c, (p - 1) // W)][0] += 1
                if bad_b:
                    BW[(c, (p - 1) // W)][1] += 1; BS.append((c, p)); act.append("B_mm10")
            n[f"{BN} " + ("not read (no walk or complex)" if not rb else "wrong" if bad_b else "right")] += 1
            n["DBA2J " + ("not read (no walk or complex)" if not rd else "wrong" if any(x[0] != a for x in rd) else "right")] += 1
            for base, w, k, m, q, oo in rd:
                if base != a:
                    FIX[m].append((q, a if oo == ">" else a.translate(COMP), w, k)); act.append("D_node")
        o.write(f"{c}\t{p}\t{r}\t{a}\t{int((c, p) in REAL)}\t{''.join(sorted({x[0] for x in rb})) or '.'}\t{''.join(sorted({x[0] for x in rd})) or '.'}\t{','.join(sorted(set(act))) or '.'}\n")
log("; ".join(f"{k} {v}" for k, v in sorted(n.items()) if k.startswith((BN, "DBA2J"))))
# B from mm10: windows where mhaESC is wrong at >= FR of the sites read, and the single sites outside them
WIN = {k for k, (t, x) in BW.items() if x >= FR * t and x >= 3}
iv = collections.defaultdict(list)
for c, i in WIN:
    iv[c].append((i * W, i * W + W))
for c, p in BS:
    if (c, (p - 1) // W) not in WIN:
        iv[c].append((max(p - 51, 0), p + 50))
# B from the population: stretches where mhaESC alone differs and no strain carries it
B6 = collections.defaultdict(list)
for l in (gzip.open(B6F, "rt") if B6F.endswith(".gz") else open(B6F)):
    c, a, b = l.split("\t")[:3]; B6[c].append((int(a), int(b)))
for L in B6.values():
    L.sort()
ML = max((b - a for L in B6.values() for a, b in L), default=0)
b6hit = lambda c, x, y: any(B6[c][j][1] > x for j in range(bisect.bisect_left(B6[c], (x - ML, 0)), bisect.bisect_left(B6[c], (y, 0))))
DA = {}   # forward DBA2J anchor node -> (its walk steps, step)
for (F, c), v in FW.items():
    if F == "DBA2J":
        for w, flip, s2, ks, ps in v:
            for k in ks:
                if s2[k][0] == ">":
                    DA.setdefault(s2[k][1], (s2, k))
for (F, c), v in FW.items():
    if F != BN or (ONLY and c not in ONLY):
        continue
    M = mm10[c]
    for w, flip, s2, ks, ps in v:
        for x in range(len(ks) - 1):
            k1, k2 = ks[x], ks[x + 1]; (o1, a), (o2, b) = s2[k1], s2[k2]
            if o1 != ">" or o2 != ">" or POS[a][0] != c or POS[b][0] != c or MI[a] >= MI[b]:
                continue
            mid = [(">", m) for m, _ in M[MI[a] + 1:MI[b]]]
            if s2[k1 + 1:k2] == mid:
                continue
            da, db = DA.get(a), DA.get(b)
            if not (da and db and da[0] is db[0] and da[1] < db[1] and da[0][da[1] + 1:db[1]] == mid):
                n[f"{BN} differs, DBA2J too or no DBA2J walk: B follows {BN}"] += 1; continue
            g0, g1 = ps[x] + ln[a], ps[x + 1]   # the mm10 stretch between the anchors (0-based, end excluded)
            if b6hit(c, g0 - 1, g1 + 1):
                n[f"{BN} alone differs, a strain carries it (GATK): B follows {BN}"] += 1; continue
            n[f"{BN} alone differs, no strain carries it: B follows mm10"] += 1
            iv[c].append((max(g0 - 51, 0), g1 + 50))
log("; ".join(f"{k} {v}" for k, v in sorted(n.items()) if k.startswith(BN + " ")))
with open(BED, "w") as o:
    for c in sorted(iv):
        m = []
        for a, b in sorted(iv[c]):
            if m and a <= m[-1][1]:
                m[-1][1] = max(m[-1][1], b)
            else:
                m.append([a, b])
        o.writelines(f"{c}\t{a}\t{b}\n" for a, b in m)
log(f"B from mm10: windows {len(WIN)} ({sum(x for k, (t, x) in BW.items() if k in WIN)} wrong sites), single sites {sum(1 for c, p in BS if (c, (p - 1) // W) not in WIN)}")
# cut the nodes and make the new ALT nodes
PIECES, NEW = {}, {}   # node -> [(start, end, id)]; (node, offset) -> new ALT node id
nid = MAXID
for m, L in FIX.items():
    cuts = sorted({0, ln[m]} | {q for q, *_ in L} | {q + 1 for q, *_ in L})
    P = []
    for a, b in zip(cuts, cuts[1:]):
        P.append((a, b, m if not P else nid + 1))
        if len(P) > 1:
            nid += 1
    PIECES[m] = P
    if "".join(SEQ[m][a:b] for a, b, _ in P) != SEQ[m]:
        sys.exit(f"FATAL: node {m}: the pieces do not spell it")
    for q, alt, *_ in L:
        if (m, q) not in NEW:
            nid += 1; NEW[(m, q)] = (nid, alt)
log(f"nodes cut {len(PIECES)}; new pieces {sum(len(P) - 1 for P in PIECES.values())}; new ALT nodes {len(NEW)}; last node id {nid}")


def expand(st, fixed=None):   # steps with cut nodes spelled as their pieces; fixed: {(node, offset)} replaced by the ALT nodes
    out = []
    for o, m in st:
        if m not in PIECES:
            out.append((o, m)); continue
        P = PIECES[m] if o == ">" else PIECES[m][::-1]
        out += [(o, NEW[(m, a)][0] if fixed is not None and (m, a) in fixed and b == a + 1 else x) for a, b, x in P]
    return out


SEQN = {x: SEQ[m][a:b] for m, P in PIECES.items() for a, b, x in P}
SEQN.update({x: s for (m, q), (x, s) in NEW.items()})
spell = lambda st: "".join((SEQN.get(m) or SEQ[m]) if o == ">" else (SEQN.get(m) or SEQ[m])[::-1].translate(COMP) for o, m in st)
FIXW = collections.defaultdict(set)   # walk -> {(node, offset)}
for m, L in FIX.items():
    for q, alt, w, k in L:
        FIXW[w].add((m, q))
pline = lambda f, st: f"P\t{f[1]}#{f[2]}#{f[3]}{'' if f[4] == '0' else f'[{f[4]}-{f[5]}]'}\t" + ",".join(f"{m}{'+' if o == '>' else '-'}" for o, m in st) + "\t*\n"   # PanSN name, [start-end] when not from 0
edges = set(); ALTID = {k: x for k, (x, s) in NEW.items()}; ALTS = set(ALTID.values())
with open(OUT, "w") as out:
    for l in open(GFA):
        t = l[0]
        if t == "S":
            i = int(l.split("\t", 2)[1])
            if i in PIECES:
                out.writelines(f"S\t{x}\t{SEQ[i][a:b]}\n" for a, b, x in PIECES[i]); continue
        elif t == "L":
            f = l.rstrip("\n").split("\t"); a, oa, b, ob = int(f[1]), f[2], int(f[3]), f[4]
            if a in PIECES or b in PIECES:   # the right side of a cut node is its last piece
                a = PIECES[a][-1][2] if a in PIECES and oa == "+" else a
                b = PIECES[b][-1][2] if b in PIECES and ob == "-" else b
                l = f"L\t{a}\t{oa}\t{b}\t{ob}\t{f[5]}\n"
        elif t == "W":   # written as P lines (odgi, user 2026-12-03: P lines where possible)
            f = l.rstrip("\n").split("\t")
            l = pline(f, expand([(o, int(m)) for o, m in STEP.findall(f[6])]))
        out.write(l)
    for (m, q), (x, s) in NEW.items():
        out.write(f"S\t{x}\t{s}\n")
    for P in PIECES.values():
        out.writelines(f"L\t{a[2]}\t+\t{b[2]}\t+\t0M\n" for a, b in zip(P, P[1:]))
    nf = 0
    for w, (f, st) in enumerate(RAW):
        if f[1] != "DBA2J":
            continue
        e = expand(st, FIXW.get(w, set()))
        s1, s0 = spell(e), spell(expand(st))
        if len(s1) != len(s0):
            sys.exit(f"FATAL: DBA2J_fix walk {f[3]} changes length")
        nd = int((np.frombuffer(s1.upper().encode(), np.uint8) != np.frombuffer(s0.upper().encode(), np.uint8)).sum())
        if nd != sum(e.count(x) for x in [("<", ALTID[k]) for k in FIXW.get(w, ())] + [(">", ALTID[k]) for k in FIXW.get(w, ())]):
            sys.exit(f"FATAL: DBA2J_fix walk {f[3]} differs at {nd} bases, its fixed sites {len(FIXW.get(w, ()))}")
        n["fixed walk bases changed"] += nd
        for (o1, a), (o2, b) in zip(e, e[1:]):
            if a in ALTS or b in ALTS:
                k = (a, "+" if o1 == ">" else "-", b, "+" if o2 == ">" else "-")
                if k not in edges and (k[2], "-" if k[3] == "+" else "+", k[0], "-" if k[1] == "+" else "+") not in edges:
                    edges.add(k); out.write(f"L\t{k[0]}\t{k[1]}\t{k[2]}\t{k[3]}\t0M\n")
        out.write(pline(["W", "DBA2J_fix"] + f[2:], e)); nf += 1
log(f"DBA2J_fix walks {nf}; new edges {len(edges)}; bases changed in the DBA2J_fix walks {n['fixed walk bases changed']} (each one an ALT node step)")
