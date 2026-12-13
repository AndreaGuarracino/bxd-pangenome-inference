"""The final calls (user 2026-12-02: correct GN where we know GN is wrong, our consensus where we know it is wrong, GATK where we know it is
wrong; when unsure the conservative choice: GN, GATK or the majority). Per GN marker cell (strain in both, marker): g = corrected GN copy,
f = consensus, k = GATK 100 kb window, s = GATK SNP call at the marker (gatk_seg.py snp) with its tract; strong GATK = k, else s on a tract
>= 2 kb (as gn_small_errors.py). The final value V:
  no call in both   V = strong GATK (gatk_only), else no call;
  f = g             V = g (agree; GATK against both is a GATK error: gatk_wrong);
  strong = g        V = g (gatk_gn: our call wrong);
  strong = f        V = f (gatk_ours: GN wrong), unless the expression of the run sides with GN (gn_small_errors verdict 'sequenced
                    animal differs' or 'conflict'): a tie, V = g (expr_gn);
  strong, a third   the majority of g, f, strong, s; a tie gives g (majority);
  no strong GATK    V = g (no_gatk), f where GN has no call (gn_missing).
DBA_BASE markers (dba_base=<fixed/gn_markers_grcm39.tsv.gz>, issue column DBA_BASE; user 2026-12-12): markers where mm10 has a C57BL/6J-private base that the C57BL/6J
of older BXD epochs lacked, so GN and the GATK SNP at the marker read old-epoch B as D. There V = B (dba_base) where GN says D, the
consensus B, the two GN markers around it B, and no strong GATK D (a D tract of 2 kb or more, or the 100 kb window).
gap= (Rob 2026-12-13): a hand-placed gap-filling marker moves to a real B/D SNP of the gap and takes its name; our strains get V there as everywhere,
GN's H calls of the other inbred strains (copied gap fills) become missing; each sequenced strain gets its GATK genotype at the SNP
(calls/gatk_sites/sites.<chrom>.tsv.gz; its libraries must agree): the consensus block there (gap_block), else the GATK genotype (gap_snp), else
no call (gap_none); a GATK genotype against the block is logged (one SNP against a block of many). drop=: markers removed (rsm10000010398).
Markers at the same bp (14 positions in GN, 23 cells where GN gives them different values) get one value when theirs differ: the majority of
their GN values, f, strong and s; a tie gives s, the GATK SNP read at that bp, when it has one (same_bp).
Outputs: the corrected GN copy with V in every cell of our strains (final GN); the consensus with V at every marker: where V differs from f,
V on the marker base and, over the GATK SNP tract with that call around the marker, in place of the consensus calls (a consensus gap stays a
gap: no fill without evidence, as GAPMAX 100 kb in gatk_bp.py), and the stretch out to the nearest called SNP outside the tract left without
a call where the consensus says otherwise (the crossover lies there); V clipped to the markers around it with another final value, the
stretch to the markers around it; one table row per cell not 'agree'.
A column of GN's file that the corrected copy lacks (BXD194: GN's holds BXD87's genotypes) is restored at its place for a strain of ours,
GN counting as no call there (user 2026-12-03).
Usage: reconcile.py [dba_base=<gn_markers_grcm39.tsv.gz>] [gap=<marker>:<bp>:<new name>] [drop=<marker,...>] <corrected GN copy> <GN file as downloaded> <consensus dir/prefix> <gatk dir/prefix> <gn_markers_snp.tsv.gz> <gn_small_errors.tsv> <strains.txt>
       <out dir/prefix> <out final GN.txt> <out cells.tsv> [<out final GN plus.txt>]
  final GN plus: the final GN with the sequenced strains GeneNetwork has no column for appended at the end (user 2026-12-04), their final calls
  at each marker; its first columns equal the final GN.
Checks: the final consensus equals the final GN at every marker cell, else FATAL; segments sorted, not overlapping; counts per rule logged.
"""
import bisect, collections, gzip, os, re, sys, time

KW = ("dba_base=", "gap=", "drop=")
O = {a.split("=")[0]: a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith(KW)}
DB = {x[0] for x in (l.rstrip("\n").split("\t") for l in gzip.open(O["dba_base"], "rt")) if x[8] == "DBA_BASE"} if "dba_base" in O else set()
A = [a for a in sys.argv[1:] if not a.startswith(KW)]
TF, G0, CP, GP, SNPF, SEF, STR, OP, OG, OC = A[:10]
OG2 = A[10] if len(A) > 10 else None
EXTRA = {}   # strain GeneNetwork has no column for -> its final calls
log = lambda m: print(f"{time.strftime('%F %T')} {m}", file=sys.stderr, flush=True)
op = lambda p: gzip.open(p, "rt") if p.endswith(".gz") else open(p)
short = lambda n: "BXD24_Cep290" if "Cep290" in n else re.sub(r"^BXD0*", "BXD", n.split("_")[0])
strains = [l.strip() for l in open(STR) if l.strip()]
lines = op(TF).read().rstrip("\n").split("\n")
head = [l for l in lines if l[0] in "#@"]; body = [l.split("\t") for l in lines if l[0] not in "#@"]
H, R = body[0], body[1:]
ours = {short(l.strip()) for l in open(STR) if l.strip()}
H0 = next(l.rstrip("\n").split("\t") for l in op(G0) if l[0] not in "#@")
back = [x for x in H0 if x not in H and x in ours]
for x in back:
    j = next((H.index(y) + 1 for y in reversed(H0[:H0.index(x)]) if y in H), 4)
    H.insert(j, x)
    for r in R:
        r.insert(j, "U")
log(f"columns restored from {G0}: {back}")
if DB - {r[1] for r in R}: sys.exit(f"FATAL: DBA_BASE markers not in {TF}: {sorted(DB - {r[1] for r in R})}")
log(f"DBA_BASE markers {len(DB)}")
if "dba_base" in O and not DB: sys.exit("FATAL: dba_base given but no DBA_BASE marker read")
for m in filter(None, O.get("drop", "").split(",")):   # markers to drop (Rob 2026-12-13: rsm10000010398, BXD48a "B" a curation error)
    i = [k for k, r in enumerate(R) if r[1] == m]
    if len(i) != 1: sys.exit(f"FATAL: drop {m}: {len(i)} rows")
    log(f"dropped marker {m} (chr{R[i[0]][0]} {R[i[0]][3]} Mb)"); R.pop(i[0])
if "gap" in O:   # a gap-filling marker becomes a real SNP (Rob 2026-12-13): moved and renamed; GN's H calls of strains not ours (gap fill) set to missing
    m, bp, nm = O["gap"].split(":"); i = [k for k, r in enumerate(R) if r[1] == m]
    if len(i) != 1: sys.exit(f"FATAL: gap {m}: {len(i)} rows")
    r = R[i[0]]; old = r[3]; r[1], r[3] = nm, f"{int(bp) / 1e6:.6f}"
    nb = [float(R[k][3]) for k in (i[0] - 1, i[0] + 1) if 0 <= k < len(R) and R[k][0] == r[0]]
    if len(nb) != 2 or not nb[0] < float(r[3]) < nb[1]: sys.exit(f"FATAL: gap {nm} at {r[3]} Mb not between its neighbours {nb}")
    hu = [H[j] for j in range(4, len(H)) if H[j] not in ours and r[j] == "H" and not H[j].endswith("F1")]   # an F1's H is real
    for j in range(4, len(H)):
        if H[j] in hu: r[j] = "U"
    log(f"marker {m} (chr{r[0]} {old} Mb) -> {nm} at {r[3]} Mb; H set to missing in {len(hu)} inbred strains without sequence: {hu}")
    vk = lambda n: None if re.search(r"Tlr4|_C57BL|_DBA", n) else "BXD128a" if n.startswith("4512-JFI-0457_") else "BXD24_Cep290" if "Cep290" in n else re.sub(r"^BXD0*", "BXD", re.sub(r"^4512-JFI-\d+_", "", n).split("_")[0])
    sf = f"{os.path.dirname(SNPF)}/sites.chr{r[0]}.tsv.gz"; hd = None; GAPGT = {}
    for l in gzip.open(sf, "rt"):
        x = l.rstrip("\n").split("\t")
        if hd is None: hd = x; continue
        if int(x[1]) == int(bp): break
    else: sys.exit(f"FATAL: {sf} has no site {bp}")
    fo = {g for n, g in zip(hd[2:], x[2:]) if re.search(r"_C57BL_6J_", n)}, {g for n, g in zip(hd[2:], x[2:]) if re.search(r"_DBA_2J_", n)}
    if fo != ({"0/0"}, {"1/1"}): sys.exit(f"FATAL: {nm}: C57BL/6J {fo[0]}, DBA/2J {fo[1]}: not a founder SNP")
    lib = collections.defaultdict(set)
    for n, g in zip(hd[2:], x[2:]):
        if vk(n) and g in ("0/0", "1/1", "0/1"): lib[vk(n)].add({"0/0": "B", "1/1": "D", "0/1": "H"}[g])
    GAPGT = {q: next(iter(v)) for q, v in lib.items() if len(v) == 1}
    log(f"{nm}: GATK genotypes of {len(GAPGT)} strains ({collections.Counter(GAPGT.values())}), libraries disagree in {sum(len(v) > 1 for v in lib.values())}")
POS = [int(round(float(r[3]) * 1e6)) for r in R]
log(f"GN copy {TF}: markers {len(R)}, columns {len(H) - 4}; strains {len(strains)}")
SNP = {}
for l in gzip.open(SNPF, "rt"):
    x = l.rstrip("\n").split("\t")
    if x[0] != "strain":
        i = lambda v: int(v) if v else None
        SNP[(x[0], x[1], int(x[2]))] = (x[8], i(x[9]), i(x[10]), i(x[12]), i(x[13]), i(x[4]), i(x[6]))
EXPR = collections.defaultdict(list)
for l in list(open(SEF))[1:]:
    x = l.split("\t")
    if x[8] in ("sequenced animal differs", "conflict"):
        EXPR[(x[0], x[1])].append((int(x[2]), int(x[3])))
log(f"GATK SNP cells {len(SNP)}; runs where expression sides with GN {sum(map(len, EXPR.values()))}")


def segs(path):
    d = collections.defaultdict(list)
    for l in list(open(path))[1:]:
        _, c, a, b, v = l.rstrip("\n").split("\t")
        d[c].append([int(a), int(b), v])
    return {c: sorted(L) for c, L in d.items()}


def at(S, c, p):
    L = S.get(c, []); i = bisect.bisect_right(L, [p, float("inf")]) - 1
    return L[i][2] if i >= 0 and L[i][1] >= p else "U"


def paint(L, a, b, v, keep=None):   # [a, b] set to v (None: no call); segments with value keep are left as they are
    out = []
    for x, y, w in L:
        if y < a or x > b or w == keep:
            out.append([x, y, w]); continue
        if x < a:
            out.append([x, a - 1, w])
        if y > b:
            out.append([b + 1, y, w])
    if v and a <= b:
        out.append([a, b, v])
    return sorted(out)


n, bp = collections.Counter(), collections.Counter()
os.makedirs(os.path.dirname(OP), exist_ok=True)
with open(OC, "w") as oc:
    oc.write("strain\tchr\tmarker\tpos\tgn\tours\tgatk_window\tgatk_snp\ttract_bp\tfinal\trule\n")
    for s in strains:
        q = short(s); C = segs(f"{CP}.{s}.seg.tsv"); G = segs(f"{GP}.{s}.seg.tsv")
        for L in C.values():
            for x, y, w in L:
                bp[("before", w)] += y - x + 1
        if q in H:
            j = H.index(q); D = collections.defaultdict(dict); X = []   # chrom -> {p: (V, f, snp)}; decisions
            for ri, (r, p) in enumerate(zip(R, POS)):
                c = "chr" + r[0]; g, f, k = r[j], at(C, "chr" + r[0], p), at(G, c, p)
                sn = SNP.get((q, r[0], p)); sc = sn[0] if sn else "U"; tl = sn[2] - sn[1] if sn and sn[1] is not None else -1
                strong = k if k != "U" else sc if sc != "U" and tl >= 2000 else None
                if "gap" in O and r[1] == nm:   # GN's gap fill is no evidence: the consensus block, else the strain's GATK genotype at the SNP
                    V, why = (f, "gap_block") if f != "U" else (GAPGT[q], "gap_snp") if q in GAPGT else ("U", "gap_none")
                    if f != "U" and GAPGT.get(q, f) != f: n["gap: GATK SNP differs from the block"] += 1; log(f"{nm} {q}: block {f}, GATK SNP {GAPGT[q]}")
                elif r[1] in DB and g == "D" and f == "B" and strong != "D" and all(0 <= x < len(R) and R[x][0] == r[0] and R[x][j] == "B" for x in (ri - 1, ri + 1)):
                    V, why = "B", "dba_base"   # the old base read as D on a C57BL/6J chromosome
                elif f == g == "U" and strong:
                    V, why = strong, "gatk_only"
                elif f == g:
                    V, why = g, "gatk_wrong" if strong and strong != g else "agree"
                elif g != "U" and strong == g:
                    V, why = g, "gatk_gn"
                elif strong and strong == f:
                    tie = any(a <= p <= b for a, b in EXPR.get((q, r[0]), []))
                    V, why = (g, "expr_gn") if tie else (f, "gatk_ours")
                elif strong:
                    vt = collections.Counter(x for x in (g, f, strong, sc) if x != "U").most_common()
                    V, why = (vt[0][0] if len(vt) == 1 or vt[0][1] > vt[1][1] else g if g != "U" else f), "majority"
                else:
                    V, why = (g, "no_gatk") if g != "U" else (f, "gn_missing")
                X.append([r, p, c, g, f, k, sc, tl, strong, V, why, sn])
            B = collections.defaultdict(list)
            for x in X:
                B[(x[2], x[1])].append(x)
            for T in B.values():
                if len({x[9] for x in T}) > 1:
                    vt = collections.Counter(v for v in [x[3] for x in T] + [T[0][4], T[0][8] or "U", T[0][6]] if v != "U").most_common()
                    V = vt[0][0] if len(vt) == 1 or vt[0][1] > vt[1][1] or T[0][6] == "U" else T[0][6]
                    for x in T:
                        x[9], x[10] = V, "same_bp"
            for r, p, c, g, f, k, sc, tl, strong, V, why, sn in X:
                n[why] += 1
                if why != "agree":
                    oc.write(f"{q}\t{r[0]}\t{r[1]}\t{p}\t{g}\t{f}\t{k}\t{sc}\t{tl if tl >= 0 else '.'}\t{V}\t{why}\n")
                r[j] = V
                D[c][p] = (p, V, f, sn)
            for c, M in D.items():
                M = sorted(M.values()); P = [m[0] for m in M]; L = C.get(c, []); L0 = list(L); sets = []
                for i, (p, V, f, sn) in enumerate(M):
                    if V == f:
                        continue
                    lo = P[i - 1] + 1 if i else 0; hi = P[i + 1] - 1 if i + 1 < len(P) else 10 ** 10   # the markers around it
                    vlo = next((P[x] + 1 for x in range(i - 1, -1, -1) if M[x][1] != V), 0)
                    vhi = next((P[x] - 1 for x in range(i + 1, len(P)) if M[x][1] != V), 10 ** 10)
                    if sn and sn[0] == V and sn[1] is not None:
                        a, b, hl, hr = min(sn[1], p), max(sn[2], p), sn[3], sn[4]; n["set over the GATK tract"] += 1
                    else:
                        a, b, hl, hr = p, p, sn[5] if sn else None, sn[6] if sn else None; n["set at the marker base"] += 1
                    a, b = max(a, vlo), min(b, vhi)
                    if hl is not None and hl + 1 < a:
                        L = paint(L, max(hl + 1, lo), a - 1, None, keep=V)
                    if hr is not None and b < hr - 1:
                        L = paint(L, b + 1, min(hr - 1, hi), None, keep=V)
                    sets += [(p, p, V)] + [(max(a, x), min(b, y), V) for x, y, _ in L0 if x <= b and y >= a]   # the marker base, and the consensus calls inside the tract
                for a, b, V in sets:
                    L = paint(L, a, b, V if V != "U" else None)
                m = []
                for x, y, w in L:
                    if m and m[-1][2] == w and x <= m[-1][1] + 1:
                        m[-1][1] = max(m[-1][1], y)
                    else:
                        m.append([x, y, w])
                if any(m[t][1] >= m[t + 1][0] for t in range(len(m) - 1)):
                    sys.exit(f"FATAL: {s} {c}: overlapping segments after the edits")
                C[c] = m
                bad = [(p, V, at(C, c, p)) for p, V, _, _ in M if at(C, c, p) != V]
                if bad:
                    sys.exit(f"FATAL: {s} {c}: final consensus differs from the final GN at {len(bad)} markers, e.g. {bad[:3]}")
        else:
            n["strains without a GN column (consensus kept)"] += 1; EXTRA[q] = C
        with open(f"{OP}.{s}.seg.tsv", "w") as o:
            o.write("method\tchr\tstart\tend\tcall\n")
            for c in sorted(C, key=lambda c: (len(c), c)):
                for x, y, w in C[c]:
                    o.write(f"final\t{c}\t{x}\t{y}\t{w}\n"); bp[("after", w)] += y - x + 1
with open(OG, "w") as o:
    o.write("\n".join(head + ["# final-20261202: our strains set to the final calls (scripts/reconcile.py: GN, consensus, GATK, expression)", "\t".join(H)] + ["\t".join(r) for r in R]) + "\n")
if OG2:
    xs = sorted(EXTRA, key=lambda q: (int(re.match(r"BXD(\d+)", q).group(1)), q))
    R2 = [r + [at(EXTRA[q], "chr" + r[0], p) for q in xs] for r, p in zip(R, POS)]
    if any(r2[:len(H)] != r for r2, r in zip(R2, R)):
        sys.exit("FATAL: final GN plus: the GeneNetwork columns differ from the final GN")
    with open(OG2, "w") as o:
        o.write("\n".join(head + ["# final-20261204: the final GN, plus the sequenced strains GeneNetwork has no column for, at the end (our final calls; BXD221-227 are not yet inbred: many H)", "\t".join(H + xs)] + ["\t".join(r) for r in R2]) + "\n")
    log(f"final GN plus: {len(xs)} columns appended: {xs}; calls " + ", ".join(f"{v} {sum(r[len(H):].count(v) for r in R2)}" for v in "BDHU"))
log("cells: " + "; ".join(f"{k} {v}" for k, v in sorted(n.items())))
log("bp per call before -> after: " + "; ".join(f"{w} {bp[('before', w)]} -> {bp[('after', w)]}" for w in sorted({w for _, w in bp})))
log(f"wrote {OP}.*.seg.tsv, {OG}, {OC}")
