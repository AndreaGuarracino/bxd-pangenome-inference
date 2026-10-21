"""Breakpoints at k-mer resolution: inside each gap between a B and a D segment, the single change point that best explains
which founder-specific k-mers the strain's reads hold; scored against GATK per-SNP genotypes.

windows: per strain, every B/D switch of the segments with a gap <= MAXGAP, window = gap + FLANK each side; plus control windows
  (CTRL bp) in the middle of segments >= 2 Mb, where no change is expected (known answer).
score: B evidence = mm10 k-mers of the window in Bspec (mhaESC, not DBA/2J), D evidence = DBA/2J k-mers of the window in Dspec_notR,
  placed on mm10 by the DBA/2J-vs-mm10 PAF block (linear inside a block). Present = in the strain's KFF (count >= 2).
  Exact single change point by prefix sums over evidence ordered by position; presence rates per state from the control windows.
  Truth: GATK homozygous calls in the window, best single change with >= 5 calls and >= 90% agreement on each side.
Usage: refine_bp.py windows <seg_dir> <method> <strains,list> <maxgap> <flank> <ctrl> <out.tsv>
       refine_bp.py score <windows.tsv> <mm10_windows.fa> <dba_windows.fa> <dba_map.tsv> <diag_B.txt> <diag_D.txt> <present_dir> <sites_dir> <out.tsv>
       refine_bp.py dbamap <windows.tsv> <paf> <out_regions.txt> <out_map.tsv>
"""
import bisect, collections, glob, gzip, math, os, re, sys

K = 29
MINSITE = 3   # sites required on each side of a change


PEN = 2 * math.log(1000)   # log-penalty per change in the multi-change Viterbi


def viterbi(E, ll, first, last):   # exact best B/D path over sites; first/last state fixed when given
    V = {s: (0.0 if first in (None, s) else -1e300, []) for s in "BD"}
    for i, (p, t, z) in enumerate(E):
        V = {s: max(((V[r][0] - (PEN if r != s else 0) + ll(s, t, z), V[r][1] + ([i] if r != s and i else [])) for r in "BD"), key=lambda x: x[0]) for s in "BD"}
    end = max((s for s in "BD" if last in (None, s)), key=lambda s: V[s][0])
    return [(E[i - 1][0] + E[i][0]) // 2 for i in V[end][1]]


def viterbi_o(E, ll, lo, first, last):   # B/D plus dropout O (B and D sites both absent): O entered at PEN, left free; only B/D changes count
    S = ("B", "D", "OB", "OD")                   # OB, OD: dropout after B, after D
    base = lambda s: s[-1]
    em = lambda s, t, z: ll(s, t, z) if len(s) == 1 else lo(t, z)
    V = {s: (0.0 if first in (None, base(s)) else -1e300, []) for s in S}
    for i, (p, t, z) in enumerate(E):
        nv = {}
        for s in S:
            c = []
            for r in S:
                if len(s) == 2 and base(r) != base(s):
                    continue                         # dropout keeps the state it follows
                w = -PEN if base(r) != base(s) or (len(r) == 1 and len(s) == 2) else 0.0   # a B/D change, or entering dropout
                c.append((V[r][0] + w + em(s, t, z), V[r][1] + ([i] if base(r) != base(s) and i else [])))
            nv[s] = max(c, key=lambda x: x[0])
        V = nv
    end = max((s for s in S if last in (None, base(s))), key=lambda s: V[s][0])
    return [(E[i - 1][0] + E[i][0]) // 2 for i in V[end][1]]


def sites(E):   # overlapping k-mers of one type share sequence: one site, present by majority
    out = []
    for t in "BD":
        cur = []
        for p, tt, z in sorted(e for e in E if e[1] == t):
            if cur and p - cur[-1][0] > K:
                out.append((cur[0][0], t, 2 * sum(x[2] for x in cur) >= len(cur))); cur = []
            cur.append((p, tt, z))
        if cur:
            out.append((cur[0][0], t, 2 * sum(x[2] for x in cur) >= len(cur)))
    return sorted(out)
CMP = str.maketrans("ACGT", "TGCA")
canon = lambda s: min(s, s.translate(CMP)[::-1])


def windows(SD, METH, strains, MAXGAP, FLANK, CTRL, OUT):
    n = collections.Counter()
    with open(OUT, "w") as o:
        o.write("id\tstrain\tchr\tstart\tend\tleft\tright\tgap_start\tgap_end\n")
        for q in strains:
            L = [l.rstrip("\n").split("\t") for l in open(f"{SD}/mcdef.{q}.seg.tsv") if l.startswith(METH + "\t")]
            L = [(c, int(a), int(b), v) for _, c, a, b, v in L]
            for x, y in zip(L, L[1:]):
                if x[0] == y[0] and {x[3], y[3]} == {"B", "D"} and y[1] - x[2] <= MAXGAP:
                    n["switch"] += 1
                    o.write(f"{q}:{x[0]}:{x[2]}\t{q}\t{x[0]}\t{max(0, x[2] - FLANK)}\t{y[1] + FLANK}\t{x[3]}\t{y[3]}\t{x[2]}\t{y[1]}\n")
            for c, a, b, v in L:
                if b - a >= 2_000_000 and v in "BD" and n[("ctrl", q)] < 20:
                    m = (a + b) // 2
                    n[("ctrl", q)] += 1; n["ctrl"] += 1
                    o.write(f"{q}:{c}:{m}:ctrl\t{q}\t{c}\t{m - CTRL // 2}\t{m + CTRL // 2}\t{v}\t{v}\t{m}\t{m}\n")
    print(f"strains {len(strains)}, switch windows {n['switch']}, control windows {n['ctrl']}", file=sys.stderr)
    if not n["switch"] or not n["ctrl"]:
        sys.exit("FATAL: no switch or no control window")


def dbamap(WIN, PAF, OUTR, OUTM):
    P = collections.defaultdict(list)
    for l in open(PAF):
        f = l.split("\t")
        P[f[5]].append((int(f[7]), int(f[8]), f[0], int(f[2]), int(f[3]), f[4]))
    W = {(r[2], int(r[3]), int(r[4])) for r in (l.split("\t") for l in open(WIN)) if r[0] != "id"}
    reg, n = set(), 0
    with open(OUTM, "w") as o:
        o.write("chr\twstart\twend\tcontig\tqs\tqe\tstrand\tts\tte\n")
        for c, a, b in sorted(W):
            for ts, te, q, qs, qe, s in P.get(c, []):
                if te > a and ts < b:     # the block part inside the window
                    lo, hi = max(a, ts), min(b, te)
                    f0, f1 = (lo - ts) / (te - ts), (hi - ts) / (te - ts)
                    q0, q1 = (qs + f0 * (qe - qs), qs + f1 * (qe - qs)) if s == "+" else (qe - f1 * (qe - qs), qe - f0 * (qe - qs))
                    q0, q1 = int(q0), int(q1)
                    o.write(f"{c}\t{a}\t{b}\t{q}\t{q0}\t{q1}\t{s}\t{lo}\t{hi}\n"); reg.add(f"{q}:{q0 + 1}-{q1}"); n += 1
    open(OUTR, "w").write("\n".join(sorted(reg)) + "\n")
    print(f"windows {len(W)}, DBA/2J block parts {n}", file=sys.stderr)


def fasta(p):
    S, name = {}, None
    for l in open(p):
        if l[0] == ">":
            name = l[1:].split()[0]; S[name] = []
        else:
            S[name].append(l.strip().upper())
    return {k: "".join(v) for k, v in S.items()}


def score(WIN, MFA, DFA, DMAP, DB, DD, PD, SITES, OUT):
    B = set(l.split()[0] for l in open(DB)); D = set(l.split()[0] for l in open(DD))
    M, Q = fasta(MFA), fasta(DFA)
    print(f"diagnostic k-mers B {len(B)}, D {len(D)}; mm10 windows {len(M)}, DBA/2J parts {len(Q)}", file=sys.stderr)
    # evidence per window: (mm10 pos, 'B'|'D', kmer)
    ev = collections.defaultdict(list)
    for name, s in M.items():                    # mm10#1#chrN:a-b
        c, ab = name.split("#")[-1].rsplit(":", 1); a = int(ab.split("-")[0]) - 1
        for i in range(len(s) - K + 1):
            k = canon(s[i:i + K])
            if k in B:
                ev[(c, a)].append((a + i, "B", k))
    for l in open(DMAP):
        c, wa, wb, q, q0, q1, st, ts, te = l.rstrip("\n").split("\t")
        if c == "chr":
            continue
        s = Q.get(f"{q}:{int(q0) + 1}-{q1}", "")
        q0, q1, ts, te = int(q0), int(q1), int(ts), int(te)
        for i in range(len(s) - K + 1):
            k = canon(s[i:i + K])
            if k in D:
                f = i / max(1, q1 - q0)
                ev[(c, int(wa))].append((int(ts + f * (te - ts)) if st == "+" else int(te - f * (te - ts)), "D", k))
    W = [l.rstrip("\n").split("\t") for l in open(WIN)][1:]
    strains = sorted({w[1] for w in W})
    W.sort(key=lambda w: w[1])                   # one strain's present k-mers in memory at a time
    cache = {}
    def pres_of(q):
        if q not in cache:
            cache.clear(); cache[q] = set(l.split()[0] for l in open(f"{PD}/{q}.txt"))
        return cache[q]
    # GATK genotypes of these strains at window SNPs
    need = collections.defaultdict(list)
    for w in W:
        need[w[2]].append((int(w[3]), int(w[4])))
    G = collections.defaultdict(list)            # (strain, chr) -> [(pos, B/D)]
    for c in need:
        if not os.path.exists(f"{SITES}/sites.{c}.tsv.gz"):   # chrX: no GATK sites
            print(f"WARNING: no GATK sites for {c}, its windows have no truth", file=sys.stderr); continue
        iv = sorted(need[c])
        with gzip.open(f"{SITES}/sites.{c}.tsv.gz", "rt") as f:
            h = f.readline().rstrip("\n").split("\t")
            col = {}
            for j, x in enumerate(h[2:], 2):
                n = re.sub(r"^4512-JFI-\d+_", "", x).replace("_phased_possorted_bam", "")
                n = re.sub(r"^BXD0*", "BXD", n.split("_")[0])
                for q in strains:
                    if q.split("_")[0] == n and q not in col.values():
                        col[j] = q
            starts = [a for a, _ in iv]
            for l in f:
                r = l.split("\t", 2); p = int(r[1])
                k = bisect.bisect_right(starts, p) - 1
                if k < 0 or not any(a <= p <= b for a, b in iv[max(0, k - 50):k + 1]):
                    continue
                g = l.rstrip("\n").split("\t")
                for j, q in col.items():
                    if g[j] in ("0/0", "1/1", "0|0", "1|1"):
                        G[(q, c)].append((p, "B" if g[j][0] == "0" else "D"))
    print(f"GATK calls in windows {sum(map(len, G.values()))} for {len({k[0] for k in G})} strains", file=sys.stderr)
    # presence rates per state, from control windows
    cnt = collections.Counter()
    for w in W:
        if w[5] == w[6]:
            P = pres_of(w[1])
            for p, t, z in sites({(p, t, k in P) for p, t, k in ev[(w[2], int(w[3]))]}):
                cnt[(w[5], t, z)] += 1
    rate = {(s, t): (cnt[(s, t, True)] + 1) / (cnt[(s, t, True)] + cnt[(s, t, False)] + 2) for s in "BD" for t in "BD"}
    print("presence rate (state, k-mer type): " + ", ".join(f"{s}{t} {rate[(s, t)]:.4f}" for s, t in sorted(rate)), file=sys.stderr)
    ll = lambda s, t, x: math.log(rate[(s, t)] if x else 1 - rate[(s, t)])
    ro = min(rate[("B", "D")], rate[("D", "B")])   # dropout: any site present as rarely as the other founder's
    llo = lambda t, x: math.log(ro if x else 1 - ro)
    out = []
    for w in W:
        q, c, a, b, s1, s2, ga, gb = w[1], w[2], int(w[3]), int(w[4]), w[5], w[6], int(w[7]), int(w[8])
        P = pres_of(q)
        E = sites({(p, t, k in P) for p, t, k in ev[(c, a)] if a <= p <= b})   # set: windows sharing a start add twice
        ctrl = s1 == s2
        # exact single change: before -> state x, after -> state y
        best = (None, None, None, -1e300, 0.0)
        pairs = [("B", "D"), ("D", "B")] if ctrl else [(s1, s2)]
        flat = {s: sum(ll(s, t, x) for _, t, x in E) for s in "BD"}
        for x, y in pairs:
            pre = [0.0]
            for _, t, z in E:
                pre.append(pre[-1] + ll(x, t, z) - ll(y, t, z))
            tot = flat[y]
            for i in range(MINSITE, len(E) - MINSITE + 1):
                v = tot + pre[i]
                if v > best[3]:
                    best = (x, y, i, v, 0.0)
        none = max(flat.values()) if E else 0.0
        i = best[2]
        lo, hi = (E[i - 1][0], E[i][0]) if i else (None, None)
        # GATK truth
        T = sorted((p, g) for p, g in G.get((q, c), []) if a <= p <= b)
        tl = th = None
        if not ctrl and len(T) >= 10:
            bt = (-1, None)
            for j in range(5, len(T) - 4):
                ag = sum(g == s1 for _, g in T[:j]) + sum(g == s2 for _, g in T[j:])
                if ag > bt[0]:
                    bt = (ag, j)
            j = bt[1]
            if sum(g == s1 for _, g in T[:j]) >= 0.9 * j and sum(g == s2 for _, g in T[j:]) >= 0.9 * (len(T) - j):
                tl, th = T[j - 1][0], T[j][0]
        ch = viterbi(E, ll, None if ctrl else s1, None if ctrl else s2) if E else []
        co = viterbi_o(E, ll, llo, None if ctrl else s1, None if ctrl else s2) if E else []
        out.append([w[0], q, c, a, b, s1, s2, ga, gb, len(E), sum(z for _, _, z in E), lo, hi, round(best[3] - none, 2) if i else 0.0, len(T), tl, th, len(ch), ",".join(map(str, ch)), len(co), ",".join(map(str, co))])
    with open(OUT, "w") as o:
        o.write("id\tstrain\tchr\tstart\tend\tleft\tright\tgap_start\tgap_end\tsites\tpresent\trefined_lo\trefined_hi\tdelta_ll\tgatk_calls\ttruth_lo\ttruth_hi\tviterbi_changes\tviterbi_at\tdropout_changes\tdropout_at\n")
        o.writelines("\t".join("" if v is None else str(v) for v in r) + "\n" for r in out)
    # report
    dist = lambda x, lo, hi: 0 if lo <= x <= hi else min(abs(x - lo), abs(x - hi))
    C = [r for r in out if r[5] == r[6]]
    fp = sum(r[13] > math.log(1000) for r in C)
    print(f"known answer: control windows {len(C)}, a change called (delta ll > ln 1000) in {fp}", file=sys.stderr)
    S = [r for r in out if r[5] != r[6] and r[15] is not None and r[11] is not None]
    if S:
        now = sorted(dist((r[7] + r[8]) // 2, r[15], r[16]) for r in S)
        new = sorted(dist((r[11] + r[12]) // 2, r[15], r[16]) for r in S)
        med = lambda v: v[len(v) // 2]
        print(f"switch windows with GATK truth {len(S)} of {sum(r[5] != r[6] for r in out)}; distance to the GATK interval, median bp: "
              f"gap midpoint {med(now)}, refined {med(new)}; within 1 kb: gap midpoint {sum(d <= 1000 for d in now)}, refined {sum(d <= 1000 for d in new)}; "
              f"interval width median bp: gap {med(sorted(r[8] - r[7] for r in S))}, refined {med(sorted(r[12] - r[11] for r in S))}, GATK {med(sorted(r[16] - r[15] for r in S))}", file=sys.stderr)
    print(f"multi-change Viterbi (penalty {PEN:.1f}): control windows with a change {sum(r[17] > 0 for r in C)} of {len(C)}; switch windows by changes " + str(sorted(collections.Counter(r[17] for r in out if r[5] != r[6]).items())), file=sys.stderr)
    if S:
        vd = sorted(min(dist(x, r[15], r[16]) for x in map(int, r[18].split(","))) for r in S if r[18])
        print(f"  nearest Viterbi change to the GATK interval: n {len(vd)}, inside {sum(d == 0 for d in vd)}, <= 1 kb {sum(d <= 1000 for d in vd)}, <= 10 kb {sum(d <= 10000 for d in vd)}, q75 {vd[3 * len(vd) // 4]}", file=sys.stderr)
    print(f"dropout Viterbi: control windows with a change {sum(r[19] > 0 for r in C)} of {len(C)}; switch windows by changes " + str(sorted(collections.Counter(r[19] for r in out if r[5] != r[6]).items())[:8]), file=sys.stderr)
    if S:
        vd = sorted(min(dist(x, r[15], r[16]) for x in map(int, r[20].split(","))) for r in S if r[20])
        print(f"  nearest dropout-Viterbi change to the GATK interval: n {len(vd)}, inside {sum(d == 0 for d in vd)}, <= 1 kb {sum(d <= 1000 for d in vd)}, <= 10 kb {sum(d <= 10000 for d in vd)}, q75 {vd[3 * len(vd) // 4]}", file=sys.stderr)
    if fp > 0.05 * max(1, len(C)):
        sys.exit(f"FATAL: {fp} of {len(C)} control windows call a change")


if __name__ == "__main__":
    m = sys.argv[1]
    if m == "windows":
        windows(sys.argv[2], sys.argv[3], sys.argv[4].split(","), int(sys.argv[5]), int(sys.argv[6]), int(sys.argv[7]), sys.argv[8])
    elif m == "dbamap":
        dbamap(*sys.argv[2:6])
    elif m == "score":
        score(*sys.argv[2:11])
    else:
        sys.exit(f"FATAL: unknown mode {m}")
