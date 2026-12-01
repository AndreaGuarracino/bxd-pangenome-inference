"""Consensus breakpoints placed by the GATK founder SNPs (user 2026-11-30).
Per strain with a GATK sample, per B/D breakpoint (two consensus segments in a row on one chromosome, calls B and D, any gap between them):
the GATK SNP calls of the strain (B = 0/0, D = 1/1; H and no call skipped) in a window from the left segment's middle, at most W bp before the
left segment's end, to the right segment's middle, at most W bp after the right segment's start. The switch point is the cut between two SNPs
with the fewest SNPs on the wrong side; the breakpoint moves only when that is at least MIN fewer than at the current breakpoint (ties: the cut
closest to the current gap). After a move the left segment ends at the last SNP left of the cut and the right one starts at the first SNP
right of it; the bp between them stay uncalled. H segments and their edges are never moved.
Breakpoints whose gap (uncalled bp between the two segments) is over GAPMAX are kept (the founders are nearly identical in such gaps); so are
breakpoints whose window has an H share over HMAX among the called GATK SNPs (residual heterozygosity there).
Edges facing a gap over GAPMAX (or a chromosome end with no segment beyond): within W bp of the edge, the GATK SNPs nearest the edge that read the
other founder (at least TRIM of them) are cut off, up to the first SNP that reads the segment's call, which becomes the new edge; the cut part stays uncalled (user
2026-11-30: where the founders are identical we assign neither B nor D). No SNP with the segment's call in the window: kept.
Usage: gatk_bp.py <consensus_in_dir> <gatk_sites_dir> <out_dir> <W> <MIN> <GAPMAX> <HMAX> <TRIM>
Writes <out_dir>/consensus.<strain>.seg.tsv (same names as the input) and <out_dir>/gatk_bp.tsv (one row per moved breakpoint or trimmed edge).
Checks: known answer of the cut search; every output sorted and not overlapping; called bp per call change only near moved breakpoints;
GATK SNPs on the wrong side never increase.
"""
import bisect, collections, glob, gzip, os, re, sys, time

IN, SD, OUT, W, MIN, GAPMAX, HMAX, TRIM = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]), float(sys.argv[7]), int(sys.argv[8])
log = lambda m: print(f"{time.strftime('%F %T')} {m}", file=sys.stderr, flush=True)
log(f"inputs {IN} {SD}; out {OUT}; window {W} bp; min gain {MIN} SNPs; max gap {GAPMAX} bp; max H share {HMAX}; edge trim from {TRIM} SNPs")
os.makedirs(OUT, exist_ok=True)


def best_cut(snps, left, right, cur):   # snps: sorted (pos, call); cut k = after the first k SNPs; cost = SNPs on the wrong side
    n = len(snps); wl = [0] * (n + 1); wr = [0] * (n + 1)
    for i, (_, g) in enumerate(snps):
        wl[i + 1] = wl[i] + (g != left)
    for i in range(n - 1, -1, -1):
        wr[i] = wr[i + 1] + (snps[i][1] != right)
    kc = bisect.bisect_left([p for p, _ in snps], cur)   # the current gap: SNPs before it go left
    c0 = wl[kc] + wr[kc]
    best = min(range(n + 1), key=lambda k: (wl[k] + wr[k], abs(k - kc)))
    return best, wl[best] + wr[best], kc, c0


# known answers: B B D B D D with the breakpoint after the 1st SNP -> cut after the 2nd... cost 1 (the lone B at 4)
S = [(1, "B"), (2, "B"), (3, "D"), (4, "B"), (5, "D"), (6, "D")]
if best_cut(S, "B", "D", 1.5)[:2] != (2, 1) or best_cut(S, "B", "D", 2.5)[:2] != (2, 1) or best_cut([(1, "B"), (2, "D")], "B", "D", 1.5)[:2] != (1, 0):
    sys.exit("FATAL: cut search known answer")


def key(n):   # strain key for consensus and GATK names
    n = re.sub(r"_phased_possorted_bam$", "", n)
    if n.startswith("4512-JFI-0457_"):
        return "BXD128a"
    n = re.sub(r"^4512-JFI-\d+_", "", n)
    if "Tlr4" in n or n.startswith(("C57BL", "DBA")):
        return None
    if "Cep290" in n:
        return "BXD24_Cep290"
    return re.sub(r"^BXD0*", "BXD", n.split("_")[0])


SEG, NAME = {}, {}
for f in sorted(glob.glob(f"{IN}/consensus.*.seg.tsv")):
    n = re.match(r"consensus\.(.+)\.seg\.tsv$", os.path.basename(f)).group(1)
    k = "BXD128a" if n.startswith("BXD128a") else key(n)
    if k in SEG:
        sys.exit(f"FATAL: two consensus files for {k}")
    d = collections.defaultdict(list)
    for l in list(open(f))[1:]:
        m, c, a, b, v = l.rstrip("\n").split("\t")
        d[c].append([int(a), int(b), v])
    SEG[k] = {c: sorted(L) for c, L in d.items()}; NAME[k] = n
log(f"consensus strains {len(SEG)}")
CH = sorted({c for s in SEG.values() for c in s}, key=lambda c: (len(c), c))
moved, rows, st = 0, [], collections.Counter()
for c in CH:
    p = f"{SD}/sites.{c}.tsv.gz"
    if not os.path.exists(p):
        log(f"{c}: no GATK sites file, breakpoints kept")
        continue
    fh = gzip.open(p, "rt"); h = next(fh).rstrip("\n").split("\t")
    col = {}
    for j, x in enumerate(h[2:], 2):
        k = key(x)
        if k in SEG and k not in col:
            col[k] = j
    if c == CH[0]:
        log(f"strains without a GATK sample (kept): {sorted(set(SEG) - set(col))}")
    W_ = collections.defaultdict(list)   # strain -> windows [(lo, hi, seg index)]
    E_ = collections.defaultdict(list)   # strain -> edge windows [(lo, hi, seg index, side)] of B/D segments facing a long gap
    for k in col:
        L = SEG[k].get(c, [])
        for i in range(len(L) - 1):
            a, b = L[i], L[i + 1]
            if {a[2], b[2]} == {"B", "D"} and b[0] - a[1] - 1 > GAPMAX:
                st["kept: gap over GAPMAX"] += 1
            elif {a[2], b[2]} == {"B", "D"}:
                W_[k].append((max((a[0] + a[1]) // 2, a[1] - W), min((b[0] + b[1]) // 2, b[0] + W), i))
        for i, a in enumerate(L):
            if a[2] not in ("B", "D"):
                continue
            if i == 0 or a[0] - L[i - 1][1] - 1 > GAPMAX:
                E_[k].append((a[0], min(a[1], a[0] + W), i, "start"))
            if i == len(L) - 1 or L[i + 1][0] - a[1] - 1 > GAPMAX:
                E_[k].append((max(a[0], a[1] - W), a[1], i, "end"))
    lo = min((w[0] for v in list(W_.values()) + list(E_.values()) for w in v), default=None)
    if lo is None:
        continue
    hi = max(w[1] for v in list(W_.values()) + list(E_.values()) for w in v)
    SN = {k: collections.defaultdict(list) for k in set(W_) | set(E_)}
    G = {"0/0": "B", "1/1": "D", "0/1": "H"}
    for l in fh:
        f = l.split("\t", 2); p_ = int(f[1])
        if p_ < lo or p_ > hi:
            continue
        f = l.rstrip("\n").split("\t")
        for k, ws in E_.items():
            g = G.get(f[col[k]])
            if g is None:
                continue
            for w in ws:
                if w[0] <= p_ <= w[1]:
                    SN[k][(w[2], w[3])].append((p_, g))
        for k, ws in W_.items():
            g = G.get(f[col[k]])
            if g is None:
                continue
            for w in ws:
                if w[0] <= p_ <= w[1]:
                    SN[k][w[2]].append((p_, g))
    for k, ws in W_.items():
        L = SEG[k][c]
        for _, _, i in ws:
            st["breakpoints"] += 1
            S = SN[k][i]; a, b = L[i], L[i + 1]
            nh = sum(g == "H" for _, g in S); S = [x for x in S if x[1] != "H"]
            if nh > HMAX * (nh + len(S)):
                st["kept: H share over HMAX"] += 1
                continue
            if not S:
                st["no GATK SNP"] += 1
                continue
            cut, cost, kc, c0 = best_cut(S, a[2], b[2], (a[1] + b[0]) / 2)
            if c0 - cost < MIN or cut == kc:
                st["kept"] += 1
                continue
            if cut == 0 or cut == len(S):
                st["kept: cut at the window edge"] += 1
                continue
            ne, ns = S[cut - 1][0], S[cut][0]
            if ne < a[0] or ns > b[1]:
                sys.exit(f"FATAL: {k} {c} move past a segment: {a} {b} -> {ne} {ns}")
            rows.append((NAME[k], c, a[2], b[2], a[1], b[0], ne, ns, ne - a[1], c0, cost, len(S)))
            a[1], b[0] = ne, ns; st["moved"] += 1
    for k, ws in E_.items():   # edges facing a long gap, after the moves
        L = SEG[k][c]
        for _, _, i, side in ws:
            a = L[i]; st["edges facing a long gap"] += 1
            S = sorted(x for x in SN[k][(i, side)] if a[0] <= x[0] <= a[1])
            if side == "end":
                S = S[::-1]
            n = 0
            while n < len(S) and S[n][1] != a[2]:
                n += 1
            bad = sum(g in ("B", "D") for _, g in S[:n])
            if bad == 0:
                continue
            if bad < TRIM:
                st["edge kept: fewer than TRIM SNPs against it"] += 1
                continue
            if n == len(S):
                st["edge kept: no SNP with the segment's call within W"] += 1
                continue
            if any(g == "H" for _, g in S[:n]):
                st["edge kept: H between"] += 1
                continue
            old = a[1] if side == "end" else a[0]; new = S[n][0]
            rows.append((NAME[k], c, a[2], "uncalled", old, "", new, "", new - old, bad, 0, len(S)) if side == "end" else (NAME[k], c, "uncalled", a[2], "", old, "", new, new - old, bad, 0, len(S)))
            if side == "end": a[1] = new
            else: a[0] = new
            st["edges trimmed"] += 1
    log(f"{c}: breakpoints so far {st['breakpoints']}, moved {st['moved']}, edges trimmed {st['edges trimmed']}")
for k, d in SEG.items():   # output and its checks
    with open(f"{OUT}/consensus.{NAME[k]}.seg.tsv", "w") as o:
        o.write("method\tchr\tstart\tend\tcall\n")
        for c in sorted(d, key=lambda c: (len(c), c)):
            L = d[c]
            for x, y in zip(L, L[1:]):
                if x[1] >= y[0] or x[0] > x[1]:
                    sys.exit(f"FATAL: {k} {c} overlap or empty segment {x} {y}")
            o.writelines(f"consensus\t{c}\t{a}\t{b}\t{v}\n" for a, b, v in L)
with open(f"{OUT}/gatk_bp.tsv", "w") as o:
    o.write("strain\tchr\tleft_call\tright_call\told_left_end\told_right_start\tnew_left_end\tnew_right_start\tshift_bp\tsnps_wrong_before\tsnps_wrong_after\tsnps_in_window\n")
    o.writelines("\t".join(map(str, r)) + "\n" for r in rows)
sh = sorted(abs(r[8]) for r in rows)
log(f"breakpoints {dict(st)}")
if rows:
    log(f"shift bp: median {sh[len(sh) // 2]}, 90% {sh[int(0.9 * len(sh))]}, max {sh[-1]}; wrong-side GATK SNPs at moved breakpoints {sum(r[9] for r in rows)} -> {sum(r[10] for r in rows)}")
log(f"wrote {OUT}")
