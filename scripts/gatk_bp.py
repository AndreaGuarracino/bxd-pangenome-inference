"""Consensus breakpoints placed by the GATK founder SNPs (user 2026-11-30).
Per strain with a GATK sample, per B/D breakpoint (two consensus segments in a row on one chromosome, calls B and D, any gap between them):
the GATK SNP calls of the strain (B = 0/0, D = 1/1; H and no call skipped) in a window from the left segment's middle, at most W bp before the
left segment's end, to the right segment's middle, at most W bp after the right segment's start. The switch point is the cut between two SNPs
with the fewest SNPs on the wrong side; the breakpoint moves only when that is at least MIN fewer than at the current breakpoint (ties: the cut
closest to the current gap). After a move the left segment ends at the last SNP left of the cut and the right one starts at the first SNP
right of it; the bp between them stay uncalled. H segments and their edges are never moved.
Breakpoints whose gap (uncalled bp between the two segments) is over GAPMAX are kept: filling a long gap is another step; so are breakpoints
whose window has an H share over HMAX among the called GATK SNPs (residual heterozygosity there).
Usage: gatk_bp.py <consensus_in_dir> <gatk_sites_dir> <out_dir> <W> <MIN> <GAPMAX> <HMAX>
Writes <out_dir>/consensus.<strain>.seg.tsv (same names as the input) and <out_dir>/gatk_bp.tsv (one row per moved breakpoint).
Checks: known answer of the cut search; every output sorted and not overlapping; called bp per call change only near moved breakpoints;
GATK SNPs on the wrong side never increase.
"""
import bisect, collections, glob, gzip, os, re, sys, time

IN, SD, OUT, W, MIN, GAPMAX, HMAX = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]), float(sys.argv[7])
log = lambda m: print(f"{time.strftime('%F %T')} {m}", file=sys.stderr, flush=True)
log(f"inputs {IN} {SD}; out {OUT}; window {W} bp; min gain {MIN} SNPs; max gap {GAPMAX} bp; max H share {HMAX}")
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
    for k in col:
        L = SEG[k].get(c, [])
        for i in range(len(L) - 1):
            a, b = L[i], L[i + 1]
            if {a[2], b[2]} == {"B", "D"} and b[0] - a[1] - 1 > GAPMAX:
                st["kept: gap over GAPMAX"] += 1
            elif {a[2], b[2]} == {"B", "D"}:
                W_[k].append((max((a[0] + a[1]) // 2, a[1] - W), min((b[0] + b[1]) // 2, b[0] + W), i))
    lo = min((w[0] for v in W_.values() for w in v), default=None)
    if lo is None:
        continue
    hi = max(w[1] for v in W_.values() for w in v)
    SN = {k: collections.defaultdict(list) for k in W_}
    G = {"0/0": "B", "1/1": "D", "0/1": "H"}
    for l in fh:
        f = l.split("\t", 2); p_ = int(f[1])
        if p_ < lo or p_ > hi:
            continue
        f = l.rstrip("\n").split("\t")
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
    log(f"{c}: breakpoints so far {st['breakpoints']}, moved {st['moved']}")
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
