"""B/D call bias of each method against each truth: among discordant calls, method B / truth D versus method D / truth B.

Points: GeneNetwork markers (truth GN, or a segment truth such as GATK read at the marker) and BC-BXD 1 Mb window midpoints.
Test: two-sided exact binomial on the discordant pairs (McNemar), genome-wide and per 1 Mb window (Benjamini-Hochberg q).
Markers of one discordant stretch are not independent, so the tests count runs: consecutive discordant points of one strain
in the same direction (an agreeing point or a change of direction starts a new run); a window gets a run by its first point.
Usage: call_bias.py <truth.txt[.gz]> <bcbxd_windows.tsv.gz> <out_prefix> <label=dir/prefix:method>... [@truth=dir/prefix:method]...
Writes <out_prefix>.summary.tsv, <out_prefix>.windows.tsv and <out_prefix>.chroms.tsv (per chromosome, the runs of its windows; Benjamini-Hochberg q over chromosomes). Checks: discordant counts, windows and chromosomes add up; known answer of the binomial test.
"""
import bisect, collections, glob, gzip, math, os, re, sys

TRUTH, BCW, OUT = sys.argv[1:4]
SRC = [(a.split("=", 1)[0].lstrip("@"), a.startswith("@"), *a.split("=", 1)[1].rsplit(":", 1)) for a in sys.argv[4:]]
op = lambda p: gzip.open(p, "rt") if p.endswith(".gz") else open(p)
CH = [str(c) for c in range(1, 20)] + ["X"]


def binom_p(k, n):   # two-sided exact binomial, p = 0.5
    if n == 0:
        return 1.0
    lg = [math.lgamma(n + 1) - math.lgamma(i + 1) - math.lgamma(n - i + 1) - n * math.log(2) for i in range(n + 1)]
    pk = lg[min(k, n - k)]
    return min(1.0, sum(math.exp(v) for v in lg if v <= pk + 1e-9))


if abs(binom_p(0, 10) - 2 / 1024) > 1e-12 or abs(binom_p(5, 10) - 1) > 1e-9 or abs(binom_p(1, 10) - 22 / 1024) > 1e-12:
    sys.exit("FATAL: binomial test known answer")


def seg_load(p, m):
    S = {}
    for f in glob.glob(p + ".*.seg.tsv"):
        q = re.match(r"[^.]+\.(.+)\.seg\.tsv$", os.path.basename(f)).group(1)
        if "Cep290" in q:
            continue
        d = collections.defaultdict(list)
        for l in list(open(f))[1:]:
            x, c, a, b, v = l.rstrip("\n").split("\t")
            if x == m:
                d[c.replace("chr", "")].append((int(a), int(b), v))
        S[q.split("_")[0]] = {c: ([s[0] for s in sorted(L)], sorted(L)) for c, L in d.items()}
    if not S:
        sys.exit(f"FATAL: no segments {p}:{m}")
    return S


def at(S, c, p):
    st, L = S.get(c, ((), ()))
    k = bisect.bisect_right(st, p) - 1
    return L[k][2] if k >= 0 and L[k][1] >= p else "U"


rows = [l.rstrip("\n").split("\t") for l in op(TRUTH) if not l.startswith(("#", "@"))]
H, rows = rows[0], [r for r in rows[1:] if r[0] in CH]
GNP = {}   # strain -> [(chr, bp, GN call)]
for j, s in enumerate(H[4:], 4):
    GNP[s] = [(r[0], int(round(float(r[3]) * 1e6)), r[j]) for r in rows if r[j] in ("B", "D")]
BCP = collections.defaultdict(list)
for l in op(BCW):
    x = l.rstrip("\n").split("\t")
    if x[0] != "project" and x[9] in ("B", "D"):
        BCP[x[2]].append((x[3].replace("chr", ""), (int(x[4]) + int(x[5])) // 2, x[9]))
M = {lab: seg_load(p, m) for lab, _, p, m in SRC}
TR = [("GeneNetwork", None), ("BC-BXD", None)] + [(lab, M[lab]) for lab, t, _, _ in SRC if t]
summ, win, chro = [], [], []
for lab, is_t, _, _ in SRC:
    if is_t:
        continue
    S = M[lab]
    for tl, TS in TR:
        n = collections.Counter(); W = collections.defaultdict(collections.Counter); nr = collections.Counter()
        for s in sorted(S):
            pts = sorted(BCP.get(s, []) if tl == "BC-BXD" else GNP.get(s, []), key=lambda t: (CH.index(t[0]) if t[0] in CH else 99, t[1]))
            last = None   # (chr, direction) of the current discordant run
            for c, p, g in pts:
                t = g if TS is None else (at(TS[s], c, p) if s in TS else "U")
                m = at(S[s], c, p)
                if t in ("B", "D") and m in ("B", "D"):
                    k = "agree" if m == t else "mB_tD" if m == "B" else "mD_tB"
                    n[k] += 1
                    if k == "agree":
                        last = None
                    elif last != (c, k):
                        last = (c, k); nr[k] += 1; W[(c, p // 1_000_000)][k] += 1
        if nr["mB_tD"] + nr["mD_tB"] != sum(sum(v.values()) for v in W.values()) or nr["mB_tD"] > n["mB_tD"] or nr["mD_tB"] > n["mD_tB"]:
            sys.exit(f"FATAL: {lab} vs {tl}: windows do not add up")
        b, d, rb, rd = n["mB_tD"], n["mD_tB"], nr["mB_tD"], nr["mD_tB"]
        summ.append((lab, tl, sum(n.values()), n["agree"], b, d, f"{b / (b + d):.4f}" if b + d else "", rb, rd, f"{rb / (rb + rd):.4f}" if rb + rd else "", f"{binom_p(rb, rb + rd):.3g}"))
        ws = [(c, k, v["mB_tD"], v["mD_tB"], binom_p(v["mB_tD"], v["mB_tD"] + v["mD_tB"])) for (c, k), v in W.items() if v["mB_tD"] + v["mD_tB"]]
        ws.sort(key=lambda t: (t[4], CH.index(t[0]) if t[0] in CH else 99, t[1])); m_ = len(ws); q, prev = [0.0] * m_, 1.0
        for i in range(m_ - 1, -1, -1):   # Benjamini-Hochberg
            prev = min(prev, ws[i][4] * m_ / (i + 1)); q[i] = prev
        win += [(lab, tl, c, k, b2, d2, f"{p2:.3g}", f"{q2:.3g}") for (c, k, b2, d2, p2), q2 in zip(ws, q)]
        C = collections.defaultdict(collections.Counter)   # per chromosome: the runs of its windows
        for (c, k), v in W.items():
            C[c].update(v)
        if sum(v["mB_tD"] for v in C.values()) != rb or sum(v["mD_tB"] for v in C.values()) != rd:
            sys.exit(f"FATAL: {lab} vs {tl}: chromosomes do not add up")
        cs = [(c, C[c]["mB_tD"], C[c]["mD_tB"], binom_p(C[c]["mB_tD"], C[c]["mB_tD"] + C[c]["mD_tB"])) for c in CH if C[c]["mB_tD"] + C[c]["mD_tB"]]
        o_ = sorted(range(len(cs)), key=lambda i: cs[i][3]); qc, prev = [0.0] * len(cs), 1.0
        for r in range(len(o_) - 1, -1, -1):   # Benjamini-Hochberg over chromosomes
            prev = min(prev, cs[o_[r]][3] * len(cs) / (r + 1)); qc[o_[r]] = prev
        chro += [(lab, tl, c, b2, d2, f"{b2 / (b2 + d2):.4f}", f"{p2:.3g}", f"{q2:.3g}") for (c, b2, d2, p2), q2 in zip(cs, qc)]
        print(f"{lab} vs {tl}: pairs {sum(n.values())}, discordant {b + d} (method B / truth D {b}, D / B {d}); runs {rb} / {rd}; windows q < 0.05: {sum(x < 0.05 for x in q)} of {m_}", file=sys.stderr)
with open(OUT + ".summary.tsv", "w") as o:
    o.write("method\ttruth\tpoints\tagree\tpoints_method_B_truth_D\tpoints_method_D_truth_B\tpoints_share_B\truns_method_B_truth_D\truns_method_D_truth_B\truns_share_B\tp_runs\n")
    o.writelines("\t".join(map(str, r)) + "\n" for r in summ)
with open(OUT + ".windows.tsv", "w") as o:
    o.write("method\ttruth\tchr\tbin_mb\truns_method_B_truth_D\truns_method_D_truth_B\tp\tq\n")
    o.writelines("\t".join(map(str, r)) + "\n" for r in win)
with open(OUT + ".chroms.tsv", "w") as o:
    o.write("method\ttruth\tchr\truns_method_B_truth_D\truns_method_D_truth_B\truns_share_B\tp\tq\n")
    o.writelines("\t".join(map(str, r)) + "\n" for r in chro)
print(f"wrote {OUT}.summary.tsv, {OUT}.windows.tsv, {OUT}.chroms.tsv", file=sys.stderr)
