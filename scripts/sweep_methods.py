"""Every smoothing variant of every arm, scored on tune (even sorted index) and holdout (odd) strains.

Scores: GeneNetwork markers called and disagreeing; genome called; BC-BXD agreement (1 Mb windows, call at the middle);
median B/D switches for F2 and AI strains. A strain without a truth column counts for all scores but GeneNetwork.
Usage: sweep_methods.py <truth.txt[.gz]> <bcbxd_windows.tsv.gz> <out.tsv> <label=dir/prefix>...
Checks: same strain set in every arm; segments sorted and not overlapping per method.
"""
import bisect, glob, gzip, os, re, statistics, sys
from collections import defaultdict

TRUTH, BCW, OUT = sys.argv[1:4]
ARMS = [a.split("=", 1) for a in sys.argv[4:]]
op = lambda p: gzip.open(p, "rt") if p.endswith(".gz") else open(p)
G = 2_633_776_672
AI = ((43, 102), (160, 186))
CH = {"chr%s" % c for c in list(range(1, 20)) + ["X"]}   # as mosaic.py: no chrY, no chrUn
rows = [l.rstrip("\n").split("\t") for l in op(TRUTH) if not l.startswith(("#", "@"))]
col = {h: j for j, h in enumerate(rows[0])}
gn = [("chr" + f[0], int(round(float(f[3]) * 1e6)), f) for f in rows[1:] if "chr" + f[0] in CH]
W = defaultdict(list)
for l in op(BCW):
    x = l.rstrip("\n").split("\t")
    if x[0] != "project" and x[9] in ("B", "D"):
        W[x[2]].append((x[3], (int(x[4]) + int(x[5])) // 2, x[9]))
files = {lab: {re.match(r"[^.]+\.(.+)\.seg\.tsv$", os.path.basename(f)).group(1): f for f in glob.glob(p + ".*.seg.tsv")} for lab, p in ARMS}
strains = sorted(set.intersection(*map(set, files.values())))
if any(set(v) != set(strains) for v in files.values()):
    sys.exit(f"FATAL: strain sets differ: {[len(v) for v in files.values()]}")
grp = {s: "tune" if i % 2 == 0 else "holdout" for i, s in enumerate(strains)}
isai = lambda s: any(a <= int(re.match(r"BXD(\d+)", s).group(1)) <= b for a, b in AI)
print(f"arms {len(ARMS)}, strains {len(strains)}, GeneNetwork markers {len(gn)}, BC-BXD strains {len(W)}", file=sys.stderr)


def at(st, L, p):
    k = bisect.bisect_right(st, p) - 1
    return L[k][2] if k >= 0 and L[k][1] >= p else None


acc = defaultdict(lambda: [0, 0, 0, 0, 0, [], []])   # called, disagree, bp, bc n, bc agree, switches F2, AI
for lab, _ in ARMS:
    for s in strains:
        seg = defaultdict(lambda: defaultdict(list))
        for l in list(open(files[lab][s]))[1:]:
            m, c, a, b, v = l.rstrip("\n").split("\t")
            if v in ("B", "D") and c in CH:
                seg[m][c].append((int(a), int(b), v))
        j = None if "Cep290" in s else col.get(s.split("_")[0])   # as mosaic.py: the Cep290 line has no column
        mk = defaultdict(list)
        if j is not None:
            for c, p, f in gn:
                if f[j] in ("B", "D"):
                    mk[c].append((p, f[j]))
            for P in mk.values():
                P.sort()
        for m, C in seg.items():
            A = acc[(lab, m, grp[s])]
            idx = {}
            for c, L in C.items():
                L.sort()
                if any(y[0] <= x[1] for x, y in zip(L, L[1:])):
                    sys.exit(f"FATAL: {lab} {m} {s} {c} overlapping segments")
                idx[c] = ([x[0] for x in L], L)
                A[2] += sum(b - a + 1 for a, b, _ in L)
            sw = sum(sum(1 for x, y in zip(L, L[1:]) if x[2] != y[2]) for L in C.values())
            A[6 if isai(s) else 5].append(sw)
            for c, P in mk.items():   # markers and segments both sorted: one walk
                L, k = C.get(c, []), 0
                for p, t in P:
                    while k < len(L) and L[k][1] < p:
                        k += 1
                    if k < len(L) and L[k][0] <= p:
                        A[0] += 1; A[1] += L[k][2] != t
            for c, p, t in W.get(s.split("_")[0], []):
                if c in idx:
                    v = at(*idx[c], p)
                    if v:
                        A[3] += 1; A[4] += v == t
    print(f"{lab}: {len({k[1] for k in acc if k[0] == lab})} methods", file=sys.stderr)
n_s = {g: sum(1 for s in strains if grp[s] == g) for g in ("tune", "holdout")}
with open(OUT, "w") as o:
    o.write("arm\tmethod\tgroup\tGN called\tGN disagree\tGN disagree rate\tgenome called\tBC-BXD windows\tBC-BXD agreement\tswitches F2 median\tswitches AI median\n")
    for (lab, m, g), (c, d, bp, bn, ba, f2, ai) in sorted(acc.items()):
        o.write(f"{lab}\t{m}\t{g}\t{c}\t{d}\t{d / c if c else 0:.5f}\t{bp / (G * n_s[g]):.4f}\t{bn}\t{ba / bn if bn else 0:.4f}\t"
                f"{statistics.median(f2) if f2 else ''}\t{statistics.median(ai) if ai else ''}\n")
print(f"wrote {OUT}: {len(acc)} rows", file=sys.stderr)
