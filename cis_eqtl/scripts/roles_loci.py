"""Loci file (multi.py format) from a votes file, with separate anchor, confirm and veto cuts (as sweep.py roles).

Anchor votes (near peak, -logP and sd >= anchor cut) of one strain within MERGE Mb form a locus. Evidence = anchor votes, plus votes
>= confirm cut with an anchor call, plus opposite votes >= veto cut, all within MERGE Mb of the locus. Column confident: >= min_datasets
confirm, no veto, one parent only; the evidence-only rule (>= 2 datasets with the call, none against) equals it when min_datasets is 2.
Checks: @label=dir:src:method sources are not columns; confident loci are scored against them. Writes <out>.rule.json for the page:
cuts, candidate loci (every vote), confident loci, datasets, and each check.
Usage: roles_loci.py <votes.tsv.gz> <exclude,list|-> <merge_mb> <anchor lp,sd> <confirm lp,sd> <veto lp,sd> <min_datasets> <truth.geno> <out.loci.tsv> <label=dir:src:method>... [@label=dir:src:method]...
"""
import bisect, glob, gzip, json, os, sys
from collections import defaultdict

VOTES, EXCL, MERGE, AN, CF, VT, K, G, OUT = sys.argv[1:10]
K = int(K)
SRC = [a.split("=", 1) for a in sys.argv[10:] if a[0] != "@"]
CHK = [a[1:].split("=", 1) for a in sys.argv[10:] if a[0] == "@"]
EXCL, MERGE = set(EXCL.split(",")) - {"-"}, float(MERGE) * 1e6
AN, CF, VT = ([float(x) for x in a.split(",")] for a in (AN, CF, VT))


def seg_load(spec):
    d, src, meth = spec.split(":")
    S = {}
    for fn in glob.glob(f"{d}/{src}.*.seg.tsv"):
        q = os.path.basename(fn).split(".")[1]
        if "Cep290" in q:
            continue
        L = defaultdict(list)
        for l in open(fn):
            m, c, a, b, v = l.rstrip("\n").split("\t")
            if m == meth:
                L[c[3:]].append((int(a), int(b), v))
        S[q.split("_")[0]] = {c: (sorted(v), [x[0] for x in sorted(v)]) for c, v in L.items()}
    if not S:
        sys.exit(f"FATAL: no segments for {spec}")
    return S


def seg_at(S, q, c, p):
    L, st_ = S.get(q, {}).get(c, ([], []))
    k = bisect.bisect_right(st_, p) - 1
    return L[k][2] if k >= 0 and L[k][1] >= p else "U"


# GeneNetwork at a locus: both flanking markers agree, else X
rows = [l.rstrip("\n").split("\t") for l in (gzip.open(G, "rt") if G.endswith(".gz") else open(G)) if l[0] not in "#@" and l.strip()]
col = {h: j for j, h in enumerate(rows[0])}
gpos = defaultdict(list)
for m in rows[1:]:
    gpos[m[0]].append((int(round(float(m[3]) * 1e6)), m))
for c in gpos:
    gpos[c].sort(key=lambda x: x[0])
gkey = {c: [x[0] for x in L] for c, L in gpos.items()}


def gn_at(q, c, p):
    if q not in col:
        return "-"
    L = gpos.get(c, [])
    k = bisect.bisect_right(gkey.get(c, []), p)
    calls = [x[1][col[q]] for x in L[max(0, k - 1):k + 1] if x[1][col[q]] in "BDH"]
    return calls[0] if calls and len(set(calls)) == 1 else "X" if calls else "U"


srcs = [(lab, seg_load(spec)) for lab, spec in SRC]
chks = [(lab, seg_load(spec), [0, 0]) for lab, spec in CHK]
V = defaultdict(list)   # (strain, chr) -> (bp, dataset, gene, call, logp, sep, probe)
with gzip.open(VOTES, "rt") as f:
    next(f)
    for l in f:
        q, c, p, ds, gene, probe, call, sdm, lp, sep, near, _pos = l.rstrip("\n").split("\t")
        if near == "1" and ds not in EXCL:
            V[(q, c)].append((int(p), ds, gene, call, float(lp), float(sep), probe))
print(f"strain x chr {len(V)}, votes {sum(map(len, V.values()))}, excluded {sorted(EXCL)}", file=sys.stderr)
ok = lambda v, cut: v[4] >= cut[0] and v[5] >= cut[1]
n = conf = cand = 0
with open(OUT, "w") as o:
    o.write("strain\tchr\tstart_mb\tend_mb\tdatasets\tgenes\tvotes_B\tvotes_D\tcall\tgenenetwork\t" + "\t".join(l for l, _ in srcs) + "\tevidence\tconfident\n")
    for (q, c), L in sorted(V.items()):
        L.sort()
        P = [v[0] for v in L]
        groups = []
        cand += sum(1 for i in range(len(P)) if i == 0 or P[i] - P[i - 1] > MERGE)   # candidates: every vote pooled
        for v in (v for v in L if ok(v, AN)):
            if groups and v[0] - groups[-1][-1][0] <= MERGE:
                groups[-1].append(v)
            else:
                groups.append([v])
        for g in groups:
            W = L[bisect.bisect_left(P, g[0][0] - MERGE):bisect.bisect_right(P, g[-1][0] + MERGE)]
            A = {v[3] for v in g}
            cf = {x: {v for v in W if v[3] == x and ok(v, CF)} for x in A}
            vt = {x: {v for v in W if v[3] != x and ok(v, VT)} for x in A}
            win = [x for x in A if not vt[x] and len({v[1] for v in cf[x]}) >= K]
            # confident: winner's votes only; else every vote that decided
            E = sorted(cf[win[0]]) if len(win) == 1 else sorted(set(g).union(*cf.values(), *vt.values()))
            nb, nd = sum(v[3] == "B" for v in E), sum(v[3] == "D" for v in E)
            call = "B" if nb > nd else "D" if nd > nb else "tie"
            a, b = g[0][0], g[-1][0]
            mid = (a + b) // 2
            sc = [seg_at(S, q, c, mid) for _, S in srcs]
            ev = ",".join(f"{v[1]}:{v[2]}@{v[0] / 1e6:.3f}:{v[3]}" for v in E)
            o.write(f"{q}\t{c}\t{a / 1e6:.3f}\t{b / 1e6:.3f}\t{len({v[1] for v in E})}\t{len({v[2] for v in E})}\t{nb}\t{nd}\t{call}\t{gn_at(q, c, mid)}\t" + "\t".join(sc) + f"\t{ev}\t{int(len(win) == 1)}\n")
            n += 1
            dB, dD = {v[1] for v in E if v[3] == "B"}, {v[1] for v in E if v[3] == "D"}
            if (len(win) == 1) != ((len(dB) >= K and not dD) or (len(dD) >= K and not dB)):
                sys.exit(f"FATAL: {q} chr{c} {a}: confident column disagrees with its evidence")
            if len(win) == 1:
                conf += 1
                for _, S, k in chks:
                    x = seg_at(S, q, c, mid)
                    if x in ("B", "D"):
                        k[0] += 1; k[1] += x != call
print(f"loci (strain x locus) {n}, confident (>= {K} datasets, none against) {conf}", file=sys.stderr)
if n == 0 or conf == 0 or cand < n:
    sys.exit(f"FATAL: loci {n}, confident {conf}, candidates {cand}")
nds = len({v[1] for L in V.values() for v in L})
minv = [min(v[4] for L in V.values() for v in L), min(v[5] for L in V.values() for v in L)]
for lab, _, (m, e) in chks:
    print(f"  {lab}: compared {m}, against {e} ({e / max(m, 1):.4f})", file=sys.stderr)
print(f"candidate loci (every vote, -logP >= {minv[0]:.2f}, >= {minv[1]:.2f} sd) {cand}; datasets {nds}", file=sys.stderr)
json.dump(dict(anchor=AN, confirm=CF, veto=VT, merge_mb=MERGE / 1e6, min_datasets=K, min_vote=[round(x, 2) for x in minv], datasets=nds, excluded=sorted(EXCL),
               candidates=cand, loci=n, confident=conf, checks={lab: k for lab, _, k in chks}), open(OUT.replace(".loci.tsv", "") + ".rule.json", "w"))
