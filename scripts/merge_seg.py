"""Merge two segment sources per strain under one rule, on the union of their breakpoints.

Rules: consensus (call where both agree, else nothing), fill (A, B in A's gaps), inside (A inside the regions of
a v2 log for that strain, B elsewhere). Strains are matched by the name before '_'; output named as in A.
Usage: merge_seg.py <rule> <A=dir:src:method> <B=dir:src:method> <out_dir> <out_src> <out_method> [v2_log.tsv]
"""
import bisect, csv, glob, os, sys
from collections import defaultdict
import builtins as _b, gzip as _gz
open = lambda p, m="r", **k: _gz.open(p, m if "b" in m else m.replace("r", "rt").replace("w", "wt"), **k) if str(p).endswith(".gz") else _b.open(p, m, **k)   # .gz read and written transparently
RULE, SA, SB, OD, OS, OM = sys.argv[1:7]
LOG = sys.argv[7] if len(sys.argv) > 7 else None
if RULE not in ("consensus", "fill", "inside") or (RULE == "inside") != bool(LOG):
    sys.exit("FATAL: rule must be consensus, fill, or inside with a v2 log")


def load(spec):
    d, src, m = spec.split(":")
    S = {}
    for fn in glob.glob(f"{d}/{src}.*.seg.tsv"):
        q = os.path.basename(fn)[len(src) + 1:-8]
        L = defaultdict(list)
        for l in open(fn):
            k, c, a, b, v = l.rstrip("\n").split("\t")
            if k == m and v in ("B", "D", "H"):
                L[c].append((int(a), int(b), v))
        S[q] = {c: sorted(v) for c, v in L.items()}
    if not S:
        sys.exit(f"FATAL: no segments for {spec}")
    return S


A, B = load(SA), load(SB)
bkey = {q.split("_")[0]: q for q in B}
reg = defaultdict(list)
if LOG:
    for r in csv.DictReader(open(LOG), delimiter="\t"):
        reg[(r["strain"], "chr" + r["chr"])].append((float(r["start_mb"]) * 1e6, float(r["end_mb"]) * 1e6))


def call_at(L, st_, p):
    k = bisect.bisect_right(st_, p) - 1
    return L[k][2] if k >= 0 and L[k][1] >= p else None


os.makedirs(OD, exist_ok=True)
n = defaultdict(int)
for q, CA in A.items():
    CB = B.get(bkey.get(q.split("_")[0]), {})
    if not CB:
        n["strains without B"] += 1
    out = []
    for c in sorted(set(CA) | set(CB)):
        LA, LB = CA.get(c, []), CB.get(c, [])
        sa, sb = [x[0] for x in LA], [x[0] for x in LB]
        cuts = sorted({x for a, b, _ in LA + LB for x in (a, b + 1)})
        R = reg.get((q.split("_")[0], c), [])
        for a, b in zip(cuts, cuts[1:]):
            va, vb = call_at(LA, sa, a), call_at(LB, sb, a)
            if RULE == "consensus":
                v = va if va and va == vb else None
                n["disagree"] += bool(va and vb and va != vb) * (b - a)
            elif RULE == "fill":
                v = va or vb
            else:
                v = va if any(x <= a < y for x, y in R) else vb
            if v:
                if out and out[-1][0] == c and out[-1][3] == v and out[-1][2] + 1 == a:
                    out[-1][2] = b - 1
                else:
                    out.append([c, a, b - 1, v])
    with open(f"{OD}/{OS}.{q}.seg.tsv", "w") as o:
        o.write("method\tchr\tstart\tend\tcall\n")
        o.writelines(f"{OM}\t{c}\t{a}\t{b}\t{v}\n" for c, a, b, v in out)
    n["strains"] += 1
print(f"{RULE}: " + ", ".join(f"{k} {v}" for k, v in n.items()), file=sys.stderr)
