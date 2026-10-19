"""PHI genome for one strain: blocks and whole chromosomes stitched into one segment file, then scored with other methods.

A whole-chromosome result wins over blocks. Overlapping blocks are cut at the middle of their overlap; bp where two
neighbouring blocks both call and disagree are counted. Each method is scored on the chromosomes PHI covers:
GeneNetwork markers called and disagreeing, bp disagreeing with GATK segments, genome called, B/D changes.
Usage: phi_eval.py <blocks.tsv> <blocks_dir> <whole_dir> <strain> <truth.txt> <out.seg.tsv> <label=seg.tsv:method>...
"""
import bisect, os, sys

BL, BD, WD, Q, TRUTH, OUT = sys.argv[1:7]
OTHER = [a.split("=", 1) for a in sys.argv[7:]]
CH = dict(zip(["chr%s" % c for c in list(range(1, 20)) + ["X"]], (
    195471971, 182113224, 160039680, 156508116, 151834684, 149736546, 145441459, 129401213,
    124595110, 130694993, 122082543, 120129022, 120421639, 124902244, 104043685, 98207768,
    94987271, 90702639, 61431566, 171031299)))


def read(p, m=None):   # m: keep one method only
    L = [l.rstrip("\n").split("\t") for l in open(p)][1:]
    return [(c, int(a), int(b), v) for x, c, a, b, v in L if m in (None, x)]


def merge(S):   # contiguous equal calls joined; checks order
    out = []
    for c, a, b, v in S:
        if a > b or (out and out[-1][0] == c and a <= out[-1][2]):
            sys.exit(f"FATAL: segment {c}:{a}-{b} reversed or overlapping {out[-1] if out else ''}")
        if out and out[-1][0] == c and out[-1][3] == v and a == out[-1][2] + 1:   # contiguous only
            out[-1] = (c, out[-1][1], b, v)
        else:
            out.append((c, a, b, v))
    return out


# stitch
blocks = {}
for l in open(BL):
    c, a, b = l.split(); blocks.setdefault(c, []).append((int(a), int(b)))
seg, missing, ovl = [], [], [0, 0]
for c in CH:
    w = f"{WD}/phi.{Q}.{c}.nomhaESC.seg.tsv"
    if os.path.exists(w):
        seg += read(w); print(f"{c}: whole chromosome", file=sys.stderr); continue
    B = blocks.get(c, [])
    fs = [f"{BD}/{c}.{a}.{b}.{Q}.seg.tsv" for a, b in B]
    if not B or not all(os.path.exists(f) for f in fs):
        missing.append(c); continue
    R = [read(f) for f in fs]
    for i, (a, b) in enumerate(B):
        lo = a if i == 0 else (a + B[i - 1][1]) // 2
        hi = b if i == len(B) - 1 else (B[i + 1][0] + b) // 2
        seg += [(c, max(x, lo), min(y, hi - 1), v) for _, x, y, v in R[i] if y >= lo and x < hi]
        if i:   # overlap with the block before
            for _, x, y, v in R[i]:
                for _, x2, y2, v2 in R[i - 1]:
                    o = min(y, y2, B[i - 1][1]) - max(x, x2, a)
                    if o > 0:
                        ovl[0] += o; ovl[1] += o * (v != v2)
    print(f"{c}: {len(B)} blocks", file=sys.stderr)
seg = merge(seg)
cov = sorted({s[0] for s in seg}, key=list(CH).index)
with open(OUT, "w") as o:
    o.write("method\tchr\tstart\tend\tcall\n"); o.writelines(f"phi\t{c}\t{a}\t{b}\t{v}\n" for c, a, b, v in seg)
print(f"PHI {Q}: {len(seg)} segments on {len(cov)} chromosomes; missing {missing}; block overlaps both called {ovl[0]} bp, disagree {ovl[1]} bp", file=sys.stderr)
# truth: GeneNetwork markers of this strain
rows = [l.rstrip("\n").split("\t") for l in open(TRUTH) if not l.startswith(("#", "@"))]
j = rows[0].index(Q.split("_")[0])
gn = [("chr" + f[0], int(round(float(f[3]) * 1e6)), f[j]) for f in rows[1:] if f[j] in ("B", "D")]
M = [("PHI", seg)] + [(lab, [s for s in merge(sorted((s for s in read(*p.split(":")) if s[0] in cov), key=lambda s: (list(CH).index(s[0]), s[1]))) if s[0] in cov]) for lab, p in OTHER]
gatk = next((s for lab, s in M if lab == "GATK"), None)


def at(S, c, p):
    L = [s for s in S if s[0] == c]; k = bisect.bisect_right([s[1] for s in L], p) - 1
    return L[k][3] if k >= 0 and L[k][2] >= p else None


print("method\tchromosomes\tGN markers\tcalled\tGN disagree\tGATK bp both\tGATK bp disagree\tgenome called\tB/D changes")
for lab, S in M:
    g = [(c, p, t, at(S, c, p)) for c, p, t in gn if c in cov]
    called = [x for x in g if x[3] in ("B", "D")]
    bad = [x for x in called if x[3] != x[2]]
    both = dis = 0
    for c, a, b, v in (S if gatk and lab != "GATK" else []):
        for c2, a2, b2, v2 in gatk:
            o = min(b, b2) - max(a, a2) + 1
            if c2 == c and o > 0:
                both += o; dis += o * (v != v2)
    bp = sum(b - a + 1 for c, a, b, v in S)
    sw = sum(1 for x, y in zip(S, S[1:]) if x[0] == y[0] and x[3] != y[3])
    print(f"{lab}\t{len({s[0] for s in S})}\t{len(g)}\t{len(called)}\t{len(bad)}\t{both}\t{dis}\t{bp / sum(CH[c] for c in cov):.4f}\t{sw}")
    print(f"{lab} GN disagreements: " + " ".join(f"{c}:{p}" for c, p, *_ in bad), file=sys.stderr)
if missing == list(CH):
    sys.exit("FATAL: no chromosome stitched")
