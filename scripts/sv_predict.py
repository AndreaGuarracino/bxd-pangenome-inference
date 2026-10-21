"""Founder structural variants predicted per strain from its B/D mosaic: a strain carries a DBA/2J variant where it is D.

Call at the variant's start, middle and end; carried = D at all three, absent = B at all three, else mixed/unknown.
Usage: sv_predict.py <seg_dir/prefix:method> <out.tsv> <type=sv.tsv>...   (sv.tsv: chr, start, end, length, ...)
Checks: every strain file parses; counts per variant add up to the strain number.
"""
import bisect, collections, glob, os, re, sys

SEG, OUT = sys.argv[1], sys.argv[2]
pre, meth = SEG.rsplit(":", 1)
SV = [(t, *l.split("\t")[:4]) for a in sys.argv[3:] for t, p in [a.split("=", 1)] for l in list(open(p))[1:]]
strains = {}
for f in sorted(glob.glob(pre + ".*.seg.tsv")):
    d = collections.defaultdict(list)
    for l in list(open(f))[1:]:
        m, c, a, b, v = l.rstrip("\n").split("\t")
        if m == meth and v in ("B", "D"):
            d[c].append((int(a), int(b), v))
    strains[re.match(r"[^.]+\.(.+)\.seg\.tsv$", os.path.basename(f)).group(1)] = {c: ([x[0] for x in sorted(L)], sorted(L)) for c, L in d.items()}


def at(S, c, p):
    st, L = S.get(c, ((), ()))
    k = bisect.bisect_right(st, p) - 1
    return L[k][2] if k >= 0 and L[k][1] >= p else "U"


rows, summ = [], []
for t, c, a, b, ln in SV:
    a, b = int(a), int(b)
    n = collections.Counter()
    for s, S in strains.items():
        cs = {at(S, c, a), at(S, c, (a + b) // 2), at(S, c, b)}
        call = "carried" if cs == {"D"} else "absent" if cs == {"B"} else "unknown" if cs == {"U"} else "mixed"
        n[call] += 1
        rows.append((t, c, a, b, s, call))
    if sum(n.values()) != len(strains):
        sys.exit(f"FATAL: {t} {c}:{a}-{b} counts {dict(n)} != {len(strains)} strains")
    summ.append((t, c, a, b, ln, n["carried"], n["absent"], n["mixed"], n["unknown"]))
with open(OUT, "w") as o:
    o.write("type\tchr\tstart\tend\tstrain\tprediction\n")
    o.writelines("\t".join(map(str, r)) + "\n" for r in rows)
print("type\tchr\tstart\tend\tlength\tcarried\tabsent\tmixed\tunknown")
for r in summ:
    print("\t".join(map(str, r)))
print(f"strains {len(strains)}, variants {len(SV)}; wrote {OUT}", file=sys.stderr)
