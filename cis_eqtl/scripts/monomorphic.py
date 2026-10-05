"""Regions where a segment source does not segregate while GeneNetwork does: a systematic error, not one strain's.

At every GeneNetwork marker: share of D among the strains the source calls B or D, and among GeneNetwork's B/D calls (same strains).
Flagged: source D share <= LOW or >= 1-LOW with at least MINN calls, while GeneNetwork's D share lies in [0.2, 0.8].
Flagged markers on one chromosome, same direction, at most MERGE Mb apart merge into a region.
Usage: monomorphic.py <truth.geno> <low> <min_calls> <merge_mb> <out.tsv> <label=dir:src:method>...
"""
import bisect, glob, os, sys
from collections import defaultdict
import builtins as _b, gzip as _gz
open = lambda p, m="r", **k: _gz.open(p, m if "b" in m else m.replace("r", "rt").replace("w", "wt"), **k) if str(p).endswith(".gz") else _b.open(p, m, **k)   # .gz read and written transparently
G, LOW, MINN, MERGE, OUT = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4]), sys.argv[5]
SRC = [x.split("=", 1) for x in sys.argv[6:]]
hdr, mk = None, []
for l in open(G):
    if l[0] in "#@" or not l.strip():
        continue
    f = l.rstrip("\n").split("\t")
    if hdr is None:
        hdr = f
    else:
        mk.append(f)
col = {h: j for j, h in enumerate(hdr)}
o = open(OUT, "w")
o.write("source\tchr\tstart_mb\tend_mb\tmarkers\tsource_call\tsource_D_share\tgn_D_share\tstrains\n")
for lab, spec in SRC:
    d, src, meth = spec.split(":")
    seg = {}
    for fn in glob.glob(f"{d}/{src}.*.seg.tsv"):
        q = os.path.basename(fn).split(".")[1]
        if "Cep290" in q:
            continue
        L = defaultdict(list)
        for l in open(fn):
            m, c, a, b, v = l.rstrip("\n").split("\t")
            if m == meth:
                L[c[3:]].append((int(a), int(b), v))
        seg[q.split("_")[0]] = {c: (sorted(v), [x[0] for x in sorted(v)]) for c, v in L.items()}
    strains = sorted(set(seg) & set(col))
    if len(strains) < 50:
        sys.exit(f"FATAL: {lab}: {len(strains)} strains shared with GeneNetwork")
    flag, nm = [], 0
    for m in mk:
        p, c = int(round(float(m[3]) * 1e6)), m[0]
        sc, gc = [], []
        for q in strains:
            L, st = seg[q].get(c, ([], []))
            k = bisect.bisect_right(st, p) - 1
            v = L[k][2] if k >= 0 and L[k][1] >= p else "U"
            g = m[col[q]]
            if v in "BD" and g in "BD":
                sc.append(v); gc.append(g)
        nm += 1
        if len(sc) < MINN:
            continue
        fs, fg = sc.count("D") / len(sc), gc.count("D") / len(gc)
        if (fs <= LOW or fs >= 1 - LOW) and 0.2 <= fg <= 0.8:
            flag.append((c, p, "D" if fs >= 0.5 else "B", fs, fg, len(sc)))
    reg = []                                       # flagged markers, same chromosome and direction, <= MERGE Mb apart
    for f in flag:
        if reg and reg[-1][-1][0] == f[0] and reg[-1][-1][2] == f[2] and f[1] - reg[-1][-1][1] <= MERGE * 1e6:
            reg[-1].append(f)
        else:
            reg.append([f])
    for r in reg:
        o.write(f"{lab}\t{r[0][0]}\t{r[0][1] / 1e6:.3f}\t{r[-1][1] / 1e6:.3f}\t{len(r)}\t{r[0][2]}\t{sum(x[3] for x in r) / len(r):.3f}\t{sum(x[4] for x in r) / len(r):.3f}\t{min(x[5] for x in r)}\n")
    print(f"{lab}: strains {len(strains)}, markers {nm}, flagged {len(flag)} in {len(reg)} regions, {sum(r[-1][1] - r[0][1] for r in reg) / 1e6:.2f} Mb between first and last flagged marker", file=sys.stderr)
o.close()
