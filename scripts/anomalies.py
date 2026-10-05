"""Sample identity checks for the mosaic page, all computed from files.

1. Each of our strains against every GeneNetwork column (F1 columns left out): own, best, second agreement at markers
   where both call B or D.
2. GeneNetwork columns that agree with each other at >= GN_MIN (possible duplicated columns).
3. Pairs of our strains whose 100 kb bin calls differ at <= OUR_MAX of bins both call B or D; median nearest-pair share.
Usage: anomalies.py <truth.geno> <dir:src:method> <gn_min> <our_max> <out.json>
"""
import bisect, glob, json, os, statistics as st, sys
from collections import defaultdict
import numpy as np
import builtins as _b, gzip as _gz
open = lambda p, m="r", **k: _gz.open(p, m if "b" in m else m.replace("r", "rt").replace("w", "wt"), **k) if str(p).endswith(".gz") else _b.open(p, m, **k)   # .gz read and written transparently
G, SPEC, GN_MIN, OUR_MAX, OUT = sys.argv[1], sys.argv[2], float(sys.argv[3]), float(sys.argv[4]), sys.argv[5]
hdr, mk = None, []
for l in open(G):
    if l[0] in "#@" or not l.strip():
        continue
    f = l.rstrip("\n").split("\t")
    if hdr is None:
        hdr = f
    else:
        mk.append(("chr" + f[0], int(round(float(f[3]) * 1e6)), f))
cols = [(j, s) for j, s in enumerate(hdr[4:], 4) if s.startswith("BXD") and "x" not in s]
d, src, meth = SPEC.split(":")
S = {}
for fn in glob.glob(f"{d}/{src}.*.seg.tsv"):
    q = os.path.basename(fn).split(".")[1]
    L = defaultdict(list)
    for l in open(fn):
        m, c, a, b, v = l.rstrip("\n").split("\t")
        if m == meth:
            L[c].append((int(a), int(b), v))
    S[q] = {c: sorted(v) for c, v in L.items()}
if not S:
    sys.exit(f"FATAL: no segments for {SPEC}")
name = lambda q: "BXD24-Cep290" if "Cep290" in q else q.split("_")[0]


def at(q, c, p):
    L = S[q].get(c, [])
    k = bisect.bisect_right([x[0] for x in L], p) - 1
    return L[k][2] if k >= 0 and L[k][1] >= p else "U"


own = []
for q in sorted(S):
    calls = [(at(q, c, p), f) for c, p, f in mk]
    calls = [(v, f) for v, f in calls if v in ("B", "D")]
    sc = []
    for j, s in cols:
        both = [(v, f[j]) for v, f in calls if f[j] in ("B", "D")]
        if len(both) >= 1000:
            sc.append((round(sum(v == g for v, g in both) / len(both), 4), s))
    sc.sort(reverse=True)
    o = next((a for a, s in sc if s == name(q)), None)
    own.append([name(q), o, sc[0][1], sc[0][0], sc[1][1], sc[1][0]])
gnp = []
M = {s: [f[j] for _, _, f in mk] for j, s in cols}
for i, (_, a) in enumerate(cols):
    for _, b in cols[i + 1:]:
        both = [(x, y) for x, y in zip(M[a], M[b]) if x in ("B", "D") and y in ("B", "D")]
        if len(both) >= 1000:
            ag = sum(x == y for x, y in both) / len(both)
            if ag >= GN_MIN:
                gnp.append([a, b, round(ag, 4), len(both)])
# our strains on 100 kb bins: 1 = B, 2 = D, 0 = other
chrs = sorted({c for q in S for c in S[q]})
nb = {c: max(b for q in S for _, b, _ in S[q].get(c, [(0, 0, "")])) // 100000 + 1 for c in chrs}
qs = sorted(S)
X = np.zeros((len(qs), sum(nb.values())), dtype=np.int8)
off, o = {}, 0
for c in chrs:
    off[c], o = o, o + nb[c]
for i, q in enumerate(qs):
    for c, L in S[q].items():
        for a, b, v in L:
            if v in ("B", "D"):
                X[i, off[c] + a // 100000: off[c] + b // 100000 + 1] = 1 if v == "B" else 2
ourp, near = [], []
for i in range(len(qs)):
    both = (X[i] > 0) & (X > 0)
    diff = ((X[i] != X) & both).sum(1) / np.maximum(both.sum(1), 1)
    diff[i] = 1
    near.append(float(diff.min()))
    for k in range(i + 1, len(qs)):
        if diff[k] <= OUR_MAX:
            ourp.append([name(qs[i]), name(qs[k]), round(float(diff[k]), 4)])
out = dict(own=own, gn_pairs=gnp, our_pairs=ourp, our_near_median=round(st.median(near), 4), strains=len(qs), gn_columns=len(cols), gn_min=GN_MIN, our_max=OUR_MAX)
json.dump(out, open(OUT, "w"), separators=(",", ":"))
bad = [r for r in own if r[1] is None or r[3] - r[1] > 0.002]
print(f"strains {len(qs)}, GeneNetwork columns {len(cols)}; own column not best {len(bad)}: {[r[0] for r in bad]}", file=sys.stderr)
print(f"GeneNetwork column pairs >= {GN_MIN}: {len(gnp)}; our pairs <= {OUR_MAX}: {len(ourp)}; median nearest {out['our_near_median']}", file=sys.stderr)
if len(own) != len(qs):
    sys.exit("FATAL: strain count mismatch")
