"""Founder-diagnostic nodes per 10 kb of mm10, and callable span far from markers.

Usage: node_density.py <meta_mm10.tsv> <node_len.npy> <geno>
"""
import bisect, sys
from collections import defaultdict
import numpy as np
import builtins as _b, gzip as _gz
open = lambda p, m="r", **k: _gz.open(p, m if "b" in m else m.replace("r", "rt").replace("w", "wt"), **k) if str(p).endswith(".gz") else _b.open(p, m, **k)   # .gz read and written transparently

W = 10000
L = np.load(sys.argv[2])
n, bp, top = defaultdict(int), defaultdict(int), defaultdict(int)
with open(sys.argv[1]) as fh:
    fh.readline()
    for line in fh:
        nid, ty, c, p = line.rstrip("\n").split("\t")
        k = (c, int(p) // W)
        n[k] += 1; bp[k] += int(L[int(nid) - 1])   # array is 0-based
        top[c] = max(top[c], k[1])
keys = [(c, w) for c in top for w in range(top[c] + 1)]
v = np.array([n[k] for k in keys]); b = np.array([bp[k] for k in keys])
if len(keys) < 200_000:
    sys.exit(f"FATAL: {len(keys)} windows, expected over 200000 for mm10 chr1-19+X")
print(f"windows {len(keys)}  B+D nodes: median {np.median(v):.0f}, zero {(v == 0).mean():.4f}  "
      f"diagnostic bp: median {np.median(b):.0f}")

mk = defaultdict(list)
for line in open(sys.argv[3]):
    f = line.split("\t")
    if not line.startswith(("#", "@", "Chr")):
        mk[f[0]].append(int(round(float(f[3]) * 1e6)))
for c in mk:
    mk[c].sort()
dist = []
for c, w in keys:
    m, x = mk.get(c), w * W + W // 2
    j = bisect.bisect_left(m, x) if m else 0
    dist.append(min(abs(m[i] - x) for i in (j - 1, j) if 0 <= i < len(m)) if m else np.inf)
dist = np.array(dist)
for t in (500_000, 1_000_000):
    s = (dist > t) & (v > 0)
    print(f"nearest marker > {t // 1000} kb: {(dist > t).sum()} windows, callable {s.sum()} = {s.sum() * W / 1e6:.1f} Mb")
