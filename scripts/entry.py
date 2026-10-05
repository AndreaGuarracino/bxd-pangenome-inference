"""Founder share and strand over an mm10 window.

Usage: entry.py <chr.rs.gfa> <start> <end>
"""
import sys
import builtins as _b, gzip as _gz
open = lambda p, m="r", **k: _gz.open(p, m if "b" in m else m.replace("r", "rt").replace("w", "wt"), **k) if str(p).endswith(".gz") else _b.open(p, m, **k)   # .gz read and written transparently
g, lo, hi = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
L = {}; P = {}
for l in open(g):
    if l[0] == "S":
        f = l.split("\t", 3); L[f[1]] = len(f[2].rstrip("\n"))
    elif l[0] == "P":
        f = l.split("\t"); P[f[1]] = [("<" if x[-1] == "-" else ">") + x[:-1] for x in f[2].split(",")]
    elif l[0] == "W":
        f = l.rstrip("\n").split("\t")
        P[f"{f[1]}#{f[2]}#{f[3]}"] = [x for x in f[6].replace(">", " >").replace("<", " <").split()]
ref = [k for k in P if k.startswith("mm10#1#" + g.split("/")[0] + ":")]
if len(ref) != 1: sys.exit(f"FATAL: mm10 paths {ref}")
off = int(ref[0].split(":")[1].split("-")[0]) if ":" in ref[0] else 0
pos = {}; p = off
ori = {}
for n in P[ref[0]]:
    pos.setdefault(n[1:], p); ori.setdefault(n[1:], n[0]); p += L[n[1:]]
if p - off != sum(L[n[1:]] for n in P[ref[0]]): sys.exit("FATAL: length")
win = {n for n in pos if pos[n] < hi and pos[n] + L[n] > lo}   # overlap, not start
wbp = sum(L[n] for n in win)
print(f"{g}: mm10 {ref[0]} length {p-off}; window {lo}-{hi}: {len(win)} nodes {wbp} bp")
for k, ns in P.items():
    if k == ref[0]: continue
    s = {n[1:] for n in ns}; sh = sum(L[n] for n in win & s)
    on = [pos[n[1:]] for n in ns if n[1:] in pos]
    inw = [n for n in ns if n[1:] in win]
    same = sum(L[n[1:]] for n in inw if n[0] == ori[n[1:]]); tot = sum(L[n[1:]] for n in inw)
    q = [pos[n[1:]] for n in inw]; up = sum(b > a for a, b in zip(q, q[1:]))
    if tot: print(f"    window: same strand as mm10 {100*same/tot:.2f}% of bp, ascending steps {up} of {len(q)-1}")
    print(f"  {k}: length {sum(L[n[1:]] for n in ns)}  shares {sh} bp of window ({100*sh/max(wbp,1):.2f}%)  first mm10 pos {on[0] if on else None}  min {min(on) if on else None}")
