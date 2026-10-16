"""Every cis gene of every expression dataset, for the page's Manhattan plot: position, -logP, group separation, used or not.

A probe set is used when its -logP >= 15, one of its votes separates the groups by >= 3 sd, and its dataset:gene@Mb is in the confident loci evidence.
Per dataset: [chr, Mb, -logP, max separation in sd, used, gene], one row per probe set (best -logP kept).
Usage: manhattan.py <votes.tsv.gz> <loci.tsv.gz> <out.json>
"""
import csv, json, sys
from collections import defaultdict
import builtins as _b, gzip as _gz
open = lambda p, m="r", **k: _gz.open(p, m if "b" in m else m.replace("r", "rt").replace("w", "wt"), **k) if str(p).endswith(".gz") else _b.open(p, m, **k)   # .gz read and written transparently

VOTES, LOCI, OUT = sys.argv[1:4]
used = {e.rsplit(":", 1)[0] for r in csv.DictReader(open(LOCI), delimiter="\t") for e in r["evidence"].split(",")}
G = {}
for r in csv.DictReader(open(VOTES), delimiter="\t"):
    k = (r["dataset"], r["probe"])
    lp, sep = float(r["logp"]), float(r["sep_sd"])
    if k not in G:
        mb = round(int(r["bp"]) / 1e6, 3)
        G[k] = [r["chr"], mb, lp, sep, 0, r["gene"], f"{r['dataset']}:{r['gene']}@{mb:.3f}" in used]
    else:
        G[k][3] = max(G[k][3], sep)
for v in G.values():
    v[4] = int(v[6] and v[2] >= 15 and v[3] >= 3)
out = defaultdict(list)
for (d, _), v in G.items():
    out[d].append([v[0], v[1], round(v[2], 1), round(v[3], 1), v[4], v[5]])
n, u = len(G), sum(v[4] for v in G.values())
nd = sum(1 for d in out if any(x[4] for x in out[d]))
print(f"datasets {len(out)}, with used genes {nd}; dataset x probe set {n}, used {u}")
miss = used - {f"{d}:{v[5]}@{v[1]:.3f}" for (d, _), v in G.items() if v[4]}
print(f"confident loci keys {len(used)}, without a used probe set {len(miss)}")
if u == 0 or nd == 0 or miss:
    sys.exit("FATAL: no gene matched the confident loci evidence")
json.dump(out, open(OUT, "w"), separators=(",", ":"))
