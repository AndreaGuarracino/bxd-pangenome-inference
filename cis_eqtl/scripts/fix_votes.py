"""Corrected copy of the cis-eQTL votes: sample fixes sent to GeneNetwork applied.

Usage: fix_votes.py <votes.tsv.gz> <fixes.tsv> <out.tsv.gz>   (fixes: strain, dataset, action remove|relabel, new)
Checks: every fix matches >= 1 vote row; a relabel swaps names, so row counts change only by removals.
"""
import collections, gzip, sys

VOTES, FIX, OUT = sys.argv[1:4]
F = {}
for l in list(open(FIX))[1:]:
    s, d, a, n = l.rstrip("\n").split("\t")[:4]
    if a not in ("remove", "relabel") or (a == "relabel") != bool(n):
        sys.exit(f"FATAL: bad fix {s} {d} {a} {n}")
    F[(s, d)] = (a, n)
hit, n_in, n_out = collections.Counter(), 0, 0
with gzip.open(VOTES, "rt") as i, gzip.open(OUT, "wt", compresslevel=9) as o:
    o.write(i.readline())
    for l in i:
        n_in += 1
        x = l.split("\t", 4)
        f = F.get((x[0], x[3]))
        if f:
            hit[(x[0], x[3])] += 1
            if f[0] == "remove":
                continue
            l = f[1] + l[len(x[0]):]
        o.write(l); n_out += 1
miss = [k for k in F if not hit[k]]
if miss:
    sys.exit(f"FATAL: fixes without votes {miss}")
rm = sum(v for k, v in hit.items() if F[k][0] == "remove")
if n_in - n_out != rm:
    sys.exit(f"FATAL: rows {n_in} - {n_out} != removed {rm}")
for k, v in sorted(hit.items()):
    print(f"{k[0]}\t{k[1]}\t{F[k][0]}{' -> ' + F[k][1] if F[k][1] else ''}\t{v} votes", file=sys.stderr)
print(f"votes in {n_in}, out {n_out}, removed {rm}, relabelled {sum(hit.values()) - rm}", file=sys.stderr)
