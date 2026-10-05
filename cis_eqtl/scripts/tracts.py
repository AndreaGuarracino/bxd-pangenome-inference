"""Tracts where a strain's expression disagrees with its genotype, genome-wide, no smoothing.

Per strain and chromosome, cis genes in order: each gene's expression call (B or D, by
the nearer of the B and D strain means at its peak marker, the strain left out) against
the strain's genotype there. A tract runs from a disagreeing gene to a later disagreeing
gene, holds at least N distinct disagreeing genes, and at least FRAC of its genes disagree; tracts
are taken greedily, longest first, without overlap.
A tract holds one direction only (every disagreeing gene says the same) and no gap
between consecutive genes above GAP Mb; a region with tracts in >= REC strains is a complex locus.
Usage: tracts.py <expr.txt> <bimbam_dir> <best.tsv> <traits.json> <min_logp> <min_diff> <N> <frac> <gap_mb> <recurrent> <exclude,...> <out.tsv>
"""
import json, statistics as st, sys
from collections import defaultdict
import builtins as _b, gzip as _gz
open = lambda p, m="r", **k: _gz.open(p, m if "b" in m else m.replace("r", "rt").replace("w", "wt"), **k) if str(p).endswith(".gz") else _b.open(p, m, **k)   # .gz read and written transparently

EXPR, BIM, BEST, TRAITS, P, DF, N, FR, GAP, REC, EXC, OUT = sys.argv[1:13]
P, DF, N, FR, GAP, REC = float(P), float(DF), int(N), float(FR), float(GAP), int(REC)
EXC = set(EXC.split(","))
S = [l.strip() for l in open(f"{BIM}/samples.txt")]
G = {}
for l in open(f"{BIM}/geno.txt"):
    f = l.rstrip("\n").split(",")
    G[f[0]] = {s: {"0": "B", "2": "D"}[v] for s, v in zip(S, f[3:]) if v in ("0", "2")}
T = {t["Name"]: t for t in json.load(open(TRAITS))}
best = {}
for l in open(BEST):
    p, v, m, _ = l.rstrip("\n").split("\t")
    if float(v) >= P and p in T and m in G:
        best[p] = m
eh, E = None, {}
for l in open(EXPR):
    if l.startswith("ProbeSet"):
        eh = l.rstrip("\n").split("\t")
    elif eh:
        f = l.rstrip("\n").split("\t")
        if len(f) == len(eh) and f[0] in best:
            E[f[0]] = {s: float(x) for s, x in zip(eh, f) if s in S and x not in ("", "x")}
strains = [s for s in S if s not in EXC]
print(f"cis probe sets with -logP >= {P:g}: {len(best)}; strains {len(strains)} (excluded {sorted(EXC & set(S))})")

rows = []
ntr, ncall = 0, []
for q in strains:
    calls = defaultdict(list)
    for p, m in best.items():
        if q not in E[p] or q not in G[m]:
            continue
        b = [E[p][s] for s, g in G[m].items() if s != q and g == "B" and s in E[p]]
        d = [E[p][s] for s, g in G[m].items() if s != q and g == "D" and s in E[p]]
        if len(b) < 5 or len(d) < 5 or abs(st.mean(b) - st.mean(d)) < DF:
            continue
        e = "B" if abs(E[p][q] - st.mean(b)) < abs(E[p][q] - st.mean(d)) else "D"
        t = T[p]
        calls[str(t["Chr"])].append((t["Mb"], t["Symbol"], e, G[m][q]))
    ncall.append(sum(len(v) for v in calls.values()))
    for c, L in calls.items():
        L.sort()
        dis = [i for i, x in enumerate(L) if x[2] != x[3]]
        cand = []
        for a in dis:
            for z in dis:
                if z < a:
                    continue
                seg = L[a:z + 1]
                if L[a][2] != L[z][2] or any(y[0] - x[0] > GAP for x, y in zip(seg, seg[1:])):
                    continue
                dseg = [x for x in seg if x[2] != x[3]]
                nd = len({x[1] for x in dseg})          # distinct genes, not probe sets
                if nd >= N and len(dseg) / len(seg) >= FR and len({x[2] for x in dseg}) == 1:
                    cand.append((nd, len(seg), a, z))
        used = set()
        for nd, n, a, z in sorted(cand, reverse=True):
            if used & set(range(a, z + 1)):
                continue
            used |= set(range(a, z + 1))
            seg = L[a:z + 1]
            dg = [x for x in seg if x[2] != x[3]]
            gt = "".join(sorted({x[3] for x in dg}))
            ex = "".join(sorted({x[2] for x in dg}))
            rows.append([q, c, seg[0][0], seg[-1][0], len(seg), len(dg), len(seg) - len(dg), gt, ex,
                         ",".join(x[1] for x in dg), ",".join(x[1] for x in seg if x[2] == x[3])])
            ntr += 1
# complex loci: overlapping tracts in >= REC strains
for r in rows:
    k = {x[0] for x in rows if x[1] == r[1] and x[2] <= r[3] + 0.5 and x[3] >= r[2] - 0.5}
    r.append("complex" if len(k) >= REC else "strain")
out = open(OUT, "w")
out.write("strain\tchr\tstart_mb\tend_mb\tgenes\tdisagree\tagree\tgenotype\texpression\tdisagreeing_genes\tagreeing_genes\tclass\n")
for r in sorted(rows, key=lambda r: (r[11], -r[5])):
    out.write("\t".join(f"{x:.3f}" if isinstance(x, float) else str(x) for x in r) + "\n")
out.close()
print(f"strain-specific tracts {sum(r[11] == 'strain' for r in rows)}, in complex loci {sum(r[11] == 'complex' for r in rows)}")
if not ncall or min(ncall) == 0:
    sys.exit(f"FATAL: a strain has no calls ({min(ncall) if ncall else 'none'})")
print(f"calls per strain {min(ncall)}-{max(ncall)}, median {st.median(ncall)}; tracts with >= {N} disagreeing genes and >= {FR:.0%} disagreeing: {ntr}")
