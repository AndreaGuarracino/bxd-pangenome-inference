"""Recombination deserts: long intervals where no BXD strain switches B/D, in a GeneNetwork-format genotype file.

A B6 x D2 inversion blocks crossovers in the F1, so every BXD strain keeps one parent across it.
Per chromosome: switches between consecutive B/D calls of each strain; gaps between switches; expected switches = length x chromosome rate; P(0) Poisson.
Usage: rec_deserts.py <geno.txt> <out.tsv>
"""
import collections, math, sys

GENO, OUT = sys.argv[1:3]
rows = [l.rstrip("\n").split("\t") for l in open(GENO) if l[0] not in "#@"]
cols = [j for j, h in enumerate(rows[0][4:], 4) if h.startswith("BXD") and "F1" not in h]
M = collections.defaultdict(list)
for r in rows[1:]:
    M[r[0]].append((float(r[3]), [r[j] for j in cols]))
res, nsw = [], 0
for c, ms in M.items():
    ms.sort()
    last, sw = {}, []
    for p, g in ms:
        for i, x in enumerate(g):
            if x in "BD":
                if i in last and last[i][0] != x:
                    sw.append((last[i][1] + p) / 2)
                last[i] = (x, p)
    sw.sort(); nsw += len(sw)
    rate = len(sw) / (ms[-1][0] - ms[0][0])
    pts = [ms[0][0]] + sw + [ms[-1][0]]
    for a, b in zip(pts, pts[1:]):
        res.append((c, a, b, sum(a < p < b for p, _ in ms), (b - a) * rate))
print(f"strains {len(cols)}, markers {len(rows) - 1}, switches {nsw}, intervals {len(res)}")
# known answer: intervals tile each chromosome
for c, ms in M.items():
    t = sum(b - a for cc, a, b, _, _ in res if cc == c)
    if abs(t - (ms[-1][0] - ms[0][0])) > 1e-6:
        sys.exit(f"FATAL: chr{c} intervals sum to {t}, span {ms[-1][0] - ms[0][0]}")
if len(cols) < 100 or nsw == 0:
    sys.exit(f"FATAL: {len(cols)} strains, {nsw} switches")
res.sort(key=lambda z: -z[4])
with open(OUT, "w") as f:
    f.write("chr\tstart_mb\tend_mb\tlength_mb\tmarkers_inside\texpected_switches\tp_zero\n")
    f.writelines(f"{c}\t{a:.3f}\t{b:.3f}\t{b - a:.3f}\t{n}\t{e:.1f}\t{math.exp(-e):.2e}\n" for c, a, b, n, e in res)
for c, a, b, n, e in res[:10]:
    print(f"chr{c}\t{a:.2f}-{b:.2f} Mb\t{n} markers inside\texpected {e:.1f}\tP(0) {math.exp(-e):.1e}")
