"""MC segments with PHI calls in the gaps between them: each gap widened by a flank on both sides takes PHI's calls,
the MC segments on its sides are trimmed by the flank; overlapping windows are merged. Chromosome ends outside the first and last MC segment stay uncalled.
Usage: phi_fill.py <mc.seg.tsv> <mc_method> <phi.seg.tsv> <flank_bp> <out.seg.tsv> [max_gap_bp]
Gaps wider than max_gap_bp stay uncalled.
Checks: output sorted and not overlapping; flank 0 keeps every MC bp.
"""
import sys
from collections import defaultdict

MC, MM, PHI, FL, OUT = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), sys.argv[5]
MAXG = int(sys.argv[6]) if len(sys.argv) > 6 else 10 ** 12


def read(p, m=None):
    d = defaultdict(list)
    for l in list(open(p))[1:]:
        x, c, a, b, v = l.rstrip("\n").split("\t")
        if m in (None, x):
            d[c].append((int(a), int(b), v))
    return {c: sorted(L) for c, L in d.items()}


M, P = read(MC, MM), read(PHI)
out, n = [], defaultdict(int)
for c in sorted(M, key=lambda c: (len(c), c)):
    if c not in P:
        continue
    L = M[c]
    win = []
    for i in range(len(L) - 1):   # gap plus flanks, overlaps merged
        lo, hi = L[i][1] + 1 - FL, L[i + 1][0] - 1 + FL
        if lo > hi or L[i + 1][0] - L[i][1] - 1 > MAXG:
            continue
        if win and lo <= win[-1][1] + 1:
            win[-1] = (win[-1][0], max(hi, win[-1][1]))
        else:
            win.append((lo, hi))
    segs = []
    for a, b, v in L:   # MC minus the windows
        for lo, hi in win:
            if lo <= b and hi >= a:
                if a < lo:
                    segs.append((a, lo - 1, v))
                a = hi + 1
        if a <= b:
            segs.append((a, b, v))
    for lo, hi in win:
        n["windows"] += 1
        got = [(max(a, lo), min(b, hi), v) for a, b, v in P[c] if b >= lo and a <= hi]
        n["windows filled"] += bool(got); n["bp filled"] += sum(b - a + 1 for a, b, v in got)
        segs += got
    segs.sort()
    for x, y in zip(segs, segs[1:]):
        if y[0] <= x[1]:
            sys.exit(f"FATAL: overlap {c} {x} {y}")
    out += [(c, a, b, v) for a, b, v in segs]
    n["chromosomes"] += 1
if FL == 0 and sum(b - a + 1 for c, a, b, v in out) < sum(b - a + 1 for c in M if c in P for a, b, v in M[c]):
    sys.exit("FATAL: flank 0 lost MC bp")
with open(OUT, "w") as o:
    o.write("method\tchr\tstart\tend\tcall\n"); o.writelines(f"fill{FL}_{MAXG}\t{c}\t{a}\t{b}\t{v}\n" for c, a, b, v in out)
print(f"flank {FL}, max gap {MAXG}: " + ", ".join(f"{k} {v}" for k, v in n.items()) + f"; segments {len(out)}", file=sys.stderr)
