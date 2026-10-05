"""Call B or D in non-segregating regions from the DNA alone, by a local two-cluster split of the B-minus-D k-mer score.

Per window: strains sorted by score (B share seen minus D share seen); the split is the largest gap between neighbours.
Resolved when both clusters hold >= MINC strains and the gap is > K times the larger cluster sd; the higher cluster is B.
GeneNetwork is read only to report agreement, never to call.
Usage: recal.py <dna.tsv> <truth.geno> <min_cluster> <k> <out.tsv>
"""
import csv, statistics as st, sys
from collections import defaultdict
import builtins as _b, gzip as _gz
open = lambda p, m="r", **k: _gz.open(p, m if "b" in m else m.replace("r", "rt").replace("w", "wt"), **k) if str(p).endswith(".gz") else _b.open(p, m, **k)   # .gz read and written transparently
DNA, G, MINC, K, OUT = sys.argv[1], sys.argv[2], int(sys.argv[3]), float(sys.argv[4]), sys.argv[5]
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
W, info, none = defaultdict(list), {}, defaultdict(list)
for r in csv.DictReader(open(DNA), delimiter="\t"):
    info[r["id"]] = (r["chr"], float(r["start_mb"]), float(r["end_mb"]))
    if r["B_frac"] != "NA" and r["D_frac"] != "NA":
        W[r["id"]].append((float(r["B_frac"]) - float(r["D_frac"]), r["strain"]))
    else:
        none[r["id"]].append(r["strain"])          # no founder k-mers: written as U
o = open(OUT, "w")
o.write("id\tchr\tstart_mb\tend_mb\tstrain\tscore\tcall\tgn\n")
s = open(OUT.replace(".tsv", ".summary.tsv"), "w")
s.write("id\tstrains\tresolved\tsplit\tgap\tsd_B\tsd_D\tn_B\tn_D\tgn_compared\tgn_agree\n")
nres = nag = ncmp = 0
for w, L in W.items():
    c, a, b = info[w]
    L.sort()
    gaps = [(L[i + 1][0] - L[i][0], i) for i in range(len(L) - 1)]
    gap, i = max(gaps) if gaps else (0, -1)
    lo, hi = [x for x, _ in L[:i + 1]], [x for x, _ in L[i + 1:]]
    ok = len(lo) >= MINC and len(hi) >= MINC and gap > K * max(st.pstdev(lo), st.pstdev(hi), 1e-3)
    nres += ok
    cmp_ = agree = 0
    for x, q in L:
        call = ("B" if x > L[i][0] else "D") if ok else "U"
        gn = "".join(sorted({m[col[q]] for m in mk if m[0] == c and a <= float(m[3]) <= b} & {"B", "D"})) if q in col else "-"
        if ok and gn in ("B", "D"):
            cmp_ += 1; agree += call == gn
        o.write(f"{w}\t{c}\t{a}\t{b}\t{q}\t{x:.4f}\t{call}\t{gn}\n")
    ncmp += cmp_; nag += agree
    s.write(f"{w}\t{len(L)}\t{'yes' if ok else 'no'}\t{(L[i][0] + L[i + 1][0]) / 2 if gaps else 0:.4f}\t{gap:.4f}\t{st.pstdev(hi) if hi else 0:.4f}\t{st.pstdev(lo) if lo else 0:.4f}\t{len(hi)}\t{len(lo)}\t{cmp_}\t{agree}\n")
for w, qs in none.items():
    c, a, b = info[w]
    for q in qs:
        o.write(f"{w}\t{c}\t{a}\t{b}\t{q}\tNA\tU\t\n")
    if w not in W:
        s.write(f"{w}\t0\tno evidence\t\t\t\t\t0\t0\t0\t0\n")
o.close(); s.close()
if not W:
    sys.exit("FATAL: no window with k-mer evidence")
print(f"windows {len(info)}, with evidence {len(W)}, resolved {nres}; strain calls compared with GeneNetwork {ncmp}, agree {nag} ({nag / max(ncmp, 1):.4f})")
