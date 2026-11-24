"""Calls with an H state against GATK: every 100 kb along the GATK segments called B, D or H, the call of each method (length-weighted).

Usage: h_eval.py <gatk_dir> <tune_strains.txt> <label=dir/prefix:method>...   (tune: one strain name per line; the others are holdout)
Per method and set (tune, holdout, old lines BXD1-BXD42): H recall (our H where GATK H), H precision (GATK H where our H),
B/D agreement where both call B or D, and the share of GATK B/D windows we call H. Checks: every method has the same strains.
Mode reads: h_eval.py reads <gatk_dir> <ad_windows.tsv.gz> <mm10.annot.json> <out.tsv> <label=dir/prefix:method>: at the same points,
the reads GATK saw in that 100 kb window (gatk_seg.py ad): D share = D reads / all reads, depth = reads per SNP / the strain's median
where GATK and the method agree on B or D. Per (GATK, ours) pair: D share and depth, segdup share. <out.tsv>: every point where we call
H and GATK B or D, with the number of strains with such a point in the same 1 Mb. Checks: D share median < 0.05 where both say B,
> 0.95 where both say D, 0.3-0.7 where both say H.
"""
import bisect, collections, glob, os, sys

READS = sys.argv[1] == "reads"
if READS:
    GD, ADW, ANN, OUT, arms, tune = *sys.argv[2:6], sys.argv[6:7], set()
else:
    GD, TUNE, arms = sys.argv[1], sys.argv[2], sys.argv[3:]
    tune = {os.path.basename(l.strip()).split(".")[-2] for l in open(TUNE) if l.strip()}
ARMS = [(a.split("=", 1)[0], *a.split("=", 1)[1].rsplit(":", 1)) for a in arms]


def load(prefix, m):
    S = {}
    for f in glob.glob(prefix + ".*.seg.tsv"):
        q = os.path.basename(f)[len(os.path.basename(prefix)) + 1:-len(".seg.tsv")]
        L = collections.defaultdict(list)
        for l in list(open(f))[1:]:
            x, c, a, b, v = l.rstrip("\n").split("\t")
            if x == m:
                L[c].append((int(a), int(b), v))
        S[q] = {c: (sorted(v), [y[0] for y in sorted(v)]) for c, v in L.items()}
    return S


def at(S, c, p):
    L, st = S.get(c, ([], []))
    k = bisect.bisect_right(st, p) - 1
    return L[k][2] if k >= 0 and L[k][1] >= p else "U"


G = load(f"{GD}/gatk", "gatk")
A = {lab: load(p, m) for lab, p, m in ARMS}
names = set.intersection(*(set(S) for S in A.values()))
if any(set(S) != names for S in A.values()):
    sys.exit(f"FATAL: methods differ in strains: {[(lab, len(S)) for lab, S in A.items()]}")
old = lambda q: q.split("_")[0][3:].isdigit() and int(q.split("_")[0][3:]) <= 42
if READS:
    import gzip, json, statistics as st
    R = {}
    with gzip.open(ADW, "rt") as f:
        next(f)
        for l in f:
            q, c, a, k, b, d = l.rstrip("\n").split("\t")
            R[(q, c, int(a))] = (int(k), int(b), int(d))
    SD = {c: sorted(v) for c, v in json.load(open(ANN))["segdup"].items()}
    SDS = {c: [x[0] for x in v] for c, v in SD.items()}
    def insd(c, p):
        k = bisect.bisect_right(SDS.get(c, []), p) - 1
        return k >= 0 and SD[c][k][1] >= p
    lab, S = next(iter(A.items()))
    P, dep = [], collections.defaultdict(list)   # P: strain, chr, pos, gatk, ours, SNPs with reads, D share, reads per SNP
    for q in sorted(names):
        for c, (L, _) in G.get(q, {}).items():
            for a, b, g in L:
                for p in range(a + 50000, b + 1, 100000):
                    o, r = at(S[q], c, p), R.get((q, c, p // 100000 * 100000))
                    if r and r[0] and g in "BDH" and o in "BDH":
                        P.append((q, c, p, g, o, r[0], r[2] / (r[1] + r[2]), (r[1] + r[2]) / r[0]))
                        if g == o != "H":
                            dep[q].append(P[-1][7])
    med = {q: st.median(v) for q, v in dep.items()}
    print(f"{lab}: strains {len(names)}, with reads {len(med)}, points {len(P)}", file=sys.stderr)
    print("gatk\tours\tpoints\tD_share_median\tD_share_below_0.10\tD_share_0.10-0.25\tD_share_0.25-0.75\tdepth_median\tdepth_1.4_or_more\tin_segdup")
    M = {}
    for g, o in (("B", "B"), ("D", "D"), ("H", "H"), ("B", "H"), ("D", "H"), ("H", "B"), ("H", "D")):
        X = [x for x in P if x[3] == g and x[4] == o]
        if not X:
            continue
        ds, dp = [x[6] for x in X], [x[7] / med[x[0]] for x in X]
        M[g + o] = st.median(ds)
        print(f"{g}\t{o}\t{len(X)}\t{M[g + o]:.3f}\t{sum(v < .1 for v in ds) / len(X):.3f}\t{sum(.1 <= v < .25 for v in ds) / len(X):.3f}\t"
              f"{sum(.25 <= v <= .75 for v in ds) / len(X):.3f}\t{st.median(dp):.2f}\t{sum(v >= 1.4 for v in dp) / len(X):.3f}\t{sum(insd(x[1], x[2]) for x in X) / len(X):.3f}")
    if not (M["BB"] < .05 and M["DD"] > .95 and .3 <= M["HH"] <= .7):
        sys.exit(f"FATAL: D share medians off: both B {M['BB']:.3f}, both D {M['DD']:.3f}, both H {M['HH']:.3f}")
    X = [x for x in P if x[4] == "H" and x[3] in "BD"]
    bins = collections.defaultdict(set)
    for x in X:
        bins[(x[1], x[2] // 1_000_000)].add(x[0])
    with open(OUT, "w") as o:
        o.write("strain\tchr\tpos\tgatk\tours\tsnps\td_share\tdepth_ratio\tsegdup\tstrains_in_1mb\n")
        o.writelines(f"{x[0]}\t{x[1]}\t{x[2]}\t{x[3]}\t{x[4]}\t{x[5]}\t{x[6]:.3f}\t{x[7] / med[x[0]]:.2f}\t{int(insd(x[1], x[2]))}\t{len(bins[(x[1], x[2] // 1_000_000)])}\n" for x in X)
    print(f"wrote {OUT}: {len(X)} points, ours H and GATK B or D", file=sys.stderr)
    raise SystemExit(0)
print("method\tset\tstrains\tgatk_H\tH_recall\tour_H\tH_precision\tBD_windows\tBD_agree\tBD_called_H")
for lab, S in A.items():
    for setn, sel in (("tune", lambda q: q in tune), ("holdout", lambda q: q not in tune), ("old lines BXD1-BXD42", old)):
        C = collections.Counter(); n = 0
        for q in sorted(names):
            if not sel(q) or q not in G:
                continue
            n += 1
            for c, (L, _) in G[q].items():
                for a, b, g in L:
                    for p in range(a + 50000, b + 1, 100000):
                        C[(g, at(S[q], c, p))] += 1
        gh, oh = sum(v for (g, o), v in C.items() if g == "H"), sum(v for (g, o), v in C.items() if o == "H" and g in "BDH")
        bd = sum(v for (g, o), v in C.items() if g in "BD" and o in "BD")
        gbd = sum(v for (g, o), v in C.items() if g in "BD")
        print(f"{lab}\t{setn}\t{n}\t{gh}\t{C[('H', 'H')] / max(gh, 1):.4f}\t{oh}\t{C[('H', 'H')] / max(oh, 1):.4f}\t{bd}\t"
              f"{(C[('B', 'B')] + C[('D', 'D')]) / max(bd, 1):.5f}\t{(C[('B', 'H')] + C[('D', 'H')]) / max(gbd, 1):.5f}")
