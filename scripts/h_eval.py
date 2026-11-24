"""Calls with an H state against GATK: every 100 kb along the GATK segments called B, D or H, the call of each method (length-weighted).

Usage: h_eval.py <gatk_dir> <tune_strains.txt> <label=dir/prefix:method>...   (tune: one strain name per line; the others are holdout)
Per method and set (tune, holdout, old lines BXD1-BXD42): H recall (our H where GATK H), H precision (GATK H where our H),
B/D agreement where both call B or D, and the share of GATK B/D windows we call H. Checks: every method has the same strains.
"""
import bisect, collections, glob, os, sys

GD, TUNE = sys.argv[1:3]
ARMS = [(a.split("=", 1)[0], *a.split("=", 1)[1].rsplit(":", 1)) for a in sys.argv[3:]]
tune = {os.path.basename(l.strip()).split(".")[-2] for l in open(TUNE) if l.strip()}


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
