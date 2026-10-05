"""Let cis-eQTLs arbitrate where two genotype sources disagree, and fill where a source has no call.

Disagreement runs: consecutive GeneNetwork markers (one strain, one chromosome) where GeneNetwork and the segment source call
different homozygous genotypes; a run spans halfway to the last agreeing marker before it and to the first agreeing marker after it.
Gaps: stretches with no segment call (U) in the segment source.
Inside each run or gap, every cis gene (-logP >= MINP in either source) gives the strain's expression call
(nearer of the B and D means, strain left out, means at least DIFF apart, groups from the segment source's genotype at the peak).
Usage: arbitrate.py <explore.json> <truth.geno> <seg_dir> <src> <method> <seg_label> <min_logp> <min_diff> <out_runs.tsv>
"""
import glob, json, os, statistics as st, sys
from collections import defaultdict
import builtins as _b, gzip as _gz
open = lambda p, m="r", **k: _gz.open(p, m if "b" in m else m.replace("r", "rt").replace("w", "wt"), **k) if str(p).endswith(".gz") else _b.open(p, m, **k)   # .gz read and written transparently
J, GENO, SD, SRC, METH, LAB, MINP, DIFF, OUT = sys.argv[1:10]
MINP, DIFF = float(MINP), float(DIFF)
C = json.load(open(J))
S = C["samples"]
si, gi = C["sources"].index(LAB), C["sources"].index("GeneNetwork")
hdr, mk = None, []
for l in open(GENO):
    if l[0] in "#@" or not l.strip():
        continue
    f = l.rstrip("\n").split("\t")
    if hdr is None:
        hdr = f
    else:
        mk.append(f)
col = {h: j for j, h in enumerate(hdr)}
seg = {}
for fn in glob.glob(f"{SD}/{SRC}.*.seg.tsv"):
    q = os.path.basename(fn).split(".")[1]
    if "Cep290" in q:
        continue
    L = defaultdict(list)
    for l in open(fn):
        m, c, a, b, v = l.rstrip("\n").split("\t")
        if m == METH:
            L[c[3:]].append((int(a), int(b), v))
    seg[q.split("_")[0]] = L


def call_at(L, p):
    for a, b, v in L:
        if a <= p <= b:
            return v
    return "U"


genes = defaultdict(list)                            # chr -> probes usable for this strain set
for k, p in enumerate(C["probes"]):
    if (p["lp"][si] or 0) >= MINP or (p["lp"][gi] or 0) >= MINP:
        genes[p["chr"]].append(k)


def expr_call(k, i):
    p = C["probes"][k]
    s = si if p["g"][si] else gi
    g = p["g"][s]
    if p["e"][i] is None or not g:
        return None
    b = [e for j, (e, x) in enumerate(zip(p["e"], g)) if j != i and x == "B" and e is not None]
    d = [e for j, (e, x) in enumerate(zip(p["e"], g)) if j != i and x == "D" and e is not None]
    if len(b) < 5 or len(d) < 5 or abs(st.mean(b) - st.mean(d)) < DIFF:
        return None
    return "B" if abs(p["e"][i] - st.mean(b)) < abs(p["e"][i] - st.mean(d)) else "D"


o = open(OUT, "w")
o.write("kind\tstrain\tchr\tstart_mb\tend_mb\tmarkers\tgenenetwork\tsource\tgenes\texpr_B\texpr_D\tverdict\tgenes_called\n")
tot = defaultdict(int)
strains = [q for q in S if q in seg and q in col]
for q in strains:
    i, j = S.index(q), col[q]
    for c in sorted({m[0] for m in mk}):
        M = sorted((int(round(float(m[3]) * 1e6)), m[j], call_at(seg[q].get(c, []), int(round(float(m[3]) * 1e6)))) for m in mk if m[0] == c)
        runs, cur = [], None                          # disagreement runs
        for n, (p, g, v) in enumerate(M):
            dis = g in "BD" and v in "BD" and g != v
            if dis and cur is None:
                cur = [n, n]
            elif dis:
                cur[1] = n
            elif cur is not None and g in "BD" and v in "BD":
                runs.append(cur); cur = None
        if cur:
            runs.append(cur)
        for a, b in runs:
            # halfway to the agreeing markers each side: genes nearer the agreeing flank do not vote
            lo = (M[a - 1][0] + M[a][0]) // 2 if a > 0 else 0
            hi = (M[b][0] + M[b + 1][0]) // 2 if b + 1 < len(M) else 10 ** 10
            items = [("disagree", lo, hi, b - a + 1, M[a][1], M[a][2])]
            for kind, lo, hi, n, g, v in items:
                ks = [k for k in genes.get(c, []) if lo <= C["probes"][k]["mb"] * 1e6 <= hi]
                calls = [(f'{C["probes"][k]["sym"]}@{C["probes"][k]["mb"]:.3f}', expr_call(k, i)) for k in ks]
                calls = [x for x in calls if x[1]]
                nb, nd = sum(x[1] == "B" for x in calls), sum(x[1] == "D" for x in calls)
                ver = "no cis gene" if not ks else "no call" if not calls else ("GeneNetwork" if (nb > nd) == (g == "B") else "source") if nb != nd else "tie"
                tot[ver] += 1
                o.write(f"{kind}\t{q}\t{c}\t{lo / 1e6:.3f}\t{min(hi, 10 ** 9) / 1e6:.3f}\t{n}\t{g}\t{v}\t{len(ks)}\t{nb}\t{nd}\t{ver}\t{','.join(f'{s}:{e}' for s, e in calls)}\n")
        # gaps in the segment source, at least 1 Mb
        L = sorted(seg[q].get(c, []))
        for (a1, b1, _), (a2, b2, _) in zip(L, L[1:]):
            if a2 - b1 < 1_000_000:
                continue
            ks = [k for k in genes.get(c, []) if b1 <= C["probes"][k]["mb"] * 1e6 <= a2]
            calls = [(f'{C["probes"][k]["sym"]}@{C["probes"][k]["mb"]:.3f}', expr_call(k, i)) for k in ks]
            calls = [x for x in calls if x[1]]
            nb, nd = sum(x[1] == "B" for x in calls), sum(x[1] == "D" for x in calls)
            ver = "no cis gene" if not ks else "no call" if not calls else ("fill B" if nb and not nd else "fill D" if nd and not nb else "mixed")
            tot["gap " + ver] += 1
            o.write(f"gap\t{q}\t{c}\t{b1 / 1e6:.3f}\t{a2 / 1e6:.3f}\t0\t\tU\t{len(ks)}\t{nb}\t{nd}\t{ver}\t{','.join(f'{s}:{e}' for s, e in calls)}\n")
o.close()
if not tot:
    sys.exit("FATAL: no run and no gap")
print(f"strains {len(strains)}; " + ", ".join(f"{k} {v}" for k, v in sorted(tot.items())))
