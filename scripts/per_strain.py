"""Per-strain metrics of each method, and their min / median / mean +- sd / max over strains.

Metrics per strain: genome called (bp in B/D segments over chr1-19, X), GeneNetwork agreement (markers both call),
BC-BXD agreement (1 Mb windows, call at the middle; strains with BC-BXD calls only), B/D switches.
Usage: per_strain.py <truth.txt[.gz]> <bcbxd_windows.tsv.gz> <out_per_strain.tsv> <out_summary.tsv> <label=dir/prefix:method>...
Checks: every method has the first method's strains (extras dropped); segments not overlapping.
"""
import glob, gzip, os, re, statistics as st, sys
from collections import defaultdict

TRUTH, BCW, OUT, SUM = sys.argv[1:5]
ARMS = [(a.split("=", 1)[0], *a.split("=", 1)[1].rsplit(":", 1)) for a in sys.argv[5:]]
op = lambda p: gzip.open(p, "rt") if p.endswith(".gz") else open(p)
L = dict(zip(["chr%s" % c for c in list(range(1, 20)) + ["X"]], (195471971, 182113224, 160039680, 156508116, 151834684, 149736546,
         145441459, 129401213, 124595110, 130694993, 122082543, 120129022, 120421639, 124902244, 104043685, 98207768, 94987271, 90702639, 61431566, 171031299)))
G = sum(L.values())
rows = [l.rstrip("\n").split("\t") for l in op(TRUTH) if not l.startswith(("#", "@"))]
col = {h: j for j, h in enumerate(rows[0])}
gn = sorted(("chr" + f[0], int(round(float(f[3]) * 1e6)), f) for f in rows[1:] if "chr" + f[0] in L)
W = defaultdict(list)
for l in op(BCW):
    x = l.rstrip("\n").split("\t")
    if x[0] != "project" and x[9] in ("B", "D"):
        W[x[2]].append((x[3], (int(x[4]) + int(x[5])) // 2, x[9]))
files = {lab: {re.match(r"[^.]+\.(.+)\.seg\.tsv$", os.path.basename(f)).group(1): f for f in glob.glob(p + ".*.seg.tsv")} for lab, p, _ in ARMS}
strains = sorted(files[ARMS[0][0]])   # as mosaic.py: the first method's strains, extras dropped
for lab, v in files.items():
    if set(strains) - set(v):
        sys.exit(f"FATAL: {lab} misses {sorted(set(strains) - set(v))}")
    if set(v) - set(strains):
        print(f"{lab}: dropped {len(set(v) - set(strains))} strains not in {ARMS[0][0]}", file=sys.stderr)


def walk(P, S):   # points and segments sorted: (agree, n)
    k = a = n = 0
    for p, t in P:
        while k < len(S) and S[k][1] < p:
            k += 1
        if k < len(S) and S[k][0] <= p:
            n += 1; a += S[k][2] == t
    return a, n


MK = {}   # markers per strain and chromosome, sorted
for s in strains:
    j = None if "Cep290" in s else col.get(s.split("_")[0])
    d = defaultdict(list)
    for c, p, f in (gn if j is not None else []):
        if f[j] in ("B", "D"):
            d[c].append((p, f[j]))
    MK[s] = (j, d, {c: sorted((p, t) for cc, p, t in W.get(s.split("_")[0], []) if cc == c) for c in L})
per = []
for lab, _, m in ARMS:
    for s in strains:
        seg, hbp = defaultdict(list), 0   # B/D segments; H counts as called, not as agreement or switch
        for l in list(open(files[lab][s]))[1:]:
            x, c, a, b, v = l.rstrip("\n").split("\t")
            if x == m and v in ("B", "D") and c in L:
                seg[c].append((int(a), int(b), v))
            elif x == m and v == "H" and c in L:
                hbp += int(b) - int(a) + 1
        for c in seg:
            seg[c].sort()
            if any(y[0] <= x[1] for x, y in zip(seg[c], seg[c][1:])):
                sys.exit(f"FATAL: {lab} {s} {c}: overlapping segments")
        j, d, w = MK[s]
        ga = gn_n = ba = bn = 0
        for c in L:
            a_, n_ = walk(d.get(c, []), seg[c]); ga += a_; gn_n += n_
            a_, n_ = walk(w[c], seg[c]); ba += a_; bn += n_
        per.append(dict(method=lab, strain=s, called=(sum(b - a + 1 for v in seg.values() for a, b, _ in v) + hbp) / G,
                        gn=ga / gn_n if gn_n else None, bc=ba / bn if bn else None,
                        switches=sum(1 for v in seg.values() for x, y in zip(v, v[1:]) if x[2] != y[2])))
    print(f"{lab}: {len(strains)} strains", file=sys.stderr)
with open(OUT, "w") as o:
    o.write("method\tstrain\tgenome_called\tgn_agreement\tbcbxd_agreement\tswitches\n")
    f6 = lambda v: "" if v is None else f"{v:.6f}"
    o.writelines(f"{r['method']}\t{r['strain']}\t{f6(r['called'])}\t{f6(r['gn'])}\t{f6(r['bc'])}\t{r['switches']}\n" for r in per)
fmt = lambda v, pct: f"{100 * v:.2f}%" if pct else f"{v:.1f}" if isinstance(v, float) else str(v)
with open(SUM, "w") as o:
    o.write("method\tmetric\tstrains\tmin\tmedian\tmean\tsd\tmax\n")
    for lab, _, _ in ARMS:
        for k, name, pct in (("called", "genome called", 1), ("gn", "GeneNetwork agreement", 1), ("bc", "BC-BXD agreement", 1), ("switches", "B/D switches", 0)):
            v = [r[k] for r in per if r["method"] == lab and r[k] is not None]
            o.write(f"{lab}\t{name}\t{len(v)}\t{fmt(min(v), pct)}\t{fmt(float(st.median(v)), pct)}\t{fmt(st.mean(v), pct)}\t{fmt(st.stdev(v), pct)}\t{fmt(max(v), pct)}\n")
print(f"wrote {OUT}, {SUM}", file=sys.stderr)
