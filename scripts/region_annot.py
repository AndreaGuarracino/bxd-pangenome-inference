"""Per-chromosome annotation for the Error detail tracks: refGene genes, merged segmental duplications, RepeatMasker cover.

Repeats: share of each 10 kb bin (percent) covered by LINE, SINE, LTR, DNA, and tandem (Simple_repeat, Low_complexity, Satellite).
Usage: region_annot.py <refGene.txt.gz> <mm10.annot.json> <rmsk.txt.gz> <out_dir>   (writes <out_dir>/<chr>.json)
Checks: every chromosome gets genes and repeats; overlapping repeats of a class can cover a bin twice, so cover is capped at 100%.
"""
import collections, gzip, json, os, sys

RG, AN, RM, OUT = sys.argv[1:5]
CH = [f"chr{c}" for c in list(range(1, 20)) + ["X"]]
BIN = 10_000
GROUP = {"LINE": "LINE", "SINE": "SINE", "LTR": "LTR", "DNA": "DNA", "Simple_repeat": "tandem", "Low_complexity": "tandem", "Satellite": "tandem"}
KINDS = ["LINE", "SINE", "LTR", "DNA", "tandem"]
genes = collections.defaultdict(dict)   # chr -> name -> [start, end, strand, coding]
for l in gzip.open(RG, "rt"):
    x = l.split("\t")
    if x[2] in CH:
        g = genes[x[2]].setdefault(x[12], [int(x[4]), int(x[5]), x[3], 0])
        g[0], g[1], g[3] = min(g[0], int(x[4])), max(g[1], int(x[5])), g[3] or x[1].startswith("NM_")
A = json.load(open(AN))
cov = {c: {k: collections.Counter() for k in KINDS} for c in CH}
n = collections.Counter()
for l in gzip.open(RM, "rt"):
    x = l.split("\t")
    c, k = x[5], GROUP.get(x[11])
    if c not in cov or not k:
        continue
    a, b = int(x[6]), int(x[7])
    n[k] += 1
    for i in range(a // BIN, (b - 1) // BIN + 1):
        cov[c][k][i] += min(b, (i + 1) * BIN) - max(a, i * BIN)
os.makedirs(OUT, exist_ok=True)
for c in CH:
    if not genes[c] or not any(cov[c][k] for k in KINDS):
        sys.exit(f"FATAL: {c} has no genes or no repeats")
    top = max(max(cov[c][k], default=0) for k in KINDS) + 1
    rep = {k: [min(100, round(100 * cov[c][k][i] / BIN)) for i in range(top)] for k in KINDS}
    over = sum(1 for k in KINDS for v in cov[c][k].values() if v > 2 * BIN)   # overlapping repeats of one class can exceed the bin
    json.dump(dict(bin=BIN, genes=[[g[0], g[1], g[2], nm, int(g[3])] for nm, g in sorted(genes[c].items(), key=lambda t: t[1][0])],
                   segdup=A["segdup"].get(c, []), rep=rep), open(f"{OUT}/{c}.json", "w"), separators=(",", ":"))
    print(f"{c}: genes {len(genes[c])}, repeat bins {top}, bins above 2x cover {over}", file=sys.stderr)
print(f"repeats by kind: {dict(n)}", file=sys.stderr)
