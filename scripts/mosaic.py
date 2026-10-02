"""Interactive B/D mosaic page: strains on rows, genome on x, one tab per method.

Usage: mosaic.py <truth.txt> <epochs.txt> <template.html> <out.html> <label|src|method|seg_dir|delivery_prefix>... [cis=<explore.json>]
Coordinates are kept in kb; GeneNetwork is shown as a method, runs of equal markers.
"""
import bisect, glob, json, os, re, sys
from collections import defaultdict

TRUTH, EPO, TPL, OUT = sys.argv[1:5]
CIS = [a[4:] for a in sys.argv[5:] if a.startswith("cis=")]
SPECS = [s.split("|") for s in sys.argv[5:] if not s.startswith("cis=")]
FILES = {x[0]: os.path.basename(x[4]) for x in SPECS if len(x) > 4}   # delivery file prefix
SPECS = [x[:4] for x in SPECS]
EP = dict(l.split()[:2] for l in open(EPO) if not l.startswith("sample"))
CH = [("chr%s" % c, L) for c, L in zip(list(range(1, 20)) + ["X"], (
    195471971, 182113224, 160039680, 156508116, 151834684, 149736546, 145441459, 129401213,
    124595110, 130694993, 122082543, 120129022, 120421639, 124902244, 104043685, 98207768,
    94987271, 90702639, 61431566, 171031299))]
OFF, o = {}, 0
for c, L in CH:
    OFF[c] = o; o += L // 1000
AI = ((43, 102), (160, 186))
CODE = {"B": 0, "D": 1, "H": 2}


def num(s):
    return int(re.match(r"BXD(\d+)", s).group(1))


def load(src, method, path):
    seg = defaultdict(lambda: defaultdict(list))
    for f in glob.glob(f"{path}/{src}.*.seg.tsv"):
        s = os.path.basename(f).split(".")[1]
        for line in open(f):
            m, c, a, b, v = line.rstrip("\n").split("\t")
            if m == method and c in OFF:
                seg[s][c].append((int(a), int(b), v))
    for s in seg:
        for c in seg[s]:
            seg[s][c].sort()
    return seg


hdr, rows = None, []
for line in open(TRUTH):
    if line.startswith(("#", "@")):
        continue
    f = line.rstrip("\n").split("\t")
    if hdr is None:
        hdr = f
    else:
        rows.append(("chr" + f[0], int(round(float(f[3]) * 1e6)), f))
col = {h: j for j, h in enumerate(hdr)}

arms = [(lab, load(src, m, p)) for lab, src, m, p in SPECS]
sets = [set(a) for _, a in arms]
if not sets[0] or any(x != sets[0] for x in sets):
    sys.exit(f"FATAL: strain sets differ across methods: {sorted(set.union(*sets) - set.intersection(*sets))}")
strains = sorted(sets[0], key=lambda s: (num(s), s))
tcol = {s: None if "Cep290" in s else col.get(s.split("_")[0]) for s in strains}
bad = [s for s in strains if s not in EP or (tcol[s] is None and "Cep290" not in s)]
if bad:
    sys.exit(f"FATAL: no epoch or no GeneNetwork column for {bad}")

# GeneNetwork as one more arm: runs of equal calls between markers
gn = defaultdict(lambda: defaultdict(list))
for s in strains:
    j = tcol[s]
    if j is None:
        continue
    for c, p, f in sorted(rows, key=lambda r: (r[0], r[1])):
        v, L = f[j], gn[s][c]
        if v not in CODE:
            continue
        if L and L[-1][2] == v:
            L[-1] = (L[-1][0], p, v)
        else:
            L.append((p, p, v))
arms.append(("GeneNetwork", gn))

data = dict(chroms=[[c, L // 1000, OFF[c]] for c, L in CH], strains=[], arms=[])
for s in strains:
    n = num(s)
    data["strains"].append(dict(id=s, name="BXD24-Cep290" if "Cep290" in s else s.split("_")[0],
                                group="AI" if any(a <= n <= b for a, b in AI) else "F2", epoch=EP.get(s)))
for lab, seg in arms:
    A = dict(label=lab, segs=[], mism=[], conc=[], brk=[], called=[], tot=[0, 0, 0], files=FILES.get(lab))
    for s in strains:
        flat, mm, ok, n, brk, bp, pairs = [], [], 0, 0, 0, 0, 0
        for c in OFF:
            L = seg[s].get(c, [])
            brk += sum(1 for x, y in zip(L, L[1:]) if x[2] != y[2])
            for a, b, v in L:
                bp += b - a + 1
                flat += [OFF[c] + a // 1000, OFF[c] + b // 1000, CODE[v]]
        j = tcol[s]
        if j is not None and lab != "GeneNetwork":
            idx = {c: [x[0] for x in seg[s].get(c, [])] for c in OFF}
            for c, p, f in rows:
                t = f[j]
                if t not in ("B", "D") or c not in OFF:
                    continue
                pairs += 1
                k = bisect.bisect_right(idx[c], p) - 1
                if k >= 0 and seg[s][c][k][1] >= p:
                    n += 1
                    if seg[s][c][k][2] == t:
                        ok += 1
                    else:
                        mm.append(OFF[c] + p // 1000)
        A["segs"].append(flat); A["mism"].append(mm); A["brk"].append(brk)
        A["conc"].append(round(ok / n, 4) if n else None)
        A["called"].append(round(bp / 2_633_776_672, 4))
        A["tot"] = [A["tot"][0] + pairs, A["tot"][1] + n, A["tot"][2] + ok]
    data["arms"].append(A)
    print(f"{lab}: {len(strains)} strains, {sum(len(x) for x in A['segs']) // 3} segments, "
          f"{sum(len(x) for x in A['mism'])} disagreements", file=sys.stderr)

for A in data["arms"]:
    if len(A["segs"]) != len(strains) or not any(A["segs"]):
        sys.exit(f"FATAL: {A['label']}: {len(A['segs'])} strains, expected {len(strains)}")
    if A["label"] != "GeneNetwork" and sum(map(len, A["mism"])) != A["tot"][1] - A["tot"][2]:
        sys.exit(f"FATAL: {A['label']}: disagreements do not equal called minus correct")
cis = open(CIS[0]).read() if CIS else "null"
html = open(TPL).read().replace("__DATA__", json.dumps(data, separators=(",", ":"))).replace("__CIS__", cis)
if len(html) > 16_000_000:
    sys.exit(f"FATAL: page {len(html)} bytes, over the 16 MB artifact limit")
open(OUT, "w").write(html)
print(f"wrote {OUT} {len(html)} bytes", file=sys.stderr)
