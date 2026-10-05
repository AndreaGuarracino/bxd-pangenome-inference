"""Genotypes v2 for one segment source: non-segregating regions called again from the DNA alone.

Each non-segregating region (monomorphic.py, this source) plus EXT Mb each side is cut out of every strain, on the 250 kb
tile grid of recal.py, and every tile takes the strain's tile call (U when the tile is unresolved). Breakpoints inside the
region and at its edges therefore follow the reads. Touching segments with the same call merge. Every change is logged.
Strain set and file names stay as in the source (the Cep290 congenic is copied unchanged); method becomes <method>_v2.
Usage: make_v2.py <seg_dir> <src> <method> <label> <monomorphic.tsv> <recal_tiles.tsv> <ext_mb> <out_dir> <log.tsv>
"""
import csv, glob, os, sys
from collections import defaultdict
import builtins as _b, gzip as _gz
open = lambda p, m="r", **k: _gz.open(p, m if "b" in m else m.replace("r", "rt").replace("w", "wt"), **k) if str(p).endswith(".gz") else _b.open(p, m, **k)   # .gz read and written transparently
SD, SRC, METH, LAB, MONO, REC, EXT, OD, LOG = sys.argv[1:10]
EXT = float(EXT) * 1e6
os.makedirs(OD, exist_ok=True)
mono = defaultdict(list)
for r in csv.DictReader(open(MONO), delimiter="\t"):
    if r["source"] == LAB:
        mono[r["chr"]].append((float(r["start_mb"]) * 1e6, float(r["end_mb"]) * 1e6))
rec, tiles = {}, defaultdict(set)
for r in csv.DictReader(open(REC), delimiter="\t"):
    rec[(r["id"], r["strain"])] = r["call"]
    tiles[r["chr"]].add((int(round(float(r["start_mb"]) * 1e6)), int(round(float(r["end_mb"]) * 1e6)) - 1, r["id"]))
if not mono or not rec:
    sys.exit(f"FATAL: {LAB}: regions {len(mono)}, tile calls {len(rec)}")
log = open(LOG, "w")
log.write("source\tstrain\tchr\tstart_mb\tend_mb\tfrom\tto\n")
n = defaultdict(int)
files = glob.glob(f"{SD}/{SRC}.*.seg.tsv")
for fn in files:
    full = os.path.basename(fn).split(".")[1]
    q = full.split("_")[0]
    segs = defaultdict(list)
    for l in open(fn):
        m, c, a, b, v = l.rstrip("\n").split("\t")
        if m == METH:
            segs[c[3:]].append([int(a), int(b), v])
    for c, R in ({} if "Cep290" in full else mono).items():
        for a, b in R:
            T = sorted(t for t in tiles[c] if t[0] <= b + EXT and t[1] >= a - EXT)
            if not T:
                sys.exit(f"FATAL: no tiles for chr{c} {a}-{b}")
            a, b = T[0][0], T[-1][1]
            old = "".join(sorted({v for x, y, v in segs[c] if x <= b and y >= a})) or "U"
            keep = [s for s in segs[c] if s[1] < a or s[0] > b]
            keep += [[x, a - 1, v] for x, y, v in segs[c] if x < a <= y] + [[b + 1, y, v] for x, y, v in segs[c] if x <= b < y]
            new = [[ta, tb, rec.get((tid, q), "U")] for ta, tb, tid in T]
            n["tile U"] += sum(x[2] == "U" for x in new)
            new = [x for x in new if x[2] in "BD"]
            segs[c] = sorted(keep + new)
            n["regions recalled"] += 1
            log.write(f"{LAB}\t{q}\t{c}\t{a / 1e6:.3f}\t{b / 1e6:.3f}\t{old}\t{''.join(sorted({x[2] for x in new})) or 'U'}\n")
    with open(f"{OD}/{SRC}.{full}.seg.tsv", "w") as o:
        o.write("method\tchr\tstart\tend\tcall\n")   # header, as in the source files (score_seg.py skips line 1)
        for c in sorted(segs, key=lambda c: (len(c), c)):
            L = []                                # merge touching segments with the same call
            for x, y, v in sorted(segs[c]):
                if L and L[-1][2] == v and x == L[-1][1] + 1:
                    L[-1][1] = y
                else:
                    L.append([x, y, v])
            for (_, y, _), (x2, _, _) in zip(L, L[1:]):
                if x2 <= y:
                    sys.exit(f"FATAL: {q} chr{c}: overlapping segments at {x2}")
            o.writelines(f"{METH}_v2\tchr{c}\t{x}\t{y}\t{v}\n" for x, y, v in L)
log.close()
print(f"{LAB}: strains {len(files)}, regions {sum(len(v) for v in mono.values())}; " + ", ".join(f"{k} {v}" for k, v in sorted(n.items())))
