"""Genotypes v2 for one segment source: non-segregating regions recalled, gaps filled by cis-eQTL expression.

1. Non-segregating regions (monomorphic.py, this source): every strain's calls between the first and last flagged marker
   are dropped and replaced by GeneNetwork's calls there (runs of equal markers), or with REPLACE = <recal.tsv> by the
   DNA-only calls of recal.py on 250 kb tiles: the region plus EXT Mb each side is cut and every tile takes the strain's
   tile call (U when the tile is unresolved), so breakpoints inside and at the edges follow the reads.
2. Gaps (arbitrate.py "gap" rows): filled with B or D over the span of the cis genes that call it, when at least MIN genes
   call and all agree.
Every change is logged. Strain set and file names stay as in the source, method becomes <method>_v2.
Usage: make_v2.py <truth.geno> <seg_dir> <src> <method> <label> <monomorphic.tsv> <arb.tsv> <min_genes> <out_dir> <log.tsv> <gn|recal.tsv> [ext_mb]
"""
import csv, glob, os, sys
from collections import defaultdict
G, SD, SRC, METH, LAB, MONO, ARB, MIN, OD, LOG, REPLACE = sys.argv[1:12]
EXT = float(sys.argv[12]) if len(sys.argv) > 12 else 1.0
MIN = int(MIN)
os.makedirs(OD, exist_ok=True)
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
rec, tiles = {}, defaultdict(set)
if REPLACE != "gn":
    for r in csv.DictReader(open(REPLACE), delimiter="\t"):
        rec[(r["id"], r["strain"])] = r["call"]
        tiles[r["chr"]].add((int(round(float(r["start_mb"]) * 1e6)), int(round(float(r["end_mb"]) * 1e6)) - 1, r["id"]))
    if not rec:
        sys.exit(f"FATAL: no calls in {REPLACE}")
mono = defaultdict(list)
for r in csv.DictReader(open(MONO), delimiter="\t"):
    if r["source"] == LAB:
        mono[r["chr"]].append((int(round(float(r["start_mb"]) * 1e6)), int(round(float(r["end_mb"]) * 1e6))))
fills = defaultdict(list)                         # strain -> (chr, a, b, call, genes)
for r in csv.DictReader(open(ARB), delimiter="\t"):
    if r["kind"] != "gap" or r["verdict"] not in ("fill B", "fill D"):
        continue
    gs = [x.rsplit(":", 1) for x in r["genes_called"].split(",") if x]
    if len(gs) < MIN:
        continue
    pos = [float(x[0].rsplit("@", 1)[1]) for x in gs]
    fills[r["strain"]].append((r["chr"], int(min(pos) * 1e6), int(max(pos) * 1e6), r["verdict"][-1], ",".join(x[0] for x in gs)))
if not mono:
    sys.exit(f"FATAL: no non-segregating region for {LAB}")
files = [f for f in glob.glob(f"{SD}/{SRC}.*.seg.tsv") if "Cep290" not in f]
for f in glob.glob(f"{SD}/{SRC}.*Cep290*.seg.tsv"):  # congenic: copied unchanged, method renamed
    with open(f"{OD}/{os.path.basename(f)}", "w") as o:
        o.writelines(l.replace(METH + "\t", METH + "_v2\t", 1) for l in open(f) if l.startswith(METH + "\t"))
    print(f"copied unchanged: {os.path.basename(f)}")
log = open(LOG, "w")
log.write("source\tstrain\tchr\tstart_mb\tend_mb\tchange\tfrom\tto\tevidence\n")
n = defaultdict(int)
for fn in files:
    full = os.path.basename(fn).split(".")[1]
    q = full.split("_")[0]
    segs = defaultdict(list)
    for l in open(fn):
        m, c, a, b, v = l.rstrip("\n").split("\t")
        if m == METH:
            segs[c[3:]].append([int(a), int(b), v])
    j = col.get(q)
    for c, R in mono.items():
        for a, b in R:
            if REPLACE != "gn":                   # cut the region plus EXT, on the tile grid
                T = sorted(t for t in tiles[c] if t[0] <= b + EXT * 1e6 and t[1] >= a - EXT * 1e6)
                if not T:
                    sys.exit(f"FATAL: no tiles for chr{c} {a}-{b}")
                a, b = T[0][0], T[-1][1]
            old = "".join(sorted({v for x, y, v in segs[c] if x <= b and y >= a})) or "U"
            # cut [a, b] out of the source segments
            keep = []
            for x, y, v in segs[c]:
                if y < a or x > b:
                    keep.append([x, y, v])
                else:
                    if x < a:
                        keep.append([x, a - 1, v])
                    if y > b:
                        keep.append([b + 1, y, v])
            new = []
            if REPLACE != "gn":                   # DNA-only tile calls
                for ta, tb, tid in T:
                    v = rec.get((tid, q), "U")
                    if v in ("B", "D"):
                        new.append([ta, tb, v])
                    else:
                        n["tile U"] += 1
            elif j is not None:                   # GeneNetwork runs inside [a, b]
                for m in sorted((m for m in mk if m[0] == c and a <= int(round(float(m[3]) * 1e6)) <= b), key=lambda m: float(m[3])):
                    p, g = int(round(float(m[3]) * 1e6)), m[j]
                    if g not in "BDH":
                        continue
                    if new and new[-1][2] == g:
                        new[-1][1] = p
                    else:
                        new.append([p, p, g])
            segs[c] = sorted(keep + new)
            n["non-segregating"] += 1
            log.write(f"{LAB}\t{q}\t{c}\t{a / 1e6:.3f}\t{b / 1e6:.3f}\tnon-segregating, {'GeneNetwork' if REPLACE == 'gn' else 'DNA recalibrated'}\t{old}\t{''.join(sorted({x[2] for x in new})) or 'U'}\tsource D share >= 0.95 in all strains\n")
    for c, a, b, v, gs in fills.get(q, []):
        if any(x <= b and y >= a for x, y, _ in segs[c]):
            n["fill skipped, overlaps a call"] += 1
            continue
        segs[c] = sorted(segs[c] + [[a, b, v]])
        n["gap filled"] += 1
        log.write(f"{LAB}\t{q}\t{c}\t{a / 1e6:.3f}\t{b / 1e6:.3f}\tgap filled by expression\tU\t{v}\t{gs}\n")
    with open(f"{OD}/{SRC}.{full}.seg.tsv", "w") as o:
        for c in sorted(segs, key=lambda c: (len(c), c)):
            L = []                                # merge touching segments with the same call
            for x, y, v in sorted(segs[c]):
                if L and L[-1][2] == v and x == L[-1][1] + 1:
                    L[-1][1] = y
                else:
                    L.append([x, y, v])
            for (x, y, _), (x2, _, _) in zip(L, L[1:]):
                if x2 <= y:
                    sys.exit(f"FATAL: {q} chr{c}: overlapping segments at {x2}")
            for x, y, v in L:
                o.write(f"{METH}_v2\tchr{c}\t{x}\t{y}\t{v}\n")
log.close()
print(f"{LAB}: strains {len(files)}, regions {sum(len(v) for v in mono.values())}; " + ", ".join(f"{k} {v}" for k, v in sorted(n.items())))
