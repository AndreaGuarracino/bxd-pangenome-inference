"""One chromosome of a Minigraph-Cactus GFA, with every haplotype walk on it.

Walks sharing a node with the reference walk of the chromosome are kept whole; S and L lines inside their node set.
Checks: every kept walk's nodes are in the set; no kept L line leaves it; the reference walk is present once.
Optional drop=<sample,...>: their walks, and nodes and links only they use, are left out.
Usage: gfa_chrom.py <graph.gfa.gz> <ref_sample> <chrom> <out.gfa> [drop=<sample,...>]
"""
import gzip, re, sys
from collections import Counter

GFA, REF, CHR, OUT = sys.argv[1:5]
DROP = set(sys.argv[5][5:].split(",")) if len(sys.argv) > 5 else set()
nodes = lambda w: re.findall(r"[<>]([^<>]+)", w.rstrip("\n"))   # last node without the newline
ref = None
with gzip.open(GFA, "rt") as f:                      # pass 1: the reference walk
    for l in f:
        if l[0] == "W":
            x = l.split("\t", 7)
            if x[1] == REF and x[3] == CHR:
                ref = set(nodes(x[6])); break
if not ref:
    sys.exit(f"FATAL: no walk {REF} {CHR}")
keep, W = set(ref), []
with gzip.open(GFA, "rt") as f:                      # pass 2: walks touching it
    for l in f:
        if l[0] == "W":
            x = l.split("\t", 7); ns = nodes(x[6])
            if (x[1] == REF and x[3] != CHR) or x[1] in DROP:
                continue
            if any(n in ref for n in ns):
                W.append(l); keep.update(ns)
n = Counter()
with gzip.open(GFA, "rt") as f, open(OUT, "w") as o:  # pass 3: segments and links inside
    o.write("H\tVN:Z:1.1\n")
    for l in f:
        t = l[0]
        if t == "S" and l.split("\t", 2)[1] in keep:
            o.write(l); n["S"] += 1
        elif t == "L":
            x = l.split("\t", 4)
            a, b = x[1] in keep, x[3] in keep
            if a and b:
                o.write(l); n["L"] += 1
            elif (a or b) and not DROP:
                n["L leaving"] += 1
    o.writelines(W)
samples = Counter(w.split("\t", 2)[1] for w in W)
print(f"{CHR}: nodes {len(keep)}, S {n['S']}, L {n['L']}, L leaving {n['L leaving']}, walks {len(W)} " + ", ".join(f"{k} {v}" for k, v in sorted(samples.items())), file=sys.stderr)
if DROP & set(samples):
    sys.exit("FATAL: a dropped sample kept")
if n["S"] != len(keep) or samples.get(REF, 0) != (REF not in DROP) or n["L leaving"]:   # a dropped reference only defines the chromosome
    sys.exit("FATAL: segments missing, reference walk not once, or links leaving the chromosome")
