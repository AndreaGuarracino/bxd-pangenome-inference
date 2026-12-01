"""GeneNetwork genotype file with our corrections: columns removed, then genotype fixes (strain, markers, from -> to).

Usage: fix_truth.py <truth.txt> <out.txt> <tag> <column>... [fixes=<gn_genotype_fixes.tsv>]
Adds one '#' line naming the tag and the removed columns, and one for the genotype fixes. Checks: every column found once,
same marker rows; every fixed marker found once and holding the 'from' call; every other cell unchanged.
"""
import gzip, sys

IN, OUT, TAG = sys.argv[1:4]
DROP = [a for a in sys.argv[4:] if "=" not in a]
FIXES = dict(a.split("=", 1) for a in sys.argv[4:] if "=" in a).get("fixes")
lines = (gzip.open(IN, "rt") if IN.endswith(".gz") else open(IN)).read().split("\n")
if lines[-1] == "":
    lines.pop()
meta = [l for l in lines if l.startswith(("#", "@"))]
body = [l.split("\t") for l in lines if not l.startswith(("#", "@"))]
hdr = body[0]
idx = [hdr.index(c) for c in DROP if hdr.count(c) == 1]
if len(idx) != len(DROP):
    sys.exit(f"FATAL: columns not found exactly once: {[c for c in DROP if hdr.count(c) != 1]}")
keep = [j for j in range(len(hdr)) if j not in idx]
out = [[r[j] for j in keep] for r in body]
if len(out) != len(body) or any(len(r) != len(keep) for r in out):
    sys.exit("FATAL: row count or row width changed")
note = [f"# {TAG}: removed columns {', '.join(DROP)}"]
if FIXES:
    row = {r[1]: r for r in out[1:]}
    F = [l.rstrip("\n").split("\t") for l in open(FIXES)][1:]
    n = 0
    for f in F:
        q, fr, to, loci = f[0], f[5], f[6], f[-1].split(",")
        j = out[0].index(q)
        for m in loci:
            if m not in row or row[m][j] != fr:
                sys.exit(f"FATAL: {q} {m}: {'no such marker' if m not in row else row[m][j]} where the fix expects {fr}")
            row[m][j] = to; n += 1
    if sum(a != b for x, y in zip(out, [[r[j] for j in keep] for r in body]) for a, b in zip(x, y)) != n:
        sys.exit("FATAL: cells changed other than the fixed markers")
    note.append(f"# {TAG}: genotype fixes {len(F)} runs, {n} markers ({FIXES})")
    print(f"genotype fixes: {len(F)} runs, {n} markers", file=sys.stderr)
with open(OUT, "w") as o:
    o.write("\n".join(meta + note + ["\t".join(r) for r in out]) + "\n")
print(f"{OUT}: markers {len(body) - 1}, columns {len(hdr)} -> {len(keep)}, removed {DROP}", file=sys.stderr)
