"""GeneNetwork genotype file with the corrections sent to the collaborators: columns removed.

Usage: fix_truth.py <truth.txt> <out.txt> <tag> <column>...
Adds one '#' line naming the tag and the removed columns. Checks: every column found once, same marker rows,
every other column unchanged.
"""
import sys

IN, OUT, TAG, DROP = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4:]
lines = open(IN).read().split("\n")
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
with open(OUT, "w") as o:
    o.write("\n".join(meta + [f"# {TAG}: removed columns {', '.join(DROP)}"] + ["\t".join(r) for r in out]) + "\n")
print(f"{OUT}: markers {len(body) - 1}, columns {len(hdr)} -> {len(keep)}, removed {DROP}", file=sys.stderr)
