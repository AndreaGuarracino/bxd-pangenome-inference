"""Corrected copy of the expression files: sample fixes sent to GeneNetwork applied (column removed or renamed).

Usage: fix_expr.py <fixes.tsv> <datasets.txt> <out_dir> <out_datasets.txt>   (datasets.txt: name|expr|traits|scans, one per line)
Files of fixed datasets are rewritten in out_dir; the others are linked. out_datasets.txt = datasets.txt with the expr paths moved.
Checks: every fix finds its dataset and sample column; row counts unchanged.
"""
import os, sys

FIX, DSL, OUT, ODS = sys.argv[1:5]
F = {}
for l in list(open(FIX))[1:]:
    s, d, a, n = l.rstrip("\n").split("\t")[:4]
    F.setdefault(d, {})[s] = (a, n)
os.makedirs(OUT, exist_ok=True)
lines, seen = [], set()
for l in open(DSL):
    name, expr, *rest = l.rstrip("\n").split("|")
    new = os.path.join(OUT, os.path.basename(expr))
    fx = F.get(name, {})
    if fx:
        seen.add(name)
        if os.path.islink(new):   # a link to the original from an earlier run: drop the link, never write through it
            os.unlink(new)
        with open(expr) as i, open(new, "w") as o:
            h = i.readline().rstrip("\n").split("\t")
            if set(fx) - set(h):
                sys.exit(f"FATAL: {name}: samples {set(fx) - set(h)} not in {expr}")
            keep = [j for j, c in enumerate(h) if fx.get(c, ("keep",))[0] != "remove"]
            o.write("\t".join(fx[h[j]][1] if h[j] in fx else h[j] for j in keep) + "\n")
            n_in = n_out = 0
            for r in i:
                x = r.rstrip("\n").split("\t"); n_in += 1
                o.write("\t".join(x[j] for j in keep) + "\n"); n_out += 1
        if n_in != n_out:
            sys.exit(f"FATAL: {name}: rows {n_in} != {n_out}")
        what = ", ".join(s + " " + a + (" -> " + n if n else "") for s, (a, n) in sorted(fx.items()))
        print(f"{name}: {what}; columns {len(h)} -> {len(keep)}, rows {n_in}", file=sys.stderr)
    elif not os.path.exists(new):
        os.symlink(os.path.abspath(expr), new)
    lines.append("|".join([name, new, *rest]))
if set(F) - seen:
    sys.exit(f"FATAL: fixes for datasets not in {DSL}: {sorted(set(F) - seen)}")
open(ODS, "w").write("\n".join(lines) + "\n")
print(f"datasets {len(lines)}, fixed {len(seen)}; wrote {ODS}", file=sys.stderr)
