"""Score B/D segments against GeneNetwork, one check per SNP per strain.

Every arm and method goes through this one scorer, on the same strains and
the same SNPs. A SNP inside no segment is unknown, never a guess.

Usage: score_seg.py <truth.txt> <per_strain_out.tsv> <input>...
  input is  seg:<file.seg.tsv>  (method column, strain from file name)
"""
import bisect, os, re, sys
from collections import defaultdict
import numpy as np
import builtins as _b, gzip as _gz
open = lambda p, m="r", **k: _gz.open(p, m if "b" in m else m.replace("r", "rt").replace("w", "wt"), **k) if str(p).endswith(".gz") else _b.open(p, m, **k)   # .gz read and written transparently

TRUTH, PER_OUT = sys.argv[1:3]
INPUTS = sys.argv[3:]
AI = ((43, 102), (160, 186))

hdr, rows = None, []
for line in open(TRUTH):
    if line.startswith(("#", "@")):
        continue
    f = line.rstrip("\n").split("\t")
    if hdr is None:
        hdr = f
        continue
    rows.append(f)
snp = defaultdict(list)
for i, f in enumerate(rows):
    snp["chr" + f[0]].append((int(round(float(f[3]) * 1e6)), i))
for c in snp:
    snp[c].sort()
col = {s: j for j, s in enumerate(hdr)}
print(f"truth: {len(rows)} SNPs, {len(hdr) - 4} columns", file=sys.stderr)


def truth_col(name):
    """dir name to truth column, exact, letters kept"""
    if "Cep290" in name:
        return None
    return col.get(name.split("_")[0])


def group(name):
    n = int(re.match(r"BXD(\d+)", name).group(1))
    return "AI" if any(lo <= n <= hi for lo, hi in AI) else "F2"


# calls[(source, method)][strain][chr] = sorted [(start, end, call)]
calls = defaultdict(lambda: defaultdict(lambda: defaultdict(list)))
for spec in INPUTS:
    kind, rest = spec.split(":", 1)
    if kind != "seg":
        sys.exit(f"FATAL: input {spec} is not seg:<file>")
    if kind == "seg":
        src = os.path.basename(rest).split(".")[0]
        strain = os.path.basename(rest).split(".")[1]
        with open(rest) as fh:
            fh.readline()
            for line in fh:
                m, c, a, b, v = line.rstrip("\n").split("\t")
                calls[(src, m)][strain][c].append((int(a), int(b), v))

# common strain set across every source and method
nocol = sorted({s for v in calls.values() for s in v if truth_col(s) is None and "Cep290" not in s})
allset = [set(v) for v in calls.values()]
if nocol or any(x != allset[0] for x in allset):
    sys.exit(f"FATAL: strains without a truth column {nocol}, or strain sets differ across methods: "
             f"{sorted(set.union(*allset) - set.intersection(*allset))}")
sets = [set(s for s in v if truth_col(s) is not None) for v in calls.values()]
common = sorted(set.intersection(*sets))
used = defaultdict(list)
for s in common:
    used[truth_col(s)].append(s)
dup = {k: v for k, v in used.items() if len(v) > 1}
print(f"common strains {len(common)}  duplicate truth columns {dup}", file=sys.stderr)
if not common or dup:
    sys.exit(f"FATAL: {len(common)} common strains, duplicate truth columns {dup}")

per = open(PER_OUT, "w")
per.write("source\tmethod\tstrain\tgroup\tpairs\tcalled\tcorrect\tbreaks\n")
print(f"{'source':7s} {'method':26s} {'strains':>7s} {'pairs':>10s} {'call%':>7s} "
      f"{'concord':>8s} {'errors':>8s} {'brk F2':>7s} {'brk AI':>7s}")
seen_pairs = set()
for (src, m) in sorted(calls):
    tot = dict(pairs=0, called=0, correct=0)
    brk = defaultdict(list)
    for s in common:
        j = truth_col(s)
        pairs = called = correct = breaks = 0
        for c, segs in calls[(src, m)][s].items():
            segs.sort()
            for x, y in zip(segs, segs[1:]):
                if y[0] <= x[1] or x[0] > x[1]:
                    sys.exit(f"FATAL: {src} {m} {s} {c}: overlapping or inverted segments {x} {y}")
            breaks += sum(1 for k in range(1, len(segs)) if segs[k][2] != segs[k-1][2])
        for c, pts in snp.items():
            segs = calls[(src, m)][s].get(c, [])
            st = [x[0] for x in segs]
            for p, i in pts:
                t = rows[i][j]
                if t not in ("B", "D"):
                    continue
                pairs += 1
                k = bisect.bisect_right(st, p) - 1
                if k >= 0 and segs[k][1] >= p:
                    called += 1
                    correct += segs[k][2] == t
        per.write(f"{src}\t{m}\t{s}\t{group(s)}\t{pairs}\t{called}\t{correct}\t{breaks}\n")
        tot["pairs"] += pairs; tot["called"] += called; tot["correct"] += correct
        brk[group(s)].append(breaks)
    p, cl, ok = tot["pairs"], tot["called"], tot["correct"]
    seen_pairs.add(p)
    if len(seen_pairs) > 1 or not cl or ok / cl < 0.5:
        sys.exit(f"FATAL: {src} {m}: pairs {sorted(seen_pairs)} differ across methods, or concordance {ok}/{cl} below 0.5 (sign bug?)")
    print(f"{src:7s} {m:26s} {len(common):7d} {p:10d} {100*cl/p:7.2f} {ok/cl:8.5f} "
          f"{cl-ok:8d} {np.median(brk['F2']):7.0f} {np.median(brk['AI']):7.0f}")
per.close()
print("median breaks expected from GeneNetwork: F2 46, AI 92", file=sys.stderr)
