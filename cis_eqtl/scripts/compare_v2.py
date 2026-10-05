"""Compare genotype versions on cis-eQTLs: v1 against v2 scans of the same source and tissue, on the same probe sets.

Best cis -logP per probe set from each scan.tsv; probe sets tested in every version. Reported genome-wide and for probe sets
within 1 Mb of a non-segregating region of that source (monomorphic.tsv), the part v2 changes.
Usage: compare_v2.py <traits.json> <monomorphic.tsv> <label> <name=scan_dir>...
"""
import csv, json, sys
from collections import defaultdict
import builtins as _b, gzip as _gz
open = lambda p, m="r", **k: _gz.open(p, m if "b" in m else m.replace("r", "rt").replace("w", "wt"), **k) if str(p).endswith(".gz") else _b.open(p, m, **k)   # .gz read and written transparently
TR, MONO, LAB = sys.argv[1:4]
V = [x.split("=", 1) for x in sys.argv[4:]]
T = {t["Name"]: (str(t["Chr"]), t["Mb"]) for t in json.load(open(TR)) if t.get("Mb")}   # as scan.py: no position, no cis test
R = defaultdict(list)
for r in csv.DictReader(open(MONO), delimiter="\t"):
    if r["source"] == LAB:
        R[r["chr"]].append((float(r["start_mb"]) - 1, float(r["end_mb"]) + 1))
B = {}
for name, d in V:
    b = {}
    for l in open(f"{d}/scan.tsv"):
        f = l.rstrip("\n").split("\t")
        if f[0] == "probe" or f[7] == "NA":
            continue
        v = float(f[7])
        if v > b.get(f[0], -1):
            b[f[0]] = v
    if not b:
        sys.exit(f"FATAL: empty scan {d}")
    B[name] = b
shared = set.intersection(*(set(b) for b in B.values()))
inr = {p for p in shared if p in T and any(a <= T[p][1] <= z for a, z in R.get(T[p][0], []))}
print(f"{LAB}: probe sets tested in all {len(V)} versions {len(shared)}, within 1 Mb of a non-segregating region {len(inr)}")
for sub, P in (("genome-wide", shared), ("non-segregating regions", inr)):
    for name, _ in V:
        v = [B[name][p] for p in P]
        print(f"  {sub:24s} {name:8s} >=10 {sum(x >= 10 for x in v):5d}  >=15 {sum(x >= 15 for x in v):5d}  sum(-logP >= 10) {sum(x for x in v if x >= 10):10.1f}  sum(all) {sum(v):10.1f}")
