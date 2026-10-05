"""B- and D-specific k-mers seen in a strain's reads over each window (para0 k-mers, mcdef graph).

Usage: kmer_dna.py <mcdef.coords.tsv> <scores_dir> <windows.tsv> <strains.txt> <out.tsv>
windows.tsv: id, strain (or * for every strain in strains.txt), chr, start_mb, end_mb; header line first.
dna: B if B k-mers > 0.8 seen and D < 0.2, D the reverse, else mixed; none without founder k-mers.
"""
import bisect, csv, glob, os, sys
from collections import defaultdict
import builtins as _b, gzip as _gz
open = lambda p, m="r", **k: _gz.open(p, m if "b" in m else m.replace("r", "rt").replace("w", "wt"), **k) if str(p).endswith(".gz") else _b.open(p, m, **k)   # .gz read and written transparently
COORDS, SC, WIN, STR, OUT = sys.argv[1:6]
strains = [l.strip() for l in open(STR) if l.strip()]
W = list(csv.DictReader(open(WIN), delimiter="\t"))
by = defaultdict(list)                       # chr -> sorted (start_bp, end_bp, window index)
for i, w in enumerate(W):
    by["chr" + w["chr"]].append((float(w["start_mb"]) * 1e6, float(w["end_mb"]) * 1e6, i))
want = defaultdict(list)
for r in csv.DictReader(open(COORDS), delimiter="\t"):
    if not r["mm10_start"] or r["mm10_contig"] not in by:
        continue
    a, b = int(r["mm10_start"]), int(r["mm10_end"])
    for s, e, i in by[r["mm10_contig"]]:
        if s <= b and a <= e:
            want[(r["chain"], r["subchain"])].append(i)
print(f"windows {len(W)}, subchains in any window {len(want)}, strains {len(strains)}")
acc = defaultdict(lambda: [0, 0, 0, 0, 0])   # (window, strain) -> subchains, B seen, B total, D seen, D total
for q in strains:
    if not any(w["strain"] in ("*", q) for w in W):
        continue
    f = [x for x in glob.glob(f"{SC}/scores.mcdef.{q}*.tsv") if os.path.basename(x).split(".")[2].split("_")[0] == q and "Cep290" not in x]
    if len(f) != 1:
        sys.exit(f"FATAL: {len(f)} score files for {q}")
    hdr = None
    for l in open(f[0]):
        x = l.rstrip("\n").split("\t")
        if hdr is None:
            hdr = {h.lstrip("#"): j for j, h in enumerate(x)}
            continue
        ws = want.get((x[hdr["chain"]], x[hdr["subchain"]]))
        if not ws:
            continue
        g = lambda fd, e: sum(float(x[hdr[f"n{fd}_{e}_{m}_para0"]]) for m in ("local", "elsewhere", "novel"))
        bo, bm, do, dm = g("B", "obs"), g("B", "missing"), g("D", "obs"), g("D", "missing")
        for i in ws:
            if W[i]["strain"] in ("*", q):
                a = acc[(i, q)]
                a[0] += 1; a[1] += bo; a[2] += bo + bm; a[3] += do; a[4] += do + dm
out = open(OUT, "w")
out.write("id\tstrain\tchr\tstart_mb\tend_mb\tsubchains\tB_seen\tB_total\tD_seen\tD_total\tB_frac\tD_frac\tdna\n")
n = defaultdict(int)
for i, w in enumerate(W):
    for q in (strains if w["strain"] == "*" else [w["strain"]]):
        sc, bo, bt, do, dt = acc.get((i, q), [0, 0, 0, 0, 0])
        bf, df = (bo / bt if bt else None), (do / dt if dt else None)
        call = "none" if bf is None or df is None else "B" if bf > 0.8 and df < 0.2 else "D" if df > 0.8 and bf < 0.2 else "mixed"
        n[call] += 1
        out.write(f"{w['id']}\t{q}\t{w['chr']}\t{w['start_mb']}\t{w['end_mb']}\t{sc}\t{bo:.0f}\t{bt:.0f}\t{do:.0f}\t{dt:.0f}\t"
                  f"{'NA' if bf is None else f'{bf:.3f}'}\t{'NA' if df is None else f'{df:.3f}'}\t{call}\n")
out.close()
print("calls: " + ", ".join(f"{k} {v}" for k, v in sorted(n.items())))
if sum(n.values()) == 0 or n["none"] == sum(n.values()):
    sys.exit("FATAL: no window has founder k-mers")
