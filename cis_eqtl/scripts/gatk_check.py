"""Score one reference source (GATK, BC-BXD, RNA) against expression loci and against every DNA source.

1. Confident expression loci (>= K experiments agree, none against): errors of GeneNetwork, k-mer MC v2 and the reference.
Method columns: those between genenetwork and evidence.
2. Every 100 kb inside the reference B/D segments: agreement of each source with it, outside and inside the MC v2 changes.
Usage: gatk_check.py <loci.tsv> <v2_log.tsv or -> <ref_label=dir:src:method> <label=dir:src:method>...
"""
import bisect, csv, glob, os, sys
from collections import Counter, defaultdict
import builtins as _b, gzip as _gz
open = lambda p, m="r", **k: _gz.open(p, m if "b" in m else m.replace("r", "rt").replace("w", "wt"), **k) if str(p).endswith(".gz") else _b.open(p, m, **k)   # .gz read and written transparently
LOCI, V2LOG, GSPEC = sys.argv[1:4]
SRC = [x.split("=", 1) for x in sys.argv[4:]]


def seg_load(spec):
    d, src, meth = spec.split(":")
    S = {}
    for fn in glob.glob(f"{d}/{src}.*.seg.tsv"):
        q = os.path.basename(fn).split(".")[1]
        if "Cep290" in q:
            continue
        L = defaultdict(list)
        for l in open(fn):
            m, c, a, b, v = l.rstrip("\n").split("\t")
            if m == meth:
                L[c.replace("chr", "")].append((int(a), int(b), v))
        S[q.split("_")[0]] = {c: (sorted(v), [x[0] for x in sorted(v)]) for c, v in L.items()}
    if not S:
        sys.exit(f"FATAL: no segments for {spec}")
    return S


def seg_at(S, q, c, p):
    if q not in S:
        return "-"
    L, st_ = S[q].get(c, ([], []))
    k = bisect.bisect_right(st_, p) - 1
    return L[k][2] if k >= 0 and L[k][1] >= p else "U"


GL, gs = GSPEC.split("=", 1)
G = seg_load(gs)
srcs = {lab: seg_load(spec) for lab, spec in SRC}
R = list(csv.DictReader(open(LOCI), delimiter="\t"))
H = list(R[0])
ARMS = H[H.index("genenetwork") + 1:H.index("evidence")]   # method columns of the loci file
M2 = "k-mer, MC v2" if "k-mer, MC v2" in ARMS else ARMS[0]
ds = lambda r, c: {e.split(":")[0] for e in r["evidence"].split(",") if e.endswith(":" + c)}
for K in ((0,) if "confident" in R[0] else (2, 3)):   # 0: the loci file's own confident column
    C = [r for r in R if r["confident"] == "1"] if K == 0 else [r for r in R if r["call"] in "BD" and len(ds(r, r["call"])) >= K and not ds(r, "D" if r["call"] == "B" else "B")]
    print(f"== {'confident column' if K == 0 else f'>= {K} experiments agree, none against'}: {len(C)} loci")
    T = Counter()
    for lab in ("genenetwork", *ARMS, GL):
        n = e = e65 = 0
        for r in C:
            g = seg_at(G, r["strain"], r["chr"], int((float(r["start_mb"]) + float(r["end_mb"])) / 2 * 1e6))
            x = g if lab == GL else r[lab]
            if lab == GL:
                T[(r["genenetwork"] == r["call"] if r["genenetwork"] in "BD" else r["genenetwork"], r[M2] == r["call"] if r[M2] in "BD" else r[M2], g == r["call"] if g in "BD" else g)] += 1
            if x in ("B", "D"):
                n += 1
                e += x != r["call"]
                e65 += x != r["call"] and r["strain"] != "BXD65b"
        print(f"  {lab:16s} compared {n:6d}, errors {e:4d} ({e / max(n, 1):.4f}); without BXD65b {e65} ({e65 / max(n, 1):.4f})")
    for lab, S in srcs.items():                   # every source at the same loci
        z = [seg_at(S, r["strain"], r["chr"], int((float(r["start_mb"]) + float(r["end_mb"])) / 2 * 1e6)) for r in C]
        n = sum(x in ("B", "D") for x in z)
        e = [r["strain"] for x, r in zip(z, C) if x in ("B", "D") and x != r["call"]]
        print(f"  {lab:14s} compared {n:6d}, errors {len(e):4d} ({len(e) / max(n, 1):.4f}); without BXD65b {sum(q != 'BXD65b' for q in e)}")
    print(f"  GeneNetwork, {M2}, {GL} (True = agrees with expression): " + ", ".join(f"{k} {v}" for k, v in T.most_common()))
    if sum(T.values()) != len(C):
        sys.exit("FATAL: locus count mismatch")
chg = defaultdict(list)
for r in (csv.DictReader(open(V2LOG), delimiter="\t") if V2LOG != "-" else []):   # "-": no change list, every window counts as outside
    chg[(r["strain"], r["chr"])].append((float(r["start_mb"]) * 1e6, float(r["end_mb"]) * 1e6))
common = sorted(set(G) & set.intersection(*(set(S) for S in srcs.values())))
print(f"== every 100 kb in {GL} B/D segments, strains in all sources {len(common)}")
cnt = {k: [[0, 0, 0], [0, 0, 0]] for k in srcs}
for q in common:
    for c, (L, _) in G[q].items():
        for a, b, v in L:
            if v not in "BD":
                continue
            for p in range(a - a % 100000 + 100000, b, 100000):
                ins = any(x <= p <= y for x, y in chg.get((q, c), []))
                for k, S in srcs.items():
                    w, z = seg_at(S, q, c, p), cnt[k][ins]
                    z[0] += w in "BD"
                    z[1] += w == v
                    z[2] += w not in "BD"
for k, (o, i) in cnt.items():
    print(f"  {k:14s} outside v2 changes: compared {o[0]:8d}, agree {o[1] / max(o[0], 1):.5f}, uncalled {o[2]:6d} | inside: compared {i[0]:6d}, agree {i[1] / max(i[0], 1):.4f}, uncalled {i[2]:5d}")
if not cnt or min(o[0] for o, _ in cnt.values()) == 0:
    sys.exit("FATAL: nothing compared")
