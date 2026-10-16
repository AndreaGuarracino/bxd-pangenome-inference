"""Thresholds and dataset independence for expression votes, judged by DNA.

Votes: multi.py <out>.votes.tsv.gz run at low thresholds. For each -logP, group separation (sd) and minimum number of
agreeing datasets (none against): votes of a strain within MERGE Mb pool into loci as in multi.py; a locus is confident
when >= K datasets agree and none disagree. Each confident locus is checked against the tuning DNA (GATK) and the
holdout DNA (BC-BXD, never used to choose). Datasets in EXCLUDE are left out (the one-dataset-per-study rule).
Independence: per dataset pair, over strain x locus where both vote and the tuning DNA calls B or D (base thresholds),
observed co-errors (both against DNA) divided by expected (n x error rate A x error rate B).
Grids are comma lists; combinations run in parallel (THREADS processes).
each:<prefix> instead of the exclude list adds every dataset with that prefix alone to the others (first cut only).
Tiers (optional <weak_logps> <weak_seps>): loci from strong votes (logps, seps); weak votes (>= weak cut, below strong)
within MERGE Mb of a locus can confirm it (count as agreeing datasets) but never veto; only strong votes veto. -> <out>.tier.tsv
Usage: sweep.py <votes.tsv.gz> <tune=dir:src:method> <holdout=dir:src:method> <exclude,list|-|each:prefix> <merge_mb> <logps> <seps> <ks> <threads> <out_prefix> [<weak_logps> <weak_seps>]
"""
import bisect, csv, glob, gzip, itertools, multiprocessing as mp, os, sys
from collections import defaultdict
import builtins as _b, gzip as _gz
open = lambda p, m="r", **k: _gz.open(p, m if "b" in m else m.replace("r", "rt").replace("w", "wt"), **k) if str(p).endswith(".gz") else _b.open(p, m, **k)   # .gz read and written transparently
VOTES, TUNE, HOLD, EXCL, MERGE, LPS, SEPS, KS, THREADS, OUT = sys.argv[1:11]
LPS, SEPS, KS = [[float(x) for x in a.split(",")] for a in (LPS, SEPS, KS)]
WLPS, WSEPS = ([float(x) for x in a.split(",")] for a in sys.argv[11:13]) if len(sys.argv) > 12 else (None, None)
EACH = EXCL[5:] if EXCL.startswith("each:") else None           # each:<prefix>: add each prefixed dataset alone to the rest
EXCL, MERGE = (set() if EACH else set(EXCL.split(",")) - {"-"}), float(MERGE) * 1e6


def seg_load(spec):
    d, src, meth = spec.split("=", 1)[1].split(":")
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
    L, st_ = S.get(q, {}).get(c, ([], []))
    k = bisect.bisect_right(st_, p) - 1
    return L[k][2] if k >= 0 and L[k][1] >= p else "U"


T, H = seg_load(TUNE), seg_load(HOLD)
V = []
with gzip.open(VOTES, "rt") as f:
    next(f)
    for l in f:
        q, c, p, ds, gene, probe, call, sdm, lp, sep, near = l.rstrip("\n").split("\t")
        if near == "1" and ds not in EXCL:
            V.append((q, c, int(p), ds, call, float(lp), float(sep)))
V.sort(key=lambda v: (v[0], v[1], v[2]))                    # grouping needs no per-call sort
print(f"votes near peak {len(V)}, datasets {len({v[3] for v in V})}, excluded {sorted(EXCL)}", file=sys.stderr)
if not V:
    sys.exit("FATAL: no votes")


def loci(lp, sep, VV=None):
    by = defaultdict(list)
    for v in (V if VV is None else VV):
        if v[5] >= lp and v[6] >= sep:
            by[(v[0], v[1])].append(v)
    out = []
    for (q, c), L in by.items():
        g = [L[0]]
        for v in L[1:]:
            if v[2] - g[-1][2] <= MERGE:
                g.append(v)
            else:
                out.append((q, c, g))
                g = [v]
        out.append((q, c, g))
    return out


def rows(cut, VV=None):
    lp, sep = cut
    G, out = loci(lp, sep, VV), []
    for k in KS:
        n = tn = te = hn = he = 0
        for q, c, g in G:
            dB, dD = {v[3] for v in g if v[4] == "B"}, {v[3] for v in g if v[4] == "D"}
            if (len(dB) >= k and not dD) or (len(dD) >= k and not dB):
                call, n = ("B" if dB else "D"), n + 1
                mid = (g[0][2] + g[-1][2]) // 2
                t, h = seg_at(T, q, c, mid), seg_at(H, q, c, mid)
                if t in ("B", "D"):
                    tn, te = tn + 1, te + (t != call)
                if h in ("B", "D"):
                    hn, he = hn + 1, he + (h != call)
        out.append(f"{lp:g}\t{sep:g}\t{k:g}\t{n}\t{tn}\t{te}\t{te / max(tn, 1):.4f}\t{hn}\t{he}\t{he / max(hn, 1):.4f}\n")
    return out


if EACH:
    xs = sorted({v[3] for v in V if v[3].startswith(EACH)})
    base = [v for v in V if not v[3].startswith(EACH)]
    def one(x):
        return rows((LPS[0], SEPS[0]), base + [v for v in V if v[3] == x])
    with mp.get_context("fork").Pool(int(THREADS)) as pool:
        res = [rows((LPS[0], SEPS[0]), base)] + pool.map(one, xs, chunksize=1)
    o = open(f"{OUT}.each.tsv", "w")
    o.write("added\tmin_logp\tmin_sep_sd\tmin_datasets\tconfident\ttune_compared\ttune_against\ttune_rate\thold_compared\thold_against\thold_rate\n")
    for x, r in zip(["none"] + xs, res):
        o.writelines(f"{x}\t{line}" for line in r)
    o.close()
    print(f"datasets added one at a time: {len(xs)}", file=sys.stderr)
    sys.exit(0)
# tiers: weak votes confirm, only strong ones veto
if WLPS:
    PC = defaultdict(list)
    for v in V:
        PC[(v[0], v[1])].append(v)
    PP = {k: [v[2] for v in L] for k, L in PC.items()}

    def tier(cut):
        lp, sep, wlp, wsep = cut
        G, out = loci(lp, sep), []
        for k in KS:
            n = tn = te = hn = he = nw = 0
            for q, c, g in G:
                dB, dD = {v[3] for v in g if v[4] == "B"}, {v[3] for v in g if v[4] == "D"}
                if dB and dD:
                    continue
                call, ds = ("B", dB) if dB else ("D", dD)
                P, L = PP[(q, c)], PC[(q, c)]
                i, j = bisect.bisect_left(P, g[0][2] - MERGE), bisect.bisect_right(P, g[-1][2] + MERGE)
                w = {v[3] for v in L[i:j] if v[4] == call and v[5] >= wlp and v[6] >= wsep} - ds
                if len(ds) + len(w) < k:
                    continue
                n, nw = n + 1, nw + (len(ds) < k)
                mid = (g[0][2] + g[-1][2]) // 2
                t, h = seg_at(T, q, c, mid), seg_at(H, q, c, mid)
                if t in ("B", "D"):
                    tn, te = tn + 1, te + (t != call)
                if h in ("B", "D"):
                    hn, he = hn + 1, he + (h != call)
            out.append(f"{lp:g}\t{sep:g}\t{wlp:g}\t{wsep:g}\t{k:g}\t{n}\t{nw}\t{tn}\t{te}\t{te / max(tn, 1):.4f}\t{hn}\t{he}\t{he / max(hn, 1):.4f}\n")
        return out

    cuts = [(lp, sep, wlp, wsep) for lp in LPS for sep in SEPS for wlp in WLPS for wsep in WSEPS if wlp <= lp and wsep <= sep]
    with mp.get_context("fork").Pool(int(THREADS)) as pool:
        res = pool.map(tier, cuts, chunksize=1)
    # known answer: weak cut = strong cut is the plain rule
    ref = {tuple(r.split("\t")[:3]): r.split("\t")[3] for r in rows((LPS[0], SEPS[0]))}
    eq = [r for rr in res for r in rr if r.split("\t")[0] == f"{LPS[0]:g}" and r.split("\t")[1] == f"{SEPS[0]:g}" and r.split("\t")[2] == f"{LPS[0]:g}" and r.split("\t")[3] == f"{SEPS[0]:g}"]
    for r in eq:
        f = r.split("\t")
        if ref[(f[0], f[1], f[4])] != f[5]:
            sys.exit(f"FATAL: tier with weak = strong gives {f[5]} loci, plain rule {ref[(f[0], f[1], f[4])]} ({f[0]}, {f[1]}, k {f[4]})")
    print(f"known answer: weak = strong equals the plain rule in {len(eq)} rows", file=sys.stderr)
    with open(f"{OUT}.tier.tsv", "w") as o:
        o.write("min_logp\tmin_sep_sd\tweak_logp\tweak_sep_sd\tmin_datasets\tconfident\tweak_confirmed\ttune_compared\ttune_against\ttune_rate\thold_compared\thold_against\thold_rate\n")
        for r in res:
            o.writelines(r)
    print(f"tier combinations {len(cuts) * len(KS)}", file=sys.stderr)
    sys.exit(0)
cuts = [(lp, sep) for lp in LPS for sep in SEPS]
with mp.get_context("fork").Pool(int(THREADS)) as pool:
    res = pool.map(rows, cuts, chunksize=1)
o = open(f"{OUT}.thresholds.tsv", "w")
o.write("min_logp\tmin_sep_sd\tmin_datasets\tconfident\ttune_compared\ttune_against\ttune_rate\thold_compared\thold_against\thold_rate\n")
for r in res:
    o.writelines(r)
o.close()
print(f"combinations {len(cuts) * len(KS)}", file=sys.stderr)
# independence at the base thresholds
G = loci(10, 2)
per = defaultdict(dict)                                     # (strain, chr, locus start) -> dataset -> against DNA?
for q, c, g in G:
    t = seg_at(T, q, c, (g[0][2] + g[-1][2]) // 2)
    if t not in ("B", "D"):
        continue
    for ds in {v[3] for v in g}:
        calls = {v[4] for v in g if v[3] == ds}
        if len(calls) == 1:
            per[(q, c, g[0][2])][ds] = calls.pop() != t
rate = defaultdict(lambda: [0, 0])
for d in per.values():
    for ds, e in d.items():
        rate[ds][0] += 1
        rate[ds][1] += e
pair = defaultdict(lambda: [0, 0])
for d in per.values():
    for a, b in itertools.combinations(sorted(d), 2):
        pair[(a, b)][0] += 1
        pair[(a, b)][1] += d[a] and d[b]
o = open(f"{OUT}.pairs.tsv", "w")
o.write("dataset_a\tdataset_b\tshared_loci\tco_errors\texpected\tratio\n")
for (a, b), (n, ce) in sorted(pair.items()):
    ex = n * (rate[a][1] / rate[a][0]) * (rate[b][1] / rate[b][0])
    o.write(f"{a}\t{b}\t{n}\t{ce}\t{ex:.3f}\t{ce / ex if ex else float('nan'):.2f}\n")
o.close()
o = open(f"{OUT}.datasets.tsv", "w")
o.write("dataset\tloci\tagainst_dna\trate\n")
for ds, (n, e) in sorted(rate.items(), key=lambda x: -x[1][1] / x[1][0]):
    o.write(f"{ds}\t{n}\t{e}\t{e / n:.4f}\n")
o.close()
print(f"datasets with loci {len(rate)}, pairs {len(pair)}", file=sys.stderr)
