"""Every expression dataset votes on every strain's genotype at every cis gene; votes are compared with each genotype source.

Per dataset: cis genes = probe sets with best cis -logP >= MINP in any of its scans, whose genome-wide peak in GeneNetwork
(traits Peak Chr, Peak Mb) lies on the same chromosome within 5 Mb of the gene, so a far peak's shoulder never votes. Groups B and D = strains whose reference
genotype (REF: a segment source, read at the gene itself) is B or D there, the voting strain left out. A strain votes when
the two group means are at least SEP pooled sd apart: B or D by the nearer mean, and its distance in sd from that mean.
Votes of the same strain at genes within MERGE Mb are pooled across datasets into one locus call (majority, ties none).
Each locus call is then checked against GeneNetwork (markers flanking the locus) and every segment source (at the locus).
Every vote, near peak or not, goes to <out_prefix>.votes.tsv.gz with its -logP, group separation (sd) and near flag.
Usage: multi.py <truth.geno> <ref=dir:src:method> <min_logp> <sep> <merge_mb> <out_prefix> <name|expr|traits|scan_dir[,scan_dir]>... -- <label=dir:src:method>...
"""
import bisect, glob, gzip, json, os, statistics as st, sys
from collections import defaultdict
import builtins as _b, gzip as _gz
open = lambda p, m="r", **k: _gz.open(p, m if "b" in m else m.replace("r", "rt").replace("w", "wt"), **k) if str(p).endswith(".gz") else _b.open(p, m, **k)   # .gz read and written transparently
args = sys.argv[1:]
cut = args.index("--")
G, REF, MINP, SEP, MERGE, OUT = args[:6]
MINP, SEP, MERGE = float(MINP), float(SEP), float(MERGE)
DS = [x.split("|") for x in args[6:cut]]
SRC = [x.split("=", 1) for x in args[cut + 1:]]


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
                L[c[3:]].append((int(a), int(b), v))
        S[q.split("_")[0]] = {c: (sorted(v), [x[0] for x in sorted(v)]) for c, v in L.items()}
    if not S:
        sys.exit(f"FATAL: no segments for {spec}")
    return S


def seg_at(S, q, c, p):
    L, st_ = S.get(q, {}).get(c, ([], []))
    k = bisect.bisect_right(st_, p) - 1
    return L[k][2] if k >= 0 and L[k][1] >= p else "U"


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
gpos = defaultdict(list)
for m in mk:
    gpos[m[0]].append((int(round(float(m[3]) * 1e6)), m))
for c in gpos:
    gpos[c].sort(key=lambda x: x[0])


def gn_at(q, c, p):
    """GeneNetwork at p: the call when both flanking markers agree, else 'X' (breakpoint between them)."""
    if q not in col:
        return "-"
    L = gpos.get(c, [])
    k = bisect.bisect_right([x[0] for x in L], p)
    calls = [x[1][col[q]] for x in L[max(0, k - 1):k + 1]]
    calls = [x for x in calls if x in "BDH"]
    return calls[0] if calls and len(set(calls)) == 1 else "X" if calls else "U"


ref = seg_load(REF)
srcs = [(lab, seg_load(spec)) for lab, spec in SRC]
votes, silent = defaultdict(list), []                        # (strain, chr) -> (bp, dataset, gene, call, sd_from_mean)
vo = gzip.open(f"{OUT}.votes.tsv.gz", "wt")
vo.write("strain\tchr\tbp\tdataset\tgene\tprobe\tcall\tsd_from_mean\tlogp\tsep_sd\tnear\tpos\n")   # pos: 0 = B group mean, 1 = D group mean
for name, expr, traits, scans in DS:
    T = {t["Name"]: t for t in json.load(open(traits)) if t.get("Mb") and str(t.get("Chr")) not in ("Un", "M", "Y", "None")}
    best = {}
    for d in scans.split(","):
        for l in open(f"{d}/scan.tsv"):
            f = l.rstrip("\n").split("\t")
            if f[0] != "probe" and f[7] != "NA":
                best[f[0]] = max(best.get(f[0], 0.0), float(f[7]))
    near = lambda t: str(t.get("Peak Chr")) == str(t["Chr"]) and t.get("Peak Mb") is not None and abs(float(t["Peak Mb"]) - t["Mb"]) <= 5
    strong = {p for p, v in best.items() if v >= MINP and p in T}
    cis = {p for p in strong if near(T[p])}
    print(f"{name}: cis -logP >= {MINP:g} {len(strong)}, genome-wide peak elsewhere {len(strong) - len(cis)}", file=sys.stderr)
    eh, n_call, n_gene = None, 0, 0
    for l in open(expr, errors="replace"):
        if l.startswith("ProbeSet"):
            eh = l.rstrip("\n").split("\t")
            continue
        if not eh:
            continue
        f = l.rstrip("\n").split("\t")
        if len(f) != len(eh) or f[0] not in strong:
            continue
        isnear = f[0] in cis
        t = T[f[0]]
        c, p = str(t["Chr"]), int(t["Mb"] * 1e6)
        E = {s: float(x) for s, x in zip(eh[14:], f[14:]) if s.startswith("BXD") and x not in ("", "x")}
        g = {s: seg_at(ref, s, c, p) for s in E}
        used = False
        for q, e in E.items():
            b = [v for s, v in E.items() if s != q and g[s] == "B"]
            d = [v for s, v in E.items() if s != q and g[s] == "D"]
            if len(b) < 5 or len(d) < 5:
                continue
            sd = ((st.pvariance(b) * len(b) + st.pvariance(d) * len(d)) / (len(b) + len(d))) ** 0.5 or 1e-9
            mb, md = st.mean(b), st.mean(d)
            if abs(mb - md) < SEP * sd:
                continue
            call = "B" if abs(e - mb) < abs(e - md) else "D"
            vo.write(f"{q}\t{c}\t{p}\t{name}\t{t.get('Symbol') or f[0]}\t{f[0]}\t{call}\t{abs(e - (mb if call == 'B' else md)) / sd:.3f}\t{best[f[0]]!r}\t{abs(mb - md) / sd!r}\t{int(isnear)}\t{(e - mb) / (md - mb):.3f}\n")
            if not isnear:
                continue
            votes[(q, c)].append((p, name, t.get("Symbol") or f[0], call, abs(e - (mb if call == "B" else md)) / sd))
            n_call += 1
            used = True
        n_gene += used
    print(f"{name}: cis probe sets {len(cis)}, voting genes {n_gene}, strain votes {n_call}", file=sys.stderr)
    if n_call == 0:
        silent.append(name)                       # no cis gene separates B from D here: listed, not fatal
vo.close()
print(f"datasets without votes {len(silent)}: {', '.join(silent)}", file=sys.stderr)
if len(silent) == len(DS):
    sys.exit("FATAL: no dataset votes")
# pool votes into loci per strain
o = open(f"{OUT}.loci.tsv", "w")
o.write("strain\tchr\tstart_mb\tend_mb\tdatasets\tgenes\tvotes_B\tvotes_D\tcall\tgenenetwork\t" + "\t".join(l for l, _ in srcs) + "\tevidence\n")
agree = defaultdict(lambda: [0, 0])
nloc = 0
for (q, c), V in votes.items():
    V.sort()
    groups = []
    for v in V:
        if groups and v[0] - groups[-1][-1][0] <= MERGE * 1e6:
            groups[-1].append(v)
        else:
            groups.append([v])
    for L in groups:
        nb, nd = sum(v[3] == "B" for v in L), sum(v[3] == "D" for v in L)
        call = "B" if nb > nd else "D" if nd > nb else "tie"
        a, b = L[0][0], L[-1][0]
        mid = (a + b) // 2
        gn = gn_at(q, c, mid)
        sc = [seg_at(S, q, c, mid) for _, S in srcs]
        if call in "BD":
            for lab, x in [("GeneNetwork", gn)] + [(l, s) for (l, _), s in zip(srcs, sc)]:
                if x in "BD":
                    agree[lab][0] += 1
                    agree[lab][1] += x == call
        nloc += 1
        ev = ",".join(f"{v[1]}:{v[2]}@{v[0] / 1e6:.3f}:{v[3]}" for v in L)   # dataset:gene@Mb:call
        o.write(f"{q}\t{c}\t{a / 1e6:.3f}\t{b / 1e6:.3f}\t{len({v[1] for v in L})}\t{len({v[2] for v in L})}\t{nb}\t{nd}\t{call}\t{gn}\t" + "\t".join(sc) + f"\t{ev}\n")
o.close()
if nloc == 0:
    sys.exit("FATAL: no locus")
print(f"loci {nloc} (strain x locus)", file=sys.stderr)
for lab, (n, ok) in agree.items():
    print(f"  {lab:28s} loci compared {n:7d}, agree with expression {ok:7d} ({ok / max(n, 1):.4f})", file=sys.stderr)
