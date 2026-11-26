"""Are GN small-error runs placed at random? Permutation test against runs drawn with the same strain, chromosome and marker count.

Null run: the same number of consecutive markers, at a random start among the GN markers where that strain has a DNA call
(GATK and the consensus agree; where the GATK window has no call, the GATK SNPs at the marker reading the consensus call on a tract
>= 2 kb stand in, as in gn_small_errors.py), on the same chromosome. Properties of a run (at its span; a one-marker run is a point):
gene density (genes per Mb, 1 Mb bin), GC (1 Mb bin), segdup overlap, repeat cover by class (10 kb bins), distance from the
chromosome start (centromere end), and clustering: pairs of runs of different strains within 1 Mb, runs sharing a GN marker.
Usage: gn_errors_perm.py <truth.txt[.gz]> <gn_small_errors.tsv> <mm10.annot.json> <region_dir> <gatk=dir/prefix:method> <consensus=dir/prefix:method> <N> <seed> <out.tsv> snp=<gn_markers_snp.tsv.gz>
Two-sided empirical p = (1 + null draws at least as far from the null mean as observed) / (N + 1). Groups: all runs, each verdict, each SNP check.
Checks: every observed run is a valid draw of its own null (its markers are eligible and consecutive).
"""
import bisect, collections, csv, glob, gzip, json, os, random, re, statistics as st, sys

TRUTH, CAND, ANN, REG, GKS, CNS, N, SEED, OUT = sys.argv[1:10]
if len(sys.argv) != 11 or not sys.argv[10].startswith("snp="):
    sys.exit("FATAL: give snp=<gn_markers_snp.tsv.gz> as the last argument")
N = int(N); random.seed(int(SEED))
op = lambda p: gzip.open(p, "rt") if p.endswith(".gz") else open(p)
CH = [str(c) for c in range(1, 20)] + ["X"]


def seg_load(spec):
    p, m = spec.split("=", 1)[1].rsplit(":", 1)
    S = {}
    for f in glob.glob(p + ".*.seg.tsv"):
        q = re.match(r"[^.]+\.(.+)\.seg\.tsv$", os.path.basename(f)).group(1)
        if "Cep290" in q:
            continue
        d = collections.defaultdict(list)
        for l in list(open(f))[1:]:
            x, c, a, b, v = l.rstrip("\n").split("\t")
            if x == m:
                d[c.replace("chr", "")].append((int(a), int(b), v))
        S[q.split("_")[0]] = {c: ([s[0] for s in sorted(L)], sorted(L)) for c, L in d.items()}
    return S


def at(S, c, p):
    st_, L = S.get(c, ((), ()))
    k = bisect.bisect_right(st_, p) - 1
    return L[k][2] if k >= 0 and L[k][1] >= p else "U"


GK, FL = seg_load(GKS), seg_load(CNS)
rows = [l.rstrip("\n").split("\t") for l in op(TRUTH) if not l.startswith(("#", "@"))]
H, rows = rows[0], [r for r in rows[1:] if r[0] in CH]
MK = collections.defaultdict(list)
for i, r in enumerate(rows):
    MK[r[0]].append((int(round(float(r[3]) * 1e6)), r[1], i))
for c in MK:
    MK[c].sort()
CL = [l.rstrip("\n").split("\t") for l in open(CAND)]
R = [dict(zip(CL[0], x)) for x in CL[1:]]
SNP = {(r["strain"], r["chr"], int(r["pos"])): (r["call"], int(r["tract_end"] or 0) - int(r["tract_start"] or 0)) for r in csv.DictReader(op(sys.argv[10][4:]), delimiter="\t")}


def dna(s, c, p):   # a DNA call at the marker: GATK window = consensus (B or D), or no window and the GATK SNPs read the consensus call over >= 2 kb
    g, f = at(GK[s], c, p), at(FL[s], c, p)
    x, sz = SNP.get((s, c, p), ("U", 0))
    return f in ("B", "D") and (g == f or g == "U" and x == f and sz >= 2000)


EL = {}   # (strain, chr) -> eligible markers [(bp, name)]
for s, c in {(r["strain"], r["chr"]) for r in R}:
    j = H.index(s)
    EL[(s, c)] = [(p, n) for p, n, i in MK[c] if rows[i][j] in ("B", "D") and dna(s, c, p)]
for r in R:
    names = [n for _, n in EL[(r["strain"], r["chr"])]]
    L = r["loci"].split(",")
    k = names.index(L[0]) if L[0] in names else -1
    if k < 0 or names[k:k + len(L)] != L:
        sys.exit(f"FATAL: run {r['strain']} chr{r['chr']} {r['start']} is not consecutive eligible markers")
A = json.load(open(ANN))
RG = {c: json.load(open(f"{REG}/chr{c}.json")) for c in CH}
SD = {c: [tuple(v) for v in A["segdup"].get("chr" + c, [])] for c in CH}
SDS = {c: [a for a, _ in SD[c]] for c in CH}


def props(c, a, b):
    m = (a + b) // 2
    dens, gc = A["density"]["chr" + c], A["gc"]["chr" + c]
    k = bisect.bisect_right(SDS[c], b) - 1
    sd = any(SD[c][i][1] >= a for i in range(max(0, k - 50), k + 1))
    rp = RG[c]["rep"]; i0, i1 = a // 10_000, b // 10_000
    rv = {kk: st.mean(rp[kk][i] if i < len(rp[kk]) else 0 for i in range(i0, i1 + 1)) for kk in rp}
    return dict(genes_per_mb=dens[m // 1_000_000] if m // 1_000_000 < len(dens) else 0, gc=gc[m // 1_000_000] if m // 1_000_000 < len(gc) and gc[m // 1_000_000] is not None else None,
                segdup=1.0 if sd else 0.0, mb_from_start=m / 1e6, **{f"{kk}_cover": v for kk, v in rv.items()})


def runset_stats(runs):   # runs: [(strain, chr, a, b, names)]
    P = [props(c, a, b) for _, c, a, b, _ in runs]
    out = {k: st.mean(x[k] for x in P if x[k] is not None) for k in P[0]}
    by = collections.defaultdict(list)
    for s, c, a, b, _ in runs:
        by[c].append((a, b, s))
    near = 0
    for c, L in by.items():
        L.sort()
        for i, (a, b, s) in enumerate(L):
            for a2, b2, s2 in L[i + 1:]:
                if a2 > b + 1_000_000:
                    break
                near += s2 != s
    cnt = collections.Counter(n for s, _, _, _, ns in runs for n in set(ns))
    out["pairs_within_1mb"] = near
    out["runs_sharing_a_marker"] = sum(any(cnt[n] > 1 for n in ns) for _, _, _, _, ns in runs)
    return out


def draw(r):
    E = EL[(r["strain"], r["chr"])]; m = int(r["markers"]); k = random.randrange(len(E) - m + 1)
    return (r["strain"], r["chr"], E[k][0], E[k + m - 1][0], [n for _, n in E[k:k + m]])


groups = [("all runs", R)] + [(v, [r for r in R if r["verdict"] == v]) for v in ("GN error, expression agrees", "sequenced animal differs", "conflict", "DNA only")] + \
    [(f"SNP check: {v}", [r for r in R if r["snp_verdict"] == v]) for v in ("our DNA at the SNPs", "marker not diagnostic", "GN right at the SNPs: our breakpoint, not a GN error")]
res = []
for g, G in groups:
    if len(G) < 2:
        continue
    obs = runset_stats([(r["strain"], r["chr"], int(r["start"]), int(r["end"]), r["loci"].split(",")) for r in G])
    null = [runset_stats([draw(r) for r in G]) for _ in range(N)]
    for k, v in obs.items():
        z = [x[k] for x in null]; mu = st.mean(z); zs = sorted(z)
        p = (1 + sum(abs(x - mu) >= abs(v - mu) for x in z)) / (N + 1)
        res.append((g, len(G), k, round(v, 4), round(mu, 4), round(zs[int(0.025 * N)], 4), round(zs[int(0.975 * N) - 1], 4), round(p, 4)))
    print(f"{g}: {len(G)} runs done", file=sys.stderr)
with open(OUT, "w") as o:
    o.write("group\truns\tproperty\tobserved\tnull_mean\tnull_2.5%\tnull_97.5%\tp\n")
    o.writelines("\t".join(map(str, r)) + "\n" for r in res)
print(f"N {N}, seed {SEED}; wrote {OUT}", file=sys.stderr)
