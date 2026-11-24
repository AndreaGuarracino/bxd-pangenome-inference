"""GeneNetwork genotype fixes and doubtful markers, from the GN small-error runs found before any genotype fix.

Usage: gn_fixes.py <truth.fixed.txt.gz> <gn_small_errors.tsv> <votes.tsv.gz> <date> <out_fixes.tsv> <out_doubtful.tsv> [reviewed=strain:chr:start,...]
  truth: the GN copy with the BXD194 column removed and no genotype fix; gn_small_errors.tsv: its runs.
Fixes, in this order, each on runs not already fixed:
  1. runs where the DNA and the expression agree against GN, sure by six rules: at most 1 cis-eQTL gene with GN (and then >= 10 with
     the DNA); the DNA side voted by >= 2 datasets and by >= 4 times as many datasets as the GN side; no k-mer method calling the GN
     genotype; BC-BXD not siding with GN; no H at the ends;
  2. the runs named in reviewed= (reviewed with the user);
  3. DNA-only runs of 0.5 Mb or more, first to last marker (Rob Williams, call 2026-11-12);
  4. GN markers wrong in >= 3 strains that contradict both GN neighbours in every disagreeing strain: one fix per strain and marker.
Doubtful: the other GN markers wrong in >= 3 strains (GN agrees with its neighbours: a short tract in our DNA only; or mixed).
Votes and segments are read as gn_small_errors.py does (cis votes, -logP >= 10, >= 1 sd, not GN1051, between the agreeing flanks).
"""
import bisect, collections, csv, glob, gzip, os, sys

TRUTH, RUNS, VOTES, DATE, OUTF, OUTD = sys.argv[1:7]
REV = {tuple(x.split(":")) for x in dict(a.split("=", 1) for a in sys.argv[7:]).get("reviewed", "").split(",") if x}
rows = [l.rstrip("\n").split("\t") for l in gzip.open(TRUTH, "rt") if l[0] not in "#@"]
H, body = rows[0], rows[1:]
if any("genotype fixes" in l for l in gzip.open(TRUTH, "rt") if l.startswith("#")):
    sys.exit(f"FATAL: {TRUTH} already carries genotype fixes; give the copy without them")
idx = {r[1]: i for i, r in enumerate(body)}
print(f"truth: markers {len(body)}, strains {len(H) - 4}", file=sys.stderr)


def segs(d):
    S = {}
    for f in glob.glob(f"calls/{d}/{d}.*.seg.tsv"):
        L = collections.defaultdict(list)
        for l in list(open(f))[1:]:
            m, c, a, b, v = l.rstrip("\n").split("\t")
            L[c.replace("chr", "")].append((int(a), int(b), v))
        S[os.path.basename(f).split(".")[1].split("_")[0]] = {c: sorted(v) for c, v in L.items()}
    return S


def at(S, q, c, p):
    L = S.get(q, {}).get(c, [])
    k = bisect.bisect_right([x[0] for x in L], p) - 1
    return L[k][2] if k >= 0 and L[k][1] >= p else "U"


KM, KP, BC, CO = (segs(d) for d in ("kmer_mc", "kmer_pggb", "bcbxd", "consensus"))
GM = collections.defaultdict(list)
for r in body:
    GM[r[0]].append((int(round(float(r[3]) * 1e6)), r))


def gn_near(q, c, p):
    j = H.index(q)
    L = [(pp, r[j]) for pp, r in GM[c] if r[j] in "BD"]
    k = bisect.bisect_left(L, (p, ""))
    return min((L[i] for i in (k - 1, k) if 0 <= i < len(L)), key=lambda t: abs(t[0] - p))[1]


R = list(csv.DictReader(open(RUNS), delimiter="\t"))
V = collections.defaultdict(list)
with gzip.open(VOTES, "rt") as f:
    next(f)
    for l in f:
        x = l.split("\t")
        if x[10] == "1" and x[3] != "GN1051" and float(x[8]) >= 10 and float(x[9]) >= 1:
            V[(x[0], x[1])].append((int(x[2]), x[3], x[6]))
fixes, done = [], set()   # done: (strain, marker) cells fixed
key = lambda r: (r["strain"], r["chr"], r["start"])


def add(r, basis, loci=None, dsd="", dsg=""):
    L = loci or r["loci"].split(",")
    p = [int(round(float(body[idx[m]][3]) * 1e6)) for m in L]
    fixes.append([r["strain"], r["chr"], str(p[0]), str(p[-1]), str(len(L)), body[idx[L[0]]][H.index(r["strain"])], r["dna"],
                  r["genes_dna"], r["genes_gn"], str(dsd), str(dsg), DATE, basis, ",".join(L)])
    done.update((r["strain"], m) for m in L)


# 1 and 2: runs where the DNA and the expression agree against GN
for r in (r for r in R if r["verdict"] == "GN error, expression agrees"):
    q, c, dna, gn = r["strain"], r["chr"], r["dna"], r["gn"]
    pos = [int(round(float(body[idx[m]][3]) * 1e6)) for m in r["loci"].split(",")]
    lo = int(r["prev_agree"]) if r["prev_agree"] else pos[0] - 10 ** 6
    hi = int(r["next_agree"]) if r["next_agree"] else pos[-1] + 10 ** 6
    km, kp, bc = ([at(S, q, c, p) for p in pos] for S in (KM, KP, BC))
    DS = {dna: set(), gn: set()}
    for p, d, call in V.get((q, c), []):
        if lo < p < hi and at(CO, q, c, p) == dna and gn_near(q, c, p) == gn and call in DS:
            DS[call].add(d)
    gd, gg = int(r["genes_dna"]), int(r["genes_gn"])
    sure = (gg == 0 or (gg == 1 and gd >= 10)) and len(DS[dna]) >= 2 and len(DS[gn]) <= len(DS[dna]) / 4 and gn not in km + kp \
        and bc.count(gn) <= bc.count(dna) and not r["ends"]
    if sure:
        add(r, "sure by the six rules", dsd=len(DS[dna]), dsg=len(DS[gn]))
    elif key(r) in REV:
        add(r, "reviewed with the user")
missing = REV - {key(r) for r in R if r["verdict"] == "GN error, expression agrees"}
if missing:
    sys.exit(f"FATAL: reviewed runs not found among the expression-confirmed runs: {sorted(missing)}")
left = [r for r in R if not any((r["strain"], m) in done for m in r["loci"].split(","))]
print(f"expression-confirmed fixes: {len(fixes)}; runs left {len(left)} of {len(R)}", file=sys.stderr)
# 3: long DNA-only runs
for r in left:
    if r["verdict"] == "DNA only" and int(r["end"]) - int(r["start"]) >= 500000:
        add(r, "DNA only, run of 0.5 Mb or more (Rob Williams, call 2026-11-12)")
# 4: GN markers wrong in >= 3 strains, on the GN copy with the fixes above
G = [list(r) for r in body]
for f in fixes:
    for m in f[13].split(","):
        G[idx[m]][H.index(f[0])] = f[6]
W = collections.defaultdict(dict)
for r in left:
    for m in r["loci"].split(","):
        W[m][r["strain"]] = r
doubt, nA = [], 0
for m, v in sorted(W.items(), key=lambda t: idx[t[0]]):
    if len(v) < 3:
        continue
    i, c = idx[m], body[idx[m]][0]
    prev = next(G[k] for k in range(i - 1, -1, -1) if G[k][0] == c)
    nxt = next(G[k] for k in range(i + 1, len(G)) if G[k][0] == c)
    sg = sum(prev[H.index(s)] == nxt[H.index(s)] != G[i][H.index(s)] for s in v)
    if sg == len(v):
        nA += 1
        for s, r in sorted(v.items()):
            if (s, m) not in done:
                add(r, "GN marker error: contradicts both GN neighbours in every disagreeing strain", loci=[m])
    else:
        doubt.append([m, c, str(int(round(float(body[i][3]) * 1e6))), ",".join(sorted(v)), str(len(v)),
                      "our DNA only: a short tract at a marker where GN agrees with both neighbours" if sg == 0 else "mixed: GN contradicts its neighbours in some strains only"])
fixes.sort(key=lambda x: (x[0], x[1], int(x[2])))
if any(x[5] not in "BD" or x[6] not in "BD" or x[5] == x[6] for x in fixes):
    sys.exit("FATAL: a fix does not change B to D or D to B")
with open(OUTF, "w") as o:
    o.write("strain\tchr\tstart\tend\tmarkers\tfrom\tto\tgenes_dna\tgenes_gn\tdatasets_dna\tdatasets_gn\tapproved\tbasis\tloci\n")
    o.writelines("\t".join(x) + "\n" for x in fixes)
doubt.sort(key=lambda d: (d[1].zfill(2), int(d[2])))
with open(OUTD, "w") as o:
    o.write("marker\tchr\tpos\tstrains\tn_strains\treason\n")
    o.writelines("\t".join(d) + "\n" for d in doubt)
C = collections.Counter(x[12] for x in fixes)
print(f"fixes {len(fixes)} rows, {sum(int(x[4]) for x in fixes)} markers: " + "; ".join(f"{k} {v}" for k, v in C.items()), file=sys.stderr)
print(f"GN markers wrong in >= 3 strains: marker errors {nA}, doubtful {len(doubt)}", file=sys.stderr)
