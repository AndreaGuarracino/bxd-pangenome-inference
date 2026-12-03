"""GeneNetwork genotype fixes and doubtful markers, from the GN small-error runs found before any genotype fix.

Usage: gn_fixes.py <truth.fixed.txt.gz> <gn_small_errors.tsv> <votes.tsv.gz> <date> <out_fixes.tsv> <out_doubtful.tsv> snp=<gn_markers_snp.tsv.gz> asm=<gn_markers_asm.tsv> [reviewed=strain:chr:start,...] [markers=strain:marker:date,...]
  truth: the GN copy with the BXD194 column removed and no genotype fix; gn_small_errors.tsv: its runs.
No fix at a cell where GATK, read SNP by SNP (gatk_seg.py snp), sides with GN over 2 kb or more: the GN call holds at the marker (its SNP,
or the nearest SNP on each side) and on consecutive SNPs spanning >= 2 kb; a crossover lies between the marker and the edge of our 100 kb
window or segment (user 2026-11-24). A GN-like tract shorter than 2 kb inside our block is a single site and stays a fix, of kind
"marker not diagnostic in this strain" (the SNP allele does not tell the parent there); a fix where GATK reads our call at the SNPs is a
"GN genotype error"; kind per row: those two, "not checked at the SNPs" (no SNP call), or mixed (user 2026-11-24). A marker where both DBA/2J
assemblies carry the mm10 base (asm=, asm_diff.py markers on impg projections) is "marker not genotypable" whatever GATK reads: it is no
B/D SNP, so its GN call says nothing (user 2026-11-25). Column assemblies: the assembly category of the markers of each row; the doubtful
markers carry theirs too.
Fixes, in this order, each on runs not already fixed:
  1. runs where the DNA and the expression agree against GN, sure by six rules: at most 1 cis-eQTL gene with GN (and then >= 10 with
     the DNA); the DNA side voted by >= 2 datasets and by >= 4 times as many datasets as the GN side; no k-mer method calling the GN
     genotype; BC-BXD not siding with GN; no H at the ends;
  2. the runs named in reviewed= (reviewed with the user): expression-confirmed runs; DNA-only runs where GATK reads our call at the SNPs
     of every marker, fixed with the GN markers inside that GATK tract where GN, the consensus and the SNPs read as in the run (user 2026-11-26);
  2c. the markers named in markers= (reviewed with the user marker by marker): each in a DNA-only run left open, where the consensus
     calls the run's DNA genotype at the marker; for markers where GATK does not read our call (a single site under 2 kb: marker not
     diagnostic in this strain), or a run fixed only in part (user 2026-12-01);
  3. DNA-only runs of 0.5 Mb or more, first to last marker (Rob Williams, call 2026-11-12);
  4. GN markers wrong in >= 3 strains that contradict both GN neighbours in every disagreeing strain: one fix per strain and marker;
  5. GN blocks under 0.5 Mb inside our block: DNA-only runs whose GN flanks both carry our call, where GATK at the SNPs does not side
     with GN over 2 kb (SNP check: our DNA, marker not diagnostic, or no SNP call) (Rob Williams, call 2026-11-12: smooth blocks under
     0.5 Mb; user 2026-11-25);
  6. GN breakpoints off: DNA-only runs whose GN flanks differ, where GATK reads our call at the SNPs of the run (user 2026-11-25).
Doubtful: the other GN markers wrong in >= 3 strains, counted on the cells still unfixed (GN agrees with its neighbours: a short tract
in our DNA only; or mixed).
Votes and segments are read as gn_small_errors.py does (cis votes, -logP >= 10, >= 1 sd, not GN1051, between the agreeing flanks).
"""
import bisect, collections, csv, glob, gzip, os, sys

TRUTH, RUNS, VOTES, DATE, OUTF, OUTD = sys.argv[1:7]
OPT = dict(a.split("=", 1) for a in sys.argv[7:])
REVD = {tuple(x.split(":")[:3]): (x.split(":")[3] if x.count(":") == 3 else None) for x in OPT.get("reviewed", "").split(",") if x}   # strain:chr:start[:date reviewed]
REV = set(REVD)
MK = [x.split(":") for x in OPT.get("markers", "").split(",") if x]   # strain:marker:date reviewed
if any(len(x) != 3 for x in MK):
    sys.exit(f"FATAL: markers= takes strain:marker:date, got {MK}")
SNP = {(r["strain"], r["chr"], r["pos"]): (r["call"], r["tract_start"] or 0, r["tract_end"] or 0) for r in csv.DictReader(gzip.open(OPT["snp"], "rt"), delimiter="\t")}
print(f"SNP calls at GN markers: {len(SNP)} cells", file=sys.stderr)
ASM = {r["marker"]: r["category"].split(":")[0] for r in csv.DictReader(gzip.open(OPT["asm"], "rt"), delimiter="\t")}
rows = [l.rstrip("\n").split("\t") for l in gzip.open(TRUTH, "rt") if l[0] not in "#@"]
H, body = rows[0], rows[1:]
if any("genotype fixes" in l for l in gzip.open(TRUTH, "rt") if l.startswith("#")):
    sys.exit(f"FATAL: {TRUTH} already carries genotype fixes; give the copy without them")
idx = {r[1]: i for i, r in enumerate(body)}
print(f"truth: markers {len(body)}, strains {len(H) - 4}", file=sys.stderr)
if set(ASM) != set(idx):
    sys.exit(f"FATAL: {OPT['asm']}: {len(set(idx) - set(ASM))} GN markers without an assembly category, {len(set(ASM) - set(idx))} unknown")
print("GN markers by assembly category: " + "; ".join(f"{k} {n}" for k, n in collections.Counter(ASM.values()).most_common()), file=sys.stderr)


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


DROP = []


def gn_right(q, m):
    b = body[idx[m]]
    x, g = SNP.get((q, b[0], str(int(round(float(b[3]) * 1e6))))), b[H.index(q)]
    return x is not None and x[0] == g and int(x[2]) - int(x[1]) >= 2000


R56 = "2026-11-25"   # the day the user approved rules 5 and 6; rules 1-4 carry <date>


def add(r, basis, loci=None, dsd="", dsg="", day=DATE):
    L = [m for m in (loci or r["loci"].split(",")) if not (gn_right(r["strain"], m) and not DROP.append((r["strain"], m, basis)))]
    if not L:
        return
    p = [int(round(float(body[idx[m]][3]) * 1e6)) for m in L]
    fixes.append([r["strain"], r["chr"], str(p[0]), str(p[-1]), str(len(L)), body[idx[L[0]]][H.index(r["strain"])], r["dna"],
                  r["genes_dna"], r["genes_gn"], str(dsd), str(dsg), day, basis, ",".join(L)])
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
        add(r, "reviewed with the user", day=REVD[key(r)] or DATE)
left = [r for r in R if not any((r["strain"], m) in done for m in r["loci"].split(","))]
print(f"expression-confirmed fixes: {len(fixes)}; runs left {len(left)} of {len(R)}", file=sys.stderr)


def tract(r):   # the run's markers and the GN markers inside the GATK SNP tract of its markers where GN, the consensus and the SNPs read as in the run
    q, c, j = r["strain"], r["chr"], H.index(r["strain"])
    T = [SNP.get((q, c, str(int(round(float(body[idx[m]][3]) * 1e6))))) for m in r["loci"].split(",")]
    if any(x is None or x[0] != r["dna"] for x in T):
        sys.exit(f"FATAL: reviewed DNA-only run {key(r)}: GATK does not read {r['dna']} at every marker: {T}")
    lo, hi = min(int(x[1]) for x in T), max(int(x[2]) for x in T)
    L = [b[1] for p, b in GM[c] if lo <= p <= hi and b[j] == r["gn"] and at(CO, q, c, p) == r["dna"] and (SNP.get((q, c, str(p))) or ("",))[0] == r["dna"]]
    if not set(r["loci"].split(",")) <= set(L):
        sys.exit(f"FATAL: reviewed DNA-only run {key(r)}: run markers outside its GATK tract {lo}-{hi}")
    print(f"reviewed DNA-only run {key(r)}: GATK tract {lo}-{hi}, run markers {len(r['loci'].split(','))}, fixed markers {len(L)}", file=sys.stderr)
    return L


for r in (r for r in left if r["verdict"] == "DNA only" and key(r) in REV):   # 2b. reviewed short tracts in our DNA (user 2026-11-26)
    add(r, "reviewed with the user", loci=tract(r), day=REVD[key(r)] or "2026-11-26")
missing = REV - {key(r) for r in R if r["verdict"] in ("GN error, expression agrees", "DNA only")}
if missing:
    sys.exit(f"FATAL: reviewed runs not found among the expression-confirmed or DNA-only runs: {sorted(missing)}")
left = [r for r in left if not any((r["strain"], m) in done for m in r["loci"].split(","))]
for q, m, day in MK:   # 2c. reviewed markers (user 2026-12-01)
    rr = [r for r in left if r["strain"] == q and r["verdict"] == "DNA only" and m in r["loci"].split(",")]
    if len(rr) != 1:
        sys.exit(f"FATAL: reviewed marker {q}:{m}: in {len(rr)} open DNA-only runs, not 1")
    p = int(round(float(body[idx[m]][3]) * 1e6))
    if at(CO, q, rr[0]["chr"], p) != rr[0]["dna"]:
        sys.exit(f"FATAL: reviewed marker {q}:{m}: the consensus does not call {rr[0]['dna']} there")
    n0 = len(fixes)
    add(rr[0], "reviewed with the user, marker by marker", loci=[m], day=day)
    if len(fixes) == n0:
        sys.exit(f"FATAL: reviewed marker {q}:{m}: dropped, GATK sides with GN over 2 kb")
    print(f"reviewed marker {q}:{m} ({rr[0]['chr']}:{p}): {fixes[-1][5]} -> {fixes[-1][6]}", file=sys.stderr)
left = [r for r in left if not any((r["strain"], m) in done for m in r["loci"].split(","))]
print(f"after the reviewed runs and markers: fixes {len(fixes)}; runs left {len(left)} of {len(R)}", file=sys.stderr)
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
    prev = next((G[k] for k in range(i - 1, -1, -1) if G[k][0] == c), None)   # None: the marker ends its chromosome
    nxt = next((G[k] for k in range(i + 1, len(G)) if G[k][0] == c), None)
    sg = -1 if prev is None or nxt is None else sum(prev[H.index(s)] == nxt[H.index(s)] != G[i][H.index(s)] for s in v)
    if sg == len(v):
        nA += 1
        for s, r in sorted(v.items()):
            if (s, m) not in done:
                add(r, "GN marker error: contradicts both GN neighbours in every disagreeing strain", loci=[m])
# 5 and 6: DNA-only runs < 0.5 Mb left, by their GN flanks (GN islands, then GN breakpoints off)
n5 = n6 = 0
for r in left:
    if r["verdict"] != "DNA only" or int(r["end"]) - int(r["start"]) >= 500000 or not (r["prev_agree"] and r["next_agree"]) \
            or any((r["strain"], m) in done for m in r["loci"].split(",")):
        continue
    j = H.index(r["strain"])
    fl = [next(x for pp, x in GM[r["chr"]] if pp == int(r[k]))[j] for k in ("prev_agree", "next_agree")]
    if fl[0] == fl[1] == r["dna"] and r["snp_verdict"] in ("our DNA at the SNPs", "marker not diagnostic", "no SNP call"):
        add(r, "GN block under 0.5 Mb inside our block, GATK not siding with GN (Rob Williams, call 2026-11-12: smooth blocks under 0.5 Mb)", day=R56); n5 += 1
    elif fl[0] != fl[1] and r["snp_verdict"] == "our DNA at the SNPs":
        add(r, "GN breakpoint off: GATK reads our call at the SNPs of the run", day=R56); n6 += 1
print(f"GN blocks under 0.5 Mb smoothed: {n5} runs; GN breakpoints moved: {n6} runs", file=sys.stderr)
for m, v in sorted(W.items(), key=lambda t: idx[t[0]]):   # doubtful: >= 3 strains still unfixed at the marker
    v = {s: r for s, r in v.items() if (s, m) not in done}
    if len(v) < 3:
        continue
    i, c = idx[m], body[idx[m]][0]
    prev = next((G[k] for k in range(i - 1, -1, -1) if G[k][0] == c), None)   # None: the marker ends its chromosome
    nxt = next((G[k] for k in range(i + 1, len(G)) if G[k][0] == c), None)
    sg = -1 if prev is None or nxt is None else sum(prev[H.index(s)] == nxt[H.index(s)] != G[i][H.index(s)] for s in v)
    doubt.append([m, c, str(int(round(float(body[i][3]) * 1e6))), ",".join(sorted(v)), str(len(v)),
                  "our DNA only: a short tract at a marker where GN agrees with both neighbours" if sg == 0 else "marker at a chromosome end" if sg < 0 else "mixed: GN contradicts its neighbours in some strains only", ASM[m]])
for x in fixes:   # kind, before loci
    L = x[13].split(",")
    k = collections.Counter("not genotypable" if ASM[m] == "not a B/D SNP" else "error" if c == x[6] else "not diagnostic" if c == x[5] else "not checked"
                            for m, c in ((m, SNP.get((x[0], body[idx[m]][0], str(int(round(float(body[idx[m]][3]) * 1e6)))), ("U",))[0]) for m in L))
    x.insert(13, {"error": "GN genotype error", "not diagnostic": "marker not diagnostic in this strain", "not checked": "not checked at the SNPs",
                  "not genotypable": "marker not genotypable: no C57BL/6J vs DBA/2J difference at the GN position (position likely off, asked GN)"}[next(iter(k))]
             if len(k) == 1 else "mixed: " + ", ".join(f"{v} {n}" for n, v in sorted(k.items())))
    x.insert(14, "; ".join(f"{a} {n}" for a, n in sorted(collections.Counter(ASM[m] for m in L).items())))
fixes.sort(key=lambda x: (x[0], x[1], int(x[2])))
if any(x[5] not in "BD" or x[6] not in "BD" or x[5] == x[6] for x in fixes):
    sys.exit("FATAL: a fix does not change B to D or D to B")
with open(OUTF, "w") as o:
    o.write("strain\tchr\tstart\tend\tmarkers\tfrom\tto\tgenes_dna\tgenes_gn\tdatasets_dna\tdatasets_gn\tapproved\tbasis\tkind\tassemblies\tloci\n")
    o.writelines("\t".join(x) + "\n" for x in fixes)
doubt.sort(key=lambda d: (d[1].zfill(2), int(d[2])))
with open(OUTD, "w") as o:
    o.write("marker\tchr\tpos\tstrains\tn_strains\treason\tassemblies\n")
    o.writelines("\t".join(d) + "\n" for d in doubt)
for q, m, b in DROP:
    print(f"  no fix, GN right at the SNPs: {q} {m} (chr{body[idx[m]][0]} {body[idx[m]][3]} Mb), was {b}", file=sys.stderr)
print("kinds: " + "; ".join(f"{k} {v}" for k, v in collections.Counter(x[13] for x in fixes).most_common()), file=sys.stderr)
C = collections.Counter(x[12] for x in fixes)
print(f"fixes {len(fixes)} rows, {sum(int(x[4]) for x in fixes)} markers: " + "; ".join(f"{k} {v}" for k, v in C.items()), file=sys.stderr)
print(f"GN markers wrong in >= 3 strains: marker errors {nA}, doubtful {len(doubt)}", file=sys.stderr)
print("fix markers by assembly category: " + "; ".join(f"{k} {n}" for k, n in collections.Counter(ASM[m] for x in fixes for m in x[15].split(",")).most_common())
      + "; doubtful markers: " + "; ".join(f"{k} {n}" for k, n in collections.Counter(d[6] for d in doubt).most_common()), file=sys.stderr)
