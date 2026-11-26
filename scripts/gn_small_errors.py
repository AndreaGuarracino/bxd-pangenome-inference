"""GeneNetwork genotype errors smaller than a sample: markers and short tracts where GN contradicts the DNA.

DNA call at a GN marker = GATK and consensus agree (B or D); GATK H = residual heterozygosity, not an error. Where the GATK 100 kb window has
no call, the GATK SNPs at the marker (snp=) stand in when they read the consensus call on a tract >= 2 kb (user 2026-11-26).
Runs: consecutive disagreeing markers of one strain, broken by an agreeing marker (GATK or consensus = GN, neither against), a GATK H or a GN H;
markers where the two DNA calls differ or are both missing are skipped.
Each run gets MC/PGGB mm10 at its markers, the nearest gene, and between the flanking agreeing markers (1 Mb if none) the cis-eQTL genes
(votes near peak, -logP >= 10, >= 1 sd, not GN1051; only genes where consensus = the run's DNA call and the nearest GN marker = its GN call;
one call per gene = majority of its datasets, ties dropped) and the confident loci.
Verdict by genes: < 2 genes DNA only; >= 80% with the DNA GN error; >= 80% with GN sequenced animal differs; else conflict.
DNA-only group, the first that holds: every marker of the run wrong in >= 3 strains; some are; BC-BXD (bcbxd= label, other animals)
agrees with the DNA or with GN at more of the run's markers; one marker between two agreeing markers, no H end, by GN at the two flanks:
both the DNA call (GN double crossover), both the GN call (short tract in our DNA), different (breakpoint one marker off); no second evidence.
SNP check (snp=, gatk_seg.py snp, user 2026-11-24): per marker, GATK read SNP by SNP at the marker: gn = GN's call on a tract >= 2 kb
(a crossover inside our 100 kb window or segment: GN right), single = GN's call on a tract < 2 kb inside our block (the marker allele
does not tell the parent in this strain), ours = our DNA call, none = no SNP call; snp_verdict sums the run. A run with no SNP call whose markers are
all no B/D SNP (asm=, asm_diff.py markers: both DBA/2J assemblies carry the mm10 base), where GN changes parent between the two agreeing
flank markers (a crossover in GN and in our DNA) and the GATK SNPs on each side of every marker disagree, is "marker not genotypable": the
crossover lies between those SNPs, the marker cannot place it, kept as GN says (user 2026-11-25). Inside a block (GN flanks alike) one
discordant SNP beside the marker is no crossover, so the label does not apply.
Usage: gn_small_errors.py <truth.txt[.gz]> <loci.tsv.gz> <votes.tsv.gz> <refGene.txt.gz> <out.tsv> snp=<gn_markers_snp.tsv.gz> asm=<gn_markers_asm.tsv.gz> <label=dir/prefix:method>...   (first two labels: GATK, consensus)
Checks: consensus vs GN disagreements equal the page count (given as EXPECT_CONSENSUS env); no overlapping segments; runs add up to the disagreeing markers.
"""
import bisect, collections, csv, glob, gzip, os, re, sys

TRUTH, LOCI, VOTES, GENES, OUT = sys.argv[1:6]
ARMS = [(a.split("=", 1)[0], *a.split("=", 1)[1].rsplit(":", 1)) for a in sys.argv[6:] if not a.startswith(("snp=", "asm="))]
SNPF = next(a[4:] for a in sys.argv[6:] if a.startswith("snp="))
ASMF = next(a[4:] for a in sys.argv[6:] if a.startswith("asm="))
op = lambda p: gzip.open(p, "rt") if p.endswith(".gz") else open(p)
CH = [str(c) for c in range(1, 20)] + ["X"]
rows = [l.rstrip("\n").split("\t") for l in op(TRUTH) if not l.startswith(("#", "@"))]
H, rows = rows[0], [r for r in rows[1:] if r[0] in CH]
print(f"GN markers chr1-19,X {len(rows)}, strains {len(H) - 4}", file=sys.stderr)


def seg_load(p, m):   # strain -> chr -> (starts, segments)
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
        for c in d:
            d[c].sort()
            if any(y[0] <= x[1] for x, y in zip(d[c], d[c][1:])):
                sys.exit(f"FATAL: {f} {c}: overlapping segments")
        S[q.split("_")[0]] = {c: ([s[0] for s in L], L) for c, L in d.items()}
    if not S:
        sys.exit(f"FATAL: no segments {p}:{m}")
    return S


def at(S, c, p):
    st, L = S.get(c, ((), ()))
    k = bisect.bisect_right(st, p) - 1
    return L[k][2] if k >= 0 and L[k][1] >= p else "U"


SEG = {lab: seg_load(p, m) for lab, p, m in ARMS}
GK, FL = ARMS[0][0], ARMS[1][0]
LOC = collections.defaultdict(list)
for r in csv.DictReader(op(LOCI), delimiter="\t"):
    if r["confident"] == "1" and r["call"] in "BD":
        g = collections.Counter(e.split(":")[1].split("@")[0] for e in r["evidence"].split(","))
        LOC[(r["strain"], r["chr"])].append((float(r["start_mb"]) * 1e6, float(r["end_mb"]) * 1e6, r["call"], int(r["datasets"]), g.most_common(1)[0][0]))
VG = collections.defaultdict(list)   # (strain, chr) -> votes at the confirm cut
with gzip.open(VOTES, "rt") as f:
    next(f)
    for l in f:
        q, c, p, ds, gname, probe, call, sdm, lp, sep, nr, _pos = l.rstrip("\n").split("\t")
        if nr == "1" and ds != "GN1051" and float(lp) >= 10 and float(sep) >= 1:
            VG[(q, c)].append((int(p), gname, call))
print(f"votes at -logP >= 10, >= 1 sd: {sum(map(len, VG.values()))}", file=sys.stderr)
GEN = collections.defaultdict(list)
for l in op(GENES):
    x = l.split("\t")
    c = x[2].replace("chr", "")
    if c in CH and x[1].startswith("NM_"):
        GEN[c].append(((int(x[4]) + int(x[5])) // 2, x[12]))
for c in GEN:
    GEN[c].sort()


def gene(c, p):
    L = GEN[c]
    k = bisect.bisect_left(L, (p, ""))
    return min((L[j] for j in (k - 1, k) if 0 <= j < len(L)), key=lambda t: abs(t[0] - p))[1]


SNP = {}
with gzip.open(SNPF, "rt") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        SNP[(r["strain"], r["chr"], int(r["pos"]))] = (r["call"], int(r["tract_end"] or 0) - int(r["tract_start"] or 0), r["left"], r["right"])
print(f"SNP calls at GN markers {len(SNP)}", file=sys.stderr)
NOBD = {r["marker"] for r in csv.DictReader(gzip.open(ASMF, "rt"), delimiter="\t") if r["category"].startswith("not a B/D SNP")}
print(f"GN markers that are no B/D SNP in the assemblies: {len(NOBD)}", file=sys.stderr)


def snp(s, c, p, g, dna):
    x, sz, *_ = SNP.get((s, c, p), ("U", 0))
    return "gn" if x == g and sz >= 2000 else "single" if x == g else "ours" if x == dna else "none"


strains = [s for s in H[4:] if s in SEG[GK] and s in SEG[FL]]
print(f"strains in GN, {GK} and {FL}: {len(strains)}", file=sys.stderr)
MK = collections.defaultdict(list)
for i, r in enumerate(rows):
    MK[r[0]].append((int(round(float(r[3]) * 1e6)), r[1], i))
for c in MK:
    MK[c].sort()
runs, tot, fl_dis, cnt, nsnp = [], 0, 0, collections.Counter(), 0
for s in strains:
    j = H.index(s)
    for c in CH:
        cur, prev_ok, prev_st = [], None, None
        M = [(p, n, rows[i][j]) for p, n, i in MK[c] if rows[i][j] in ("B", "D", "H")]   # a GN H ends a run too
        for k, (p, n, g) in enumerate(M + [(None, None, None)]):
            if p is not None:
                gk, f = at(SEG[GK][s], c, p), at(SEG[FL][s], c, p)
                x, sz = SNP.get((s, c, p), ("U", 0))[:2]
                if gk == "U" and f in ("B", "D") and x == f and sz >= 2000:   # no GATK window: the GATK SNPs read the consensus call over >= 2 kb
                    gk, nsnp = f, nsnp + 1
                fl_dis += g != "H" and f in "BD" and f != g
                dn = {x for x in (gk, f) if x in ("B", "D")}   # DNA calls present at the marker
                st = "gnh" if g == "H" else "het" if gk == "H" else "dis" if gk == f and gk in ("B", "D") and gk != g else "agree" if dn == {g} else "none"
                cnt[st] += 1
                if st == "dis":
                    cur.append((p, n, g, gk))
                    tot += 1
                    continue
                if st == "none":
                    continue
            if cur:
                runs.append((s, c, cur, prev_ok, p if st in ("agree", "het", "gnh") else None, st if p is not None else "end", prev_st))
                cur = []
            if p is not None:
                prev_ok, prev_st = p, st
EXP = int(os.environ.get("EXPECT_CONSENSUS", "-1"))
print(f"markers: {dict(cnt)}; {FL} vs GN disagreeing {fl_dis} (expected {EXP}); GATK window none, GATK SNPs read the consensus (>= 2 kb): {nsnp}", file=sys.stderr)
if EXP >= 0 and fl_dis != EXP:
    sys.exit(f"FATAL: {FL} vs GN {fl_dis} != {EXP}")
if sum(len(r[2]) for r in runs) != tot:
    sys.exit("FATAL: runs do not add up")
def gn_at(s, c, p):   # GN call of the nearest marker
    L = GM[(s, c)]
    k = bisect.bisect_left(L, (p, ""))
    return min((L[j] for j in (k - 1, k) if 0 <= j < len(L)), key=lambda t: abs(t[0] - p))[1] if L else "U"


GM = {(s, c): [(p, rows[i][H.index(s)]) for p, n, i in MK[c] if rows[i][H.index(s)] in ("B", "D")] for s in strains for c in CH}
out = []
for s, c, cur, lo, hi, brk, brk0 in runs:
    a, b = cur[0][0], cur[-1][0]
    other = {lab: sum(at(SEG[lab][s], c, p) == dna for p, _, _, dna in cur) if s in SEG[lab] else None for lab, _, _ in ARMS[2:]}
    lo_, hi_ = lo or a - 1e6, hi or b + 1e6
    near = [L for L in LOC.get((s, c), []) if L[0] < hi_ and L[1] > lo_]
    dna, gn = cur[0][3], "".join(sorted({x[2] for x in cur}))
    ed = [L for L in near if L[2] == dna]
    eg = [L for L in near if L[2] != dna]
    gv = collections.defaultdict(collections.Counter)
    for p, gname, call in VG.get((s, c), []):
        if lo_ < p < hi_ and at(SEG[FL][s], c, p) == dna and gn_at(s, c, p) == gn:   # only genes where GN and the DNA differ
            gv[(gname, p)][call] += 1
    gc = [max(k, key=k.get) for k in gv.values() if len(set(k.values())) > 1 or len(k) == 1]   # majority per gene, ties dropped
    gd, gg = sum(x == dna for x in gc), sum(x != dna for x in gc)
    v = "DNA only" if gd + gg < 2 else "GN error, expression agrees" if gd >= 4 * gg else "sequenced animal differs" if gg >= 4 * gd else "conflict"
    n = len(cur)
    out.append(dict(strain=s, chr=c, start=a, end=b, markers=n, size="1" if n == 1 else "2-5" if n <= 5 else "6-20" if n <= 20 else ">20",
                    gn=gn, dna=dna, verdict=v, genes_dna=gd, genes_gn=gg, expr_dna=len(ed), expr_gn=len(eg),
                    expr_genes=",".join(sorted({L[4] for L in near})), gene=gene(c, (a + b) // 2),
                    prev_agree=lo or "", next_agree=hi or "", ends=", ".join(f"{side} {dict(het='GATK H', gnh='GN H')[x]}" for side, x in (("left", brk0), ("right", brk)) if x in ("het", "gnh")),
                    **{f"agree_{k}": "" if v_ is None else f"{v_}/{n}" for k, v_ in other.items()}, loci=",".join(x[1] for x in cur)))
    sv = [snp(s, c, p, g, d) for p, _, g, d in cur]
    called = {x for x in sv if x != "none"}
    out[-1].update(snp=",".join(sv), snp_verdict="no SNP call" if not called else {"gn": "GN right at the SNPs: our breakpoint, not a GN error", "single": "marker not diagnostic",
                   "ours": "our DNA at the SNPs"}[called.pop()] if len(called) == 1 else "mixed at the SNPs")
    if set(sv) == {"none"} and lo and hi and gn_at(s, c, lo) != gn_at(s, c, hi) and all(n in NOBD and SNP.get((s, c, p), ("U", 0, "", ""))[2:] in (("B", "D"), ("D", "B")) for p, n, _, _ in cur):
        out[-1]["snp_verdict"] = "marker not genotypable: crossover between the GATK SNPs around it, kept as GN says"
MW = collections.defaultdict(set)   # GN marker -> strains with a run on it
for o in out:
    for m in o["loci"].split(","):
        MW[m].add(o["strain"])
for o, (s, c, cur, lo, hi, brk, brk0) in zip(out, runs):
    w = [len(MW[m]) >= 3 for m in o["loci"].split(",")]
    bc = [(at(SEG["bcbxd"][s], c, p), g) for p, _, g, _ in cur] if "bcbxd" in SEG and s in SEG["bcbxd"] else []
    bd, bg = sum(b == o["dna"] for b, _ in bc), sum(b == g for b, g in bc)
    fl = gn_at(s, c, lo) + gn_at(s, c, hi) if lo and hi else ""   # GN at the two agreeing flank markers
    o["dna_group"] = "" if o["verdict"] != "DNA only" else "marker wrong in 3+ strains" if all(w) else "partly on such markers" if any(w) else \
        "BC-BXD agrees with our DNA" if bd > bg else "BC-BXD agrees with GN" if bg > bd else \
        (("one marker, GN double crossover" if fl == o["dna"] * 2 else "one marker, short tract in our DNA" if fl == o["gn"] * 2 else "one marker, breakpoint one marker off")
         if len(cur) == 1 and lo and hi and not o["ends"] else "no second evidence")
G = collections.Counter(o["dna_group"] for o in out if o["verdict"] == "DNA only")
if sum(G.values()) != sum(o["verdict"] == "DNA only" for o in out):
    sys.exit("FATAL: DNA-only groups do not add up")
print("DNA-only groups: " + ", ".join(f"{k} {v}" for k, v in G.most_common()), file=sys.stderr)
print("SNP verdicts (runs): " + ", ".join(f"{k} {v}" for k, v in collections.Counter(o["snp_verdict"] for o in out).most_common()), file=sys.stderr)
with open(OUT, "w") as o:
    w = csv.DictWriter(o, fieldnames=list(out[0]), delimiter="\t", lineterminator="\n")
    w.writeheader(); w.writerows(out)
C = collections.Counter((r["size"], r["verdict"]) for r in out)
print(f"runs {len(out)}, disagreeing markers {tot}", file=sys.stderr)
for z in ("1", "2-5", "6-20", ">20"):
    print(z, {v: C[(z, v)] for v in ("GN error, expression agrees", "sequenced animal differs", "conflict", "DNA only")}, file=sys.stderr)
