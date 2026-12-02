"""Matrix 1: the consensus genotype of every strain at every GeneNetwork marker and at every mm10 site where the founders differ (GATK
founder SNPs and indels: biallelic, PASS, C57BL/6J 0/0 and DBA/2J 1/1), one file per chromosome.
Rows: one per mm10 position, sorted; kind gn_marker, snp, indel, or several joined by "," when they share the position (a GN marker that is a
founder SNP); gn_marker and cM from the GN file; end = the last mm10 bp of the indel (pos for the others). Value per strain: the consensus call
of the segment holding pos, B, D or H; U where the consensus makes no call (no evidence, between a B and a D call, founders nearly identical,
chrY of a female). Strain columns: the consensus file names.
Usage: matrix_mm10.py <GN geno.txt[.gz]> <consensus_dir/prefix> <snp_dir (sites.chrN.tsv.gz)> <extra_dir (snps.chrY.tsv.gz, indels.chrN.tsv.gz)> <out_dir> [geno=<gn_geno.py output>]
Checks: every GN marker of chr1-19 and X in exactly one row; rows sorted with unique positions; every row full; with geno=, every GN marker
cell equal to the gn_geno.py file (the same rule, written there with the short names).
"""
import bisect, collections, glob, gzip, os, re, subprocess, sys, time

GENO, PRE, SNPD, XD, OUT = sys.argv[1:6]
OPT = dict(a.split("=", 1) for a in sys.argv[6:])
log = lambda m: print(f"{time.strftime('%F %T')} {m}", file=sys.stderr, flush=True)
op = lambda p: gzip.open(p, "rt") if p.endswith(".gz") else open(p)
os.makedirs(OUT, exist_ok=True)
CH = [f"chr{c}" for c in range(1, 20)] + ["chrX", "chrY"]
log(f"inputs {GENO} {PRE} {SNPD} {XD} -> {OUT}")
S = {}
for f in sorted(glob.glob(f"{PRE}.*.seg.tsv")):
    s = re.match(rf"{re.escape(os.path.basename(PRE))}\.(.+)\.seg\.tsv$", os.path.basename(f)).group(1)
    d = collections.defaultdict(list)
    for l in list(open(f))[1:]:
        _, c, a, b, v = l.rstrip("\n").split("\t")
        d[c].append((int(a), int(b), v))
    S[s] = {c: (sorted(L), [x[0] for x in sorted(L)]) for c, L in d.items()}
ST = sorted(S, key=lambda s: (int(re.match(r"BXD(\d+)", s).group(1)), s))
log(f"strains {len(ST)}")
rows = [l.rstrip("\n").split("\t") for l in op(GENO) if not l.startswith(("#", "@"))]
GN = collections.defaultdict(list)
for r in rows[1:]:
    if "chr" + r[0] in CH:
        GN["chr" + r[0]].append((int(round(float(r[3]) * 1e6)), r[1], r[2]))
ngn = sum(len(v) for v in GN.values())
log(f"GN markers chr1-19, X: {ngn}")


def call(s, c, p):
    L, st = S[s].get(c, ([], []))
    k = bisect.bisect_right(st, p) - 1
    return L[k][2] if k >= 0 and L[k][1] >= p else "U"


tot = collections.Counter(); seen = 0; gcell = {}
for c in CH:
    R = collections.defaultdict(lambda: [None, set(), "", ""])   # pos -> [end, kinds, gn marker, cM]
    for p, loc, cm in GN.get(c, []):
        x = R[p]; x[1].add("gn_marker"); x[2] = (x[2] + "," + loc) if x[2] else loc; x[3] = cm
    sp = f"{SNPD}/sites.{c}.tsv.gz" if c != "chrY" else f"{XD}/snps.chrY.tsv.gz"
    n = collections.Counter()
    for l in op(sp):
        if l.startswith(("#", "CHROM")): continue
        p = int(l.split("\t", 2)[1]); R[p][1].add("snp"); n["snp"] += 1
    for l in op(f"{XD}/indels.{c}.tsv.gz"):
        _, p, e = l.rstrip("\n").split("\t"); x = R[int(p)]; x[1].add("indel"); x[0] = max(int(e), x[0] or 0); n["indel"] += 1
    P = sorted(R)
    fn = f"{OUT}/bxd{len(ST)}.mm10.{c}.tsv"
    cc = collections.Counter()
    with open(fn, "w") as o:
        o.write("chr\tpos\tend\tkind\tgn_marker\tcM\t" + "\t".join(ST) + "\n")
        for p in P:
            e, k, loc, cm = R[p]
            v = [call(s, c, p) for s in ST]; cc.update(v)
            o.write(f"{c}\t{p}\t{e or p}\t{','.join(sorted(k))}\t{loc}\t{cm}\t" + "\t".join(v) + "\n")
            if loc:
                seen += len(loc.split(","))
                for m in loc.split(","): gcell[m] = v
    subprocess.run(["bgzip", "-f", "-l", "9", fn], check=True)
    tot.update(cc)
    log(f"{c}: rows {len(P)} (GN markers {len(GN.get(c, []))}, founder SNP rows {n['snp']}, founder indel rows {n['indel']}); cells {dict(cc)}")
if seen != ngn:
    sys.exit(f"FATAL: GN markers written {seen}, in the GN file {ngn}")
log(f"all: cells {dict(tot)}; GN markers {seen}")
if "geno" in OPT:   # the same cells as gn_geno.py at the GN markers
    G = [l.rstrip("\n").split("\t") for l in op(OPT["geno"]) if not l.startswith(("#", "@"))]
    short = {s: ("BXD24-Cep290" if "Cep290" in s else s.split("_")[0]) for s in ST}
    j = {h: i for i, h in enumerate(G[0])}
    bad = sum(1 for r in G[1:] for s in ST if r[j[short[s]]] != gcell[r[1]][ST.index(s)])
    log(f"check against {OPT['geno']}: {len(G) - 1} markers x {len(ST)} strains, cells differing {bad}")
    if bad:
        sys.exit(f"FATAL: {bad} cells differ from {OPT['geno']}")
