"""Our consensus genotypes at the GeneNetwork markers, in the GeneNetwork genotype file format (@ lines, then Chr Locus cM Mb and one column per strain).
Per marker (chr1-19 and X, GN positions in mm10 Mb) and strain: the consensus call of the segment holding the marker bp, B, D or H; U where the consensus
makes no call. Where the founders are nearly identical (fewer than LOW founder SNPs in the marker's 1 Mb bin, annotation fsnp) the consensus makes no
call, so those cells are U too (user 2026-11-30: there we assign neither B nor D); the side table lists those markers.
Column names as on the page: the strain name before the first "_", BXD24-Cep290 for the congenic.
Usage: gn_geno.py <GN geno.txt> <consensus_dir/prefix> <mm10.annot.json> <LOW> <out.geno> <out_founder_identical.tsv> [truth=<GN copy .txt[.gz]>]
Checks: every GN marker row written once; every strain's column full; with truth=, the B/D cells where we and the GN copy disagree (H and U not compared)
equal EXPECT_DISAGREE (env), the page's methods table count.
"""
import bisect, collections, glob, gzip, json, os, re, sys, time

GENO, PRE, ANN, LOW, OUT, FI = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), sys.argv[5], sys.argv[6]
TRUTH = dict(a.split("=", 1) for a in sys.argv[7:]).get("truth")
log = lambda m: print(f"{time.strftime('%F %T')} {m}", file=sys.stderr, flush=True)
op = lambda p: gzip.open(p, "rt") if p.endswith(".gz") else open(p)
log(f"inputs {GENO} {PRE} {ANN}; founder SNPs per Mb under {LOW} = founder-identical")
CH = [str(c) for c in range(1, 20)] + ["X"]
rows = [l.rstrip("\n").split("\t") for l in op(GENO) if not l.startswith(("#", "@"))]
M = [r[:4] for r in rows[1:] if r[0] in CH]
log(f"GN markers chr1-19, X: {len(M)}")
S = {}
for f in sorted(glob.glob(f"{PRE}.*.seg.tsv")):
    s = re.match(rf"{re.escape(os.path.basename(PRE))}\.(.+)\.seg\.tsv$", os.path.basename(f)).group(1)
    d = collections.defaultdict(list)
    for l in list(open(f))[1:]:
        _, c, a, b, v = l.rstrip("\n").split("\t")
        d[c[3:]].append((int(a), int(b), v))
    S["BXD24-Cep290" if "Cep290" in s else s.split("_")[0]] = {c: (sorted(L), [x[0] for x in sorted(L)]) for c, L in d.items()}
if len(S) != len(glob.glob(f"{PRE}.*.seg.tsv")):
    sys.exit("FATAL: two consensus files map to one column name")
ST = sorted(S, key=lambda s: (int(re.match(r"BXD(\d+)", s).group(1)), s))
FS = json.load(open(ANN))["fsnp"]


def call(s, c, p):
    L, st = S[s].get(c, ([], []))
    k = bisect.bisect_right(st, p) - 1
    return L[k][2] if k >= 0 and L[k][1] >= p else "U"


G, fi, C = [], [], collections.Counter()
for chrom, loc, cm, mb in M:
    p = int(round(float(mb) * 1e6)); n = FS["chr" + chrom][p // 1_000_000] if p // 1_000_000 < len(FS["chr" + chrom]) else 0
    row = [call(s, chrom, p) for s in ST]
    C.update(row)
    G.append([chrom, loc, cm, mb] + row)
    if n < LOW:
        fi.append((chrom, loc, mb, n, row.count("U")))
if len(G) != len(M) or any(len(r) != 4 + len(ST) for r in G):
    sys.exit("FATAL: rows or columns missing")
with open(OUT, "w") as o:
    o.write(f"# Consensus genotypes of {len(ST)} BXD strains at the {len(M)} GeneNetwork markers (chr1-19, X; mm10 Mb as in the GeneNetwork file), bxd-typer.\n")
    o.write("# B C57BL/6J, D DBA/2J, H heterozygous, U no call: no evidence, between a B and a D call, or a region where the two founders are nearly identical (no B or D to assign).\n")
    o.write(f"# Markers in founder-identical 1 Mb bins (fewer than {LOW} GATK founder SNPs): {len(fi)}, listed in {os.path.basename(FI)}.\n")
    o.write("@name:BXD\n@type:riset\n@mat:B\n@pat:D\n@het:H\n@unk:U\n")
    o.write("Chr\tLocus\tcM\tMb\t" + "\t".join(ST) + "\n")
    o.writelines("\t".join(r) + "\n" for r in G)
with open(FI, "w") as o:
    o.write("chr\tlocus\tmb\tfounder_snps_in_1mb_bin\tstrains_U\n")
    o.writelines("\t".join(map(str, x)) + "\n" for x in fi)
log(f"strains {len(ST)}; cells {dict(C)}; founder-identical markers {len(fi)} (U cells there {sum(x[4] for x in fi)})")
if TRUTH:
    T = [l.rstrip("\n").split("\t") for l in op(TRUTH) if not l.startswith(("#", "@"))]
    H = T[0]; tj = {s: H.index(s) for s in ST if s in H}
    tr = {r[1]: r for r in T[1:]}
    dis = sum(1 for r in G for k, s in enumerate(ST) if s in tj and r[4 + k] in "BD" and tr[r[1]][tj[s]] in ("B", "D") and tr[r[1]][tj[s]] != r[4 + k])
    exp = int(os.environ["EXPECT_DISAGREE"])
    log(f"strains with a GN column {len(tj)}; B/D cells disagreeing with the GN copy {dis} (expected {exp})")
    if dis != exp:
        sys.exit(f"FATAL: {dis} disagreeing cells, the page says {exp}")
log(f"wrote {OUT}, {FI}")
