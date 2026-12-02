"""Matrix 1 against GATK and GeneNetwork: at every founder SNP row, the matrix call of each strain against the GATK genotype of the same strain
at that SNP (0/0 B, 1/1 D, 0/1 H; ./. not compared); at every GN marker row, the matrix call against the corrected GN copy (B/D cells).
Per chromosome and row kind (snp rows at GN markers, other snp rows), counts of each pair; U and missing are counted apart.
Usage: matrix_check.py <matrix_dir> <snp_dir (sites.chrN.tsv.gz)> <extra_dir (sites of chrY with genotypes: sites.chrY.tsv.gz)> <GN copy .txt.gz> <out.tsv> [chroms=chr1,...]
Checks: every matrix strain matches one GATK sample (by the strain name) and one GN column (short name), except strains GN lacks.
"""
import collections, glob, gzip, os, re, sys, time

MD, SD, YD, GN, OUT = sys.argv[1:6]
OPT = dict(a.split("=", 1) for a in sys.argv[6:])
log = lambda m: print(f"{time.strftime('%F %T')} {m}", file=sys.stderr, flush=True)
CH = OPT.get("chroms", ",".join([f"chr{i}" for i in range(1, 20)] + ["chrX", "chrY"])).split(",")
G = {"0/0": "B", "1/1": "D", "0/1": "H"}


def key(n):   # as gatk_bp.py
    n = re.sub(r"_phased_possorted_bam$", "", n)
    if n.startswith("4512-JFI-0457_"): return "BXD128a"
    n = re.sub(r"^4512-JFI-\d+_", "", n)
    if "Tlr4" in n or n.startswith(("C57BL", "DBA")): return None
    if "Cep290" in n: return "BXD24_Cep290"
    return re.sub(r"^BXD0*", "BXD", n.split("_")[0])


ckey = lambda n: "BXD128a" if n.startswith("BXD128a") else key(n)
rows = [l.rstrip("\n").split("\t") for l in gzip.open(GN, "rt") if l[0] not in "#@"]
gh = rows[0]; gnc = {(r[0], int(round(float(r[3]) * 1e6))): r for r in rows[1:]}
T = collections.Counter()
for c in CH:
    mf = glob.glob(f"{MD}/*.mm10.{c}.tsv.gz")
    if len(mf) != 1:
        sys.exit(f"FATAL: {len(mf)} matrix files for {c}")
    fm = gzip.open(mf[0], "rt"); mh = next(fm).rstrip("\n").split("\t"); st = mh[6:]
    sp = f"{SD}/sites.{c}.tsv.gz" if c != "chrY" else f"{YD}/sites.chrY.tsv.gz"
    fs = gzip.open(sp, "rt"); sh = next(fs).rstrip("\n").split("\t")
    col = {}
    for j, x in enumerate(sh[2:], 2):
        k = key(x)
        if k is not None and k not in col: col[k] = j
    gj = [col.get(ckey(s)) for s in st]
    if any(j is None for j in gj):
        sys.exit(f"FATAL: strains without a GATK sample: {[s for s, j in zip(st, gj) if j is None]}")
    gnj = [gh.index(s) if s in gh else (gh.index(s.split("_")[0]) if s.split("_")[0] in gh else None) for s in [("BXD24-Cep290" if "Cep290" in s else s) for s in st]]
    snp = {}
    for l in fs:
        f = l.rstrip("\n").split("\t"); snp[int(f[1])] = f
    for l in fm:
        f = l.rstrip("\n").split("\t"); p = int(f[1]); v = f[6:]
        g = snp.get(p)
        if g is not None and "snp" in f[3]:
            kind = "GATK at snp rows that are GN markers" if "gn_marker" in f[3] else "GATK at the other snp rows"
            for a, j in zip(v, gj):
                b = G.get(g[j])
                T[(c, kind, "GATK no call" if b is None else "matrix U" if a == "U" else "agree" if a == b else f"matrix {a}, GATK {b}")] += 1
        r = gnc.get((c[3:], p)) if "gn_marker" in f[3] else None
        if r is not None:
            for a, j in zip(v, gnj):
                if j is None: continue
                b = r[j]
                if a in "BD" and b in ("B", "D"): T[(c, "GN copy at GN markers", "agree" if a == b else f"matrix {a}, GN {b}")] += 1
                else: T[(c, "GN copy at GN markers", "not B/D in both")] += 1
    s = {k: sum(v for (cc, kk, _), v in T.items() if cc == c and kk == k) for k in {k for (cc, k, _) in T if cc == c}}
    log(f"{c}: " + "; ".join(f"{k} {sum(v for (cc, kk, x), v in T.items() if cc == c and kk == k and x == 'agree')}/{sum(v for (cc, kk, x), v in T.items() if cc == c and kk == k and x in ('agree',) or (cc == c and kk == k and x.startswith('matrix ') and x != 'matrix U'))}" for k in sorted(s)))
with open(OUT, "w") as o:
    o.write("chr\tcomparison\tresult\tcells\n")
    o.writelines(f"{c}\t{k}\t{x}\t{n}\n" for (c, k, x), n in sorted(T.items()))
A = collections.Counter()
for (c, k, x), n in T.items(): A[(k, x)] += n
for k in sorted({k for k, _ in A}):
    ag = A[(k, "agree")]; dis = sum(n for (kk, x), n in A.items() if kk == k and x.startswith("matrix ") and x != "matrix U")
    log(f"all: {k}: B/D/H compared {ag + dis}, agree {ag} ({ag / max(ag + dis, 1):.5f}); matrix U {A[(k, 'matrix U')]}; GATK no call {A[(k, 'GATK no call')]}")
