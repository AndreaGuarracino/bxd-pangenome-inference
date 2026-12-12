"""Matrix 2: graph 3 seen on mm10 (user 2026-12-02: 1 subset of 2 subset of 3). Rows: the bubbles of vg deconstruct of graph 3 on mm10 where the B allele
(the corrected parent path C57BL_6J of consensus_paths.py parents=1, or mm10 where it has none) and the D allele (DBA_2J) differ; plus the GeneNetwork markers, at their checked position
(gn_marker_positions.py): a marker on such a bubble labels it (gn_marker, cM), a marker elsewhere gets its own row with the consensus call
there (kind gn_marker_no_bubble: the founders do not differ at that base, the value is the call of the block).
Value per strain: from its paths at the bubble, both copies B -> B, D -> D, one B one D -> H, a missing copy (the path breaks there: no
consensus call) -> U; chrX in males, chrY and chrM have one copy. An allele that is neither the B nor the D one is counted and written U.
Usage: matrix_graph.py <graph3.vcf.gz> <GN geno.txt[.gz]> <gn_marker_positions.tsv|-> <consensus_dir/prefix> <chry.tsv> <out_dir> [chroms=...]
  '-' for the positions: the GN positions as given (a test before the check).
With sites=<founder_sites.tsv.gz> (founder_fix.py): at every GATK founder SNP that segregates, the parent paths must carry its bases (C57BL_6J the
C57BL/6J base, DBA_2J the DBA/2J base: the graph reflects GATK); a site whose DBA2J base founder_fix.py read and that the parents carry
wrongly is FATAL; sites in an indel bubble, without a DBA_2J path or without a bubble are counted.
With truth=<final GN file with every sequenced strain, final-20261204>: at every GN marker row, every cell of every strain equals it (B, D, H, U), else FATAL (user 2026-12-02: the
matrix contains GN).
The GN marker rows of matrix 2 are the final GN file itself (user 2026-12-04: no separate matrix 1); with truth= they are checked against it.
Checks: B/D swapped against the calls 10 kb or more inside a block in at most 1 cell in 100,000 (more: FATAL); every GN marker of the chromosomes written in one row; every value equal to the consensus call at the row position, counted per
chromosome (a difference is logged: it can only come from a path cut at an anchor next to a block edge); rows sorted.
"""
import bisect, collections, csv, glob, gzip, os, re, subprocess, sys, time

VCF, GENO, POSF, PRE, CHRY, OUT = sys.argv[1:7]
OPT = dict(a.split("=", 1) for a in sys.argv[7:])
log = lambda m: print(f"{time.strftime('%F %T')} {m}", file=sys.stderr, flush=True)
op = lambda p: gzip.open(p, "rt") if p.endswith(".gz") else open(p)
os.makedirs(OUT, exist_ok=True)
TG = {}
if "truth" in OPT:   # corrected GN copy: marker -> {column: call}
    T = [l.rstrip("\n").split("\t") for l in op(OPT["truth"]) if l[0] not in "#@"]
    TG = {r[1]: dict(zip(T[0], r)) for r in T[1:]}
ONLY = set(OPT["chroms"].split(",")) if "chroms" in OPT else None
SEX = {r["strain"]: r["sex"] for r in csv.DictReader(open(CHRY), delimiter="\t")}
R = [l.rstrip("\n").split("\t") for l in op(GENO) if l[0] not in "#@"][1:]
if POSF != "-":
    P = {r["marker"]: int(r["pos"]) for r in csv.DictReader(open(POSF), delimiter="\t")}
else:
    P = {r[1]: int(round(float(r[3]) * 1e6)) for r in R}
GN = collections.defaultdict(list); CM = {r[1]: r[2] for r in R}
for r in R:
    GN["chr" + r[0]].append((P[r[1]], r[1], r[2]))
CONS = {}


def cons(s, c, p):
    if s not in CONS:
        d = collections.defaultdict(list)
        for l in list(open(f"{PRE}.{s}.seg.tsv"))[1:]:
            _, cc, a, b, v = l.rstrip("\n").split("\t")
            d[cc].append((int(a), int(b), v))
        CONS[s] = {k: (sorted(v), [x[0] for x in sorted(v)]) for k, v in d.items()}
    L, st = CONS[s].get(c, ([], []))
    k = bisect.bisect_right(st, p) - 1
    return L[k][2] if k >= 0 and L[k][1] >= p else "U"


def inside(s, c, p, d=10000):   # p lies d bp or more inside its call block
    L, st = CONS[s].get(c, ([], []))
    k = bisect.bisect_right(st, p) - 1
    return k >= 0 and L[k][0] + d <= p <= L[k][1] - d


def flush(c, rows, strains, n):
    if not rows or (ONLY and c not in ONLY):
        return
    hap1 = {s for s in strains if c in ("chrY", "chrM") or (c == "chrX" and SEX.get(s) == "male")}
    byp = {}
    for r in rows:
        if r[0] in byp:
            n["bubbles at a position already written (nested), dropped"] += 1
        byp.setdefault(r[0], r)
    for p, loc, cm in GN.get(c, []):
        if p in byp:
            byp[p] = byp[p][:4] + [((byp[p][4] + ",") if byp[p][4] else "") + loc, cm] + byp[p][6:]
        else:
            byp[p] = [p, p, "gn_marker_no_bubble", "", loc, cm] + [cons(s, c, p) for s in strains]
            n["gn rows without a bubble"] += 1
    fn = f"{OUT}/bxd{NB}.graph.{c}.tsv"
    diff = 0
    with open(fn, "w") as o:
        o.write("chr\tpos\tend\tkind\tlen_diff\tgn_marker\tcM\t" + "\t".join(strains) + "\n")
        for p in sorted(byp):
            r = byp[p]
            v = r[6:]
            if r[2] != "gn_marker_no_bubble":
                for s, x in zip(strains, v):
                    y = cons(s, c, p)
                    if x != y:
                        diff += 1
                        if {x, y} == {"B", "D"} and inside(s, c, p):
                            n["B/D swapped inside a block"] += 1
                        if n["logged differences"] < 20:
                            log(f"value differs from the consensus: {s} {c}:{p} matrix {x}, consensus {y}"); n["logged differences"] += 1
            o.write(f"{c}\t{r[0]}\t{r[1]}\t{r[2]}\t{r[3]}\t{r[4]}\t{r[5]}\t" + "\t".join(v) + "\n")
    subprocess.run(["bgzip", "-f", "-l", "9", fn], check=True)
    if TG:   # the GN marker rows against the corrected GN copy
        short = {x: ("BXD24_Cep290" if "Cep290" in x else x.split("_")[0]) for x in strains}   # the column names of the final GN file
        if [x for x in strains if short[x] not in T[0]]:
            sys.exit(f"FATAL: strains without a column in the final GN file: {[x for x in strains if short[x] not in T[0]]}")
        for p in byp:
            r = byp[p]
            for loc in (r[4].split(",") if r[4] else []):
                g = TG.get(loc, {})
                for x, a in zip(strains, r[6:]):
                    b = g.get(short[x])
                    if b is not None:
                        n["GN copy: cells agree" if a == b else "GN copy: cells differ"] += 1
                        if a != b and n["logged GN differences"] < 20:
                            log(f"differs from the GN copy: {x} {c}:{p} {loc} matrix {a}, GN {b}"); n["logged GN differences"] += 1
    for p in sorted(byp):
        for loc in (byp[p][4].split(",") if byp[p][4] else []):
            M1[loc] = [c, str(p), loc, CM[loc]] + byp[p][6:]
    n["rows"] += len(byp); n["cells differing from the consensus"] += diff
    log(f"{c}: rows {len(byp)}, cells differing from the consensus {diff}")


SITES, SST = {}, {}   # chrom -> (sorted positions, [(ref, alt, DBA2J read)]); (chrom, pos) -> status
if "sites" in OPT:
    T0 = collections.defaultdict(list)
    for l in gzip.open(OPT["sites"], "rt"):
        x = l.rstrip("\n").split("\t")
        if x[0] != "chr" and x[4] == "1" and (ONLY is None or x[0] in ONLY):
            T0[x[0]].append((int(x[1]), x[2], x[3], x[6] != "."))
    SITES = {c: ([y[0] for y in sorted(L)], [y[1:] for y in sorted(L)]) for c, L in T0.items()}
n = collections.Counter(); cur, rows, strains, M1 = None, [], None, {}
for l in op(VCF):
    if l.startswith("##"):
        continue
    if ONLY and l[0] != "#" and l[:l.index("\t")].split("#")[-1] not in ONLY:   # another chromosome: skipped without splitting the line
        continue
    f = l.rstrip("\n").split("\t")
    if f[0] == "#CHROM":
        H = f
        if "C57BL_6J" not in H or "DBA_2J" not in H:   # a parent without a path here (chrM in the 2026-12-05 graph: our DBA/2J chrM has no node shared with mm10): no B/D site to write
            gm = [r[1] for r in R if ONLY is not None and "chr" + r[0] in ONLY]
            if ONLY is None or gm:
                sys.exit(f"FATAL: parent paths in the VCF {[x for x in ('C57BL_6J', 'DBA_2J') if x in H]}, and GN markers here: {len(gm) if ONLY else 'all chromosomes'}")
            log(f"{sorted(ONLY)}: parent paths in the VCF {[x for x in ('C57BL_6J', 'DBA_2J') if x in H]}, no GN marker: no B/D site, no matrix 2 rows")
            sys.exit(0)
        ib, idd = H.index("C57BL_6J"), H.index("DBA_2J")
        CALLS = sorted(re.sub(r"^.*/" + re.escape(os.path.basename(PRE)) + r"\.|\.seg\.tsv$", "", x) for x in glob.glob(f"{PRE}.*.seg.tsv"))
        strains = [x for x in H[9:] if x in CALLS]   # the strains: samples with final calls; founders and parents define B and D, they are no column (user 2026-12-03)
        miss = sorted(set(CALLS) - set(strains))   # a female has no chrY path (consensus_paths.py): the only strains allowed to miss
        if [x for x in miss if not (ONLY == {"chrY"} and SEX.get(x) == "female")]:
            sys.exit(f"FATAL: strains with calls missing from the VCF: {miss}")
        if miss:
            log(f"females without a chrY path, no column here: {miss}")
        sj = [H.index(s) for s in strains]
        NB = len(strains)
        log(f"strains {len(strains)}; other samples (founders, parents): {[x for x in H[9:] if x not in CALLS]}")
        continue
    c = f[0].split("#")[-1]
    if c != cur:
        flush(cur, rows, strains, n); cur, rows = c, []
    if ONLY and c not in ONLY:
        continue
    gb, gd = f[ib].split(":")[0], f[idd].split(":")[0]
    if gb == ".":
        gb = "0"   # C57BL_6J has no allele: B is the mm10 allele
    if c in SITES:   # the GATK founder SNPs inside this bubble: the bases of the parents
        sp, sv = SITES[c]; p0, al = int(f[1]), [f[3]] + f[4].split(",")
        for i in range(bisect.bisect_left(sp, p0), bisect.bisect_right(sp, p0 + len(f[3]) - 1)):
            r, a, dr = sv[i]
            if gd == ".":
                st = "no DBA_2J path"
            elif len(al[int(gb)]) != len(f[3]) or len(al[int(gd)]) != len(f[3]):
                st = "in an indel bubble"
            else:
                st = "right" if (al[int(gb)][sp[i] - p0].upper(), al[int(gd)][sp[i] - p0].upper()) == (r, a) else "wrong"
            if SST.get((c, sp[i])) != "right":
                SST[(c, sp[i])] = st
            if st == "wrong" and dr and n["logged wrong parent sites"] < 20:
                n["logged wrong parent sites"] += 1
                log(f"parents wrong at {c}:{sp[i]}: bubble {f[1]} ref {len(f[3])} bp, C57BL_6J allele {gb}, DBA_2J allele {gd}, GATK B base and D base expected at offset {sp[i] - p0}")
    if gd == "." or gb == gd:
        n["bubbles where B and D do not differ or D has no allele"] += 1
        continue
    al = [f[3]] + f[4].split(",")
    ld = abs(len(al[int(gb)]) - len(al[int(gd)]))
    kind = "SV" if ld >= 50 else "indel" if ld else "SNV" if len(al[int(gb)]) == 1 else "MNV"
    v = []
    for s, j in zip(strains, sj):
        g = re.split(r"[|/]", f[j].split(":")[0])
        if (c in ("chrY", "chrM") or (c == "chrX" and SEX.get(s) == "male")) and len(g) == 2 and "." in g:
            g = [x for x in g if x != "."] or ["."]
        lab = ["B" if x == gb else "D" if x == gd else "." if x == "." else "?" for x in g]
        if "?" in lab:
            n["alleles neither B nor D (U)"] += 1; v.append("U")
        elif "." in lab:
            v.append("U")
        else:
            v.append(lab[0] if len(set(lab)) == 1 else "H")
    rows.append([int(f[1]), int(f[1]) + len(f[3]) - 1, kind, str(ld), "", ""] + v)
flush(cur, rows, strains, n)
log("; ".join(f"{k} {v}" for k, v in sorted(n.items())))
if SITES:
    sc = collections.Counter()
    for c, (sp, sv) in SITES.items():
        for p, (r, a, dr) in zip(sp, sv):
            sc[("DBA2J read" if dr else "DBA2J not read", SST.get((c, p), "no bubble"))] += 1
    log("GATK founder SNPs that segregate, parents in the graph: " + "; ".join(f"{k[0]}, {k[1]} {v}" for k, v in sorted(sc.items())))
    if sc[("DBA2J read", "wrong")]:
        sys.exit(f"FATAL: {sc[('DBA2J read', 'wrong')]} GATK founder SNPs where the parent paths carry the wrong base")
    nb = [f"{c}:{p}" for c, (sp, sv) in SITES.items() for p, (r, a, dr) in zip(sp, sv) if dr and (c, p) not in SST]
    if nb:   # D differs from B here (GATK, DBA2J base read) but no B/D record covers the site: the parents share the path or the VCF lost the bubble (2026-12-07: 113,556 sites, flat vg deconstruct)
        sys.exit(f"FATAL: {len(nb)} GATK founder SNPs with the DBA2J base read and no B/D record over them, first {nb[:20]}")
want = [r[1] for r in R if ONLY is None or "chr" + r[0] in ONLY]
if len(M1) != len(want):
    sys.exit(f"FATAL: matrix 2 has {len(M1)} GN marker rows, the GN file {len(want)} markers on these chromosomes")
log(f"GN marker rows: {len(want)} GN markers x {len(strains)} strains")
if n["B/D swapped inside a block"] > 0.00001 * n["rows"] * len(strains):
    sys.exit(f"FATAL: {n['B/D swapped inside a block']} cells with the other parent 10 kb or more inside a call block (check 2: strains follow their parent)")
if TG and n["GN copy: cells differ"]:
    sys.exit(f"FATAL: {n['GN copy: cells differ']} GN marker cells differ from the GN copy")
