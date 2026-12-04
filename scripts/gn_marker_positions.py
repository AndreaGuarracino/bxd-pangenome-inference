"""The mm10 position of every GeneNetwork marker, checked: the GN file gives mm10 positions converted from mm9 in 2017 ("some coordinates are
approximate"), and 1503 markers sit on a base where C57BL/6J and DBA/2J do not differ (fixed/gn_markers_asm.tsv.gz), mostly 1 bp or a few bp off
a founder SNP (user 2026-12-02: check every marker and use correct positions everywhere).
Per marker, in this order:
  confirmed        the GN position is a GATK founder SNP (C57BL/6J 0/0, DBA/2J 1/1);
  corrected_eva    an rs marker whose EVA GRCm38 position (same chromosome) is a GATK founder SNP, the GN position is not;
  corrected_array  the GN position is not a founder SNP, and the nearest MUGA/MegaMUGA/GigaMUGA array marker within <W> bp (Broman's
                   probe-aligned mm10 positions, kbroman/MUGAarrays UWisc *_uwisc_v4.csv) sits on a founder SNP: that position;
  uncertain        none of the above: the GN position is no founder SNP, and neither EVA nor the arrays place the marker on one (a nearest
                   founder SNP is not used: on the rs markers it matched EVA in 38 of 48);
a correction is kept only if GN's genotypes of the marker disagree with the GATK calls (<gatk dir/prefix> segments, which do not use GN
positions) at the new position no more often than at the GN position, when GATK calls there (Rob Williams 2026-12-02: a position must fit the genetic map; rs4161352_UT:
EVA 1 Mb away, 0 disagreements at the GN position, 1 at EVA's), else uncertain (status corrected_rejected);
the position used: the corrected one, else the GN one. chrY and chrM markers are kept as GN gives them (no GATK founder SNP table there).
Then the GN genotype file with these positions (user 2026-12-02: write the position found, the GN one kept apart): the Mb of each corrected
marker set to the position found, every other field unchanged, rows re-sorted by position within a chromosome; one '#' line records it. And the
assembly category table: the moved markers sit on a GATK founder SNP, so 'B/D SNP' with the source.
Usage: gn_marker_positions.py <GN geno.txt[.gz]> <eva.tsv> <snp_dir (sites.chrN.tsv.gz)> <W bp> <array_dir (*_uwisc_v4.csv)> <gatk dir/prefix> <out.tsv>
       <gn_markers_asm.tsv.gz> <out_geno.txt> <out_asm.tsv>
Checks: every corrected marker found once in the genotype file and in the category table; every GN marker one row; the EVA contig of each chromosome by the GN chromosome of its markers (the majority), and markers whose EVA
contig names another chromosome are counted; counts per status logged.
"""
import bisect, collections, csv, glob, gzip, os, re, sys, time

GENO, EVA, SD, W, AD, GP, OUT, ASM, OGENO, OASM = sys.argv[1:11]; W = int(W)
log = lambda m: print(f"{time.strftime('%F %T')} {m}", file=sys.stderr, flush=True)
op = lambda p: gzip.open(p, "rt") if p.endswith(".gz") else open(p)
HR = [l.rstrip("\n").split("\t") for l in op(GENO) if l[0] not in "#@"]; HD, R = HR[0], HR[1:]
GS = {}   # GN column -> chrom -> sorted GATK segments
for fn in glob.glob(f"{GP}.*.seg.tsv"):
    d = collections.defaultdict(list)
    for l in list(open(fn))[1:]:
        _, c, a, b, v = l.rstrip("\n").split("\t"); d[c[3:]].append((int(a), int(b), v))
    GS[(lambda x: "BXD24_Cep290" if "Cep290" in x else re.sub(r"^BXD0*", "BXD", x.split("_")[0]))(os.path.basename(fn)[len(os.path.basename(GP)) + 1:-len(".seg.tsv")])] = {c: sorted(v) for c, v in d.items()}
GJ = [(j, GS[s]) for j, s in enumerate(HD) if s in GS and s != "BXD194"]   # the GN BXD194 column holds BXD87


def gdis(r, c, p):   # GN genotypes of the row against the GATK calls at c:p: B/D cells that differ, B/D cells
    k = t = 0
    for j, S in GJ:
        L = S.get(c, []); i = bisect.bisect_right(L, (p, 10 ** 12, "Z")) - 1
        if i >= 0 and L[i][1] >= p and L[i][2] in ("B", "D") and r[j] in ("B", "D"):
            k += L[i][2] != r[j]; t += 1
    return k, t


log(f"GN markers {len(R)}; GN columns with GATK calls {len(GJ)}")
E = {}
for l in list(open(EVA))[1:]:
    rs, m, c, s = l.rstrip("\n").split("\t")
    E[m] = list(zip(c.split(","), s.split(","))) if not c.startswith(("none", "error")) else c
cc = collections.defaultdict(collections.Counter)
for r in R:
    v = E.get(r[1])
    if isinstance(v, list):
        for c, _ in v:
            cc[c][r[0]] += 1
C2 = {c: x.most_common(1)[0][0] for c, x in cc.items()}
log("EVA contig -> GN chromosome: " + ", ".join(f"{c} {g} ({cc[c][g]} of {sum(cc[c].values())})" for c, g in sorted(C2.items(), key=lambda kv: kv[1])))
AR = collections.defaultdict(list)
for f in ("gm_uwisc_v4.csv", "mm_uwisc_v4.csv", "muga_uwisc_v4.csv"):
    for r in csv.DictReader(open(f"{AD}/{f}")):
        if r["bp_mm10"] not in ("", "NA"):
            AR[r["chr"]].append((int(r["bp_mm10"]), r["marker"]))
for c in AR:
    AR[c].sort()
log(f"array markers with an mm10 position: {sum(len(v) for v in AR.values())}")
SNP = {}
for c in [str(i) for i in range(1, 20)] + ["X"]:
    SNP[c] = sorted(int(l.split("\t", 2)[1]) for l in gzip.open(f"{SD}/sites.chr{c}.tsv.gz", "rt") if not l.startswith("#"))
n = collections.Counter(); off = collections.Counter()
with open(OUT, "w") as o:
    o.write("marker\tchr\tgn_pos\teva\tarray_marker\tnearest_founder_snp_offset\tstatus\tpos\n")
    for r in R:
        c, m, p = r[0], r[1], int(round(float(r[3]) * 1e6))
        v = E.get(m); ev = ""
        if isinstance(v, list):
            same = [int(s) for k, s in v if C2.get(k) == c]
            if len(same) < len(v):
                n["EVA placement on another chromosome"] += 1
            ev = ",".join(map(str, same)) or "other chromosome"
        elif isinstance(v, str):
            ev = v
        if c not in SNP:
            o.write(f"{m}\t{c}\t{p}\t{ev}\t\t\tkept (no founder SNP table)\t{p}\n"); n["kept (no founder SNP table)"] += 1
            continue
        L = SNP[c]; i = bisect.bisect_left(L, p)
        near = [L[j] for j in range(max(0, i - 50), min(len(L), i + 50)) if abs(L[j] - p) <= W]
        nb = min((L[j] for j in (i - 1, i) if 0 <= j < len(L)), key=lambda q: abs(q - p))
        es = [int(x) for x in ev.split(",")] if ev and ev[0].isdigit() else []
        A = AR.get(c, []); k = bisect.bisect_left(A, (p, ""))
        arr = min((A[j] for j in range(max(0, k - 2), min(len(A), k + 2))), key=lambda x: abs(x[0] - p), default=None)
        arr = arr if arr and abs(arr[0] - p) <= W else None
        isnp = lambda q: bisect.bisect_left(L, q) < len(L) and L[bisect.bisect_left(L, q)] == q
        if p in near:
            st, q = "confirmed", p
        elif len(es) == 1 and isnp(es[0]):
            st, q = "corrected_eva", es[0]
        elif arr and isnp(arr[0]):
            st, q = "corrected_array", arr[0]
        else:
            st, q = "uncertain", p
        (k0, t0), (k1, t1) = (gdis(r, c, p), gdis(r, c, q)) if st.startswith("corrected") else ((0, 0), (0, 0))
        if t0 and k1 * t0 > k0 * max(t1, 1):
            log(f"{m}: {st} {c}:{p} -> {q} rejected, GN vs GATK disagreements {k0} of {t0} at the GN position, {k1} of {t1} at the new one")
            st, q = "corrected_rejected", p
        n[st] += 1
        if st.startswith("corrected") and st != "corrected_rejected":
            off[q - p] += 1
        o.write(f"{m}\t{c}\t{p}\t{ev}\t{(arr[1] + ':' + str(arr[0])) if arr else ''}\t{nb - p}\t{st}\t{q}\n")
log(f"markers {sum(v for k, v in n.items() if k != 'EVA placement on another chromosome')}; " + "; ".join(f"{k} {v}" for k, v in sorted(n.items())))
log(f"corrections, offset (new minus GN) most common: {off.most_common(10)}")
if sum(v for k, v in n.items() if k != "EVA placement on another chromosome") != len(R):
    sys.exit("FATAL: markers do not add up")

# the genotype file and the category table with the corrected positions
C = {r["marker"]: r for r in csv.DictReader(open(OUT), delimiter="\t") if r["status"] in ("corrected_eva", "corrected_array")}
lines = op(GENO).read().split("\n")
if lines[-1] == "":
    lines.pop()
head = [l for l in lines if l.startswith(("#", "@"))]; body = [l for l in lines if not l.startswith(("#", "@"))]
H, R = body[0], [l.split("\t") for l in body[1:]]
seen = 0; moved = []
for r in R:
    c = C.get(r[1])
    if c:
        if r[0] != c["chr"] or int(round(float(r[3]) * 1e6)) != int(c["gn_pos"]):
            sys.exit(f"FATAL: {r[1]} at {r[0]}:{r[3]} in the GN file, {c['chr']}:{c['gn_pos']} in {OUT}")
        r[3] = f"{int(c['pos']) / 1e6:.6f}"; seen += 1; moved.append(r[1])
if seen != len(C):
    sys.exit(f"FATAL: corrected markers found {seen}, in {OUT} {len(C)}")
order = {c: k for k, c in enumerate(dict.fromkeys(r[0] for r in R))}
S = sorted(R, key=lambda r: (order[r[0]], float(r[3])))
reordered = sum(1 for a, b in zip(R, S) if a is not b)
with open(OGENO, "w") as o:
    o.write("\n".join(head + [f"# positions-20261202: {seen} marker positions set to the position found (EVA or MUGA-family array probe on a GATK C57BL/6J vs DBA/2J SNP; scripts/gn_marker_positions.py), the GN position in fixed/gn_marker_positions.tsv", H] + ["\t".join(r) for r in S]) + "\n")
n = 0
with gzip.open(ASM, "rt") as f, open(OASM, "w") as o:
    for l in f:
        x = l.rstrip("\n").split("\t")
        if x[0] in C:
            c = C[x[0]]; x[2] = c["pos"]
            x[3] = f"B/D SNP: position found by {'EVA' if c['status'] == 'corrected_eva' else 'array probe ' + c['array_marker'].split(':')[0]}, a GATK founder SNP"
            n += 1
        o.write("\t".join(x) + "\n")
if n != seen:
    sys.exit(f"FATAL: {n} moved markers in {ASM}, {seen} moved")
log(f"markers {len(R)}; positions set {seen}; rows whose order changed {reordered}; assembly categories set {n}; wrote {OGENO}, {OASM}")
