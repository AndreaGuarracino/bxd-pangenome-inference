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
the position used: the corrected one, else the GN one. chrY and chrM markers are kept as GN gives them (no GATK founder SNP table there).
Usage: gn_marker_positions.py <GN geno.txt[.gz]> <eva.tsv> <snp_dir (sites.chrN.tsv.gz)> <W bp> <array_dir (*_uwisc_v4.csv)> <out.tsv>
Checks: every GN marker one row; the EVA contig of each chromosome by the GN chromosome of its markers (the majority), and markers whose EVA
contig names another chromosome are counted; counts per status logged.
"""
import bisect, collections, csv, gzip, sys, time

GENO, EVA, SD, W, AD, OUT = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), sys.argv[5], sys.argv[6]
log = lambda m: print(f"{time.strftime('%F %T')} {m}", file=sys.stderr, flush=True)
op = lambda p: gzip.open(p, "rt") if p.endswith(".gz") else open(p)
R = [l.rstrip("\n").split("\t") for l in op(GENO) if l[0] not in "#@"][1:]
log(f"GN markers {len(R)}")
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
        n[st] += 1
        if st.startswith("corrected"):
            off[q - p] += 1
        o.write(f"{m}\t{c}\t{p}\t{ev}\t{(arr[1] + ':' + str(arr[0])) if arr else ''}\t{nb - p}\t{st}\t{q}\n")
log(f"markers {sum(v for k, v in n.items() if k != 'EVA placement on another chromosome')}; " + "; ".join(f"{k} {v}" for k, v in sorted(n.items())))
log(f"corrections, offset (new minus GN) most common: {off.most_common(10)}")
if sum(v for k, v in n.items() if k != "EVA placement on another chromosome") != len(R):
    sys.exit("FATAL: markers do not add up")
