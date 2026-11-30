"""mm10 annotation for the genome maps: centromeres, merged segmental duplications, complex loci from refGene gene families,
and gene density: protein-coding genes (refGene NM_, one per name and chromosome, at its midpoint) per 1 Mb bin;
founder SNPs per 1 Mb bin: the GATK sites where C57BL/6J and DBA/2J differ (gatk_seg.py sites tables), so a bin with few marks where the founders are nearly identical.

Usage: genome_annot.py <gap.txt.gz> <genomicSuperDups.txt.gz> <refGene.txt.gz> <gc1mb.tsv> <gatk_sites_dir> <out.json>   (UCSC mm10 tables; gc from gc_bins.py)
Loci: span from the first to the last refGene transcript of the family on its chromosome.
Checks: one centromere per chromosome (chr1-19, X); founder SNP bins add up to the sites; merged segdups do not overlap; every locus family found.
"""
import collections, gzip, json, re, sys

GAP, SD, RG, GC, SITES, OUT = sys.argv[1:7]
CH = [f"chr{c}" for c in list(range(1, 20)) + ["X"]]
LOCI = {"MHC (H2)": ("chr17", r"^H2-"), "NK complex (Klr)": ("chr6", r"^Klr[abcdehik]"), "rDNA (Rn45s, the one copy in mm10)": ("chr17", r"^Rn45s$")}
cen = {}
for l in gzip.open(GAP, "rt"):
    x = l.split("\t")
    if x[7] == "centromere" and x[1] in CH:
        if x[1] in cen:
            sys.exit(f"FATAL: two centromeres on {x[1]}")
        cen[x[1]] = [int(x[2]), int(x[3])]
if set(cen) != set(CH):
    sys.exit(f"FATAL: centromeres missing on {sorted(set(CH) - set(cen))}")
iv = collections.defaultdict(list)
for l in gzip.open(SD, "rt"):
    x = l.split("\t")
    if x[1] in CH:
        iv[x[1]].append((int(x[2]), int(x[3])))
sd = {}
for c, L in iv.items():
    L.sort(); m = [list(L[0])]
    for a, b in L[1:]:
        if a <= m[-1][1]:
            m[-1][1] = max(m[-1][1], b)
        else:
            m.append([a, b])
    if any(y[0] <= x[1] for x, y in zip(m, m[1:])):
        sys.exit(f"FATAL: {c}: merged segdups overlap")
    sd[c] = m
loci, gmid = {}, {}
for l in gzip.open(RG, "rt"):
    x = l.split("\t")
    if x[2] in CH and x[1].startswith("NM_"):
        gmid.setdefault((x[2], x[12]), (int(x[4]) + int(x[5])) // 2)
    for k, (c, rx) in LOCI.items():
        if x[2] == c and re.match(rx, x[12]):
            a, b = loci.get(k, [c, 10**12, 0])[1:]
            loci[k] = [c, min(a, int(x[4])), max(b, int(x[5]))]
if set(LOCI) - set(loci):
    sys.exit(f"FATAL: loci not found {sorted(set(LOCI) - set(loci))}")
dens = collections.defaultdict(lambda: collections.Counter())
for (c, g), m in gmid.items():
    dens[c][m // 1_000_000] += 1
dens = {c: [dens[c][k] for k in range(max(dens[c]) + 1)] for c in CH}
if sum(map(sum, dens.values())) != len(gmid):
    sys.exit("FATAL: gene density does not add up")
gc = collections.defaultdict(dict)
for l in list(open(GC))[1:]:
    c, k, n, f = l.rstrip("\n").split("\t")
    gc[c][int(k)] = float(f) if f else None
if set(gc) != set(CH):
    sys.exit(f"FATAL: GC missing on {sorted(set(CH) - set(gc))}")
gc = {c: [gc[c].get(k) for k in range(max(gc[c]) + 1)] for c in CH}
fs, nfs = {}, 0
for c in CH:
    b = collections.Counter(int(l.split("\t", 2)[1]) // 1_000_000 for l in gzip.open(f"{SITES}/sites.{c}.tsv.gz", "rt") if not l.startswith("#"))
    fs[c] = [b.get(k, 0) for k in range(max(len(gc[c]), max(b) + 1))]; nfs += sum(b.values())
if sum(sum(v) for v in fs.values()) != nfs:
    sys.exit("FATAL: founder SNP bins do not add up")
print(f"founder SNPs {nfs}; 1 Mb bins under 50: {sum(x < 50 for v in fs.values() for x in v)} of {sum(len(v) for v in fs.values())}", file=sys.stderr)
json.dump(dict(centromere=cen, segdup=sd, loci=loci, density=dens, gc=gc, fsnp=fs), open(OUT, "w"), separators=(",", ":"))
G = [v for L in gc.values() for v in L if v is not None]
print(f"GC per Mb {min(G)}-{max(G)} over {len(G)} bins; protein-coding genes {len(gmid)}, max per Mb {max(max(v) for v in dens.values())}; centromeres {len(cen)}; segdups merged {sum(map(len, sd.values()))} intervals, {sum(b - a for v in sd.values() for a, b in v)} bp; loci {loci}", file=sys.stderr)
