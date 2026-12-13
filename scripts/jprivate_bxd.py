#!/usr/bin/env python3
"""DBA_BASE markers (mm10 has the C57BL/6J base, GRCm39 the DBA/2J base) in every BXD strain.
Reads every strain's GATK genotype at the markers and compares it with the parent the strain inherited there (B, D, H) from a calls directory (<method>.<strain>.seg.tsv).
GATK allele 0 = new base (mm10, C57BL/6J-private), 1 = old base (DBA/2J, GRCm39). Inherited B with the old base = a C57BL/6J chromosome without the mutation.
Usage: jprivate_bxd.py <gt_ad.tsv: CHROM POS sample:GT:AD...> <sites.tsv: chrom pos id> <seg dir> <epochs.txt> <gn_markers_grcm39.tsv.gz> <out.tsv>
Output: marker chrom mm10_pos grcm39_pos strain epoch inherited (B D H .) base (new old both .) reads_new reads_old.
Checks: known answer of the block lookup; both C57BL/6J samples 0/0 and both DBA/2J samples 1/1 at every site; every site, strain and GRCm39 position found.
"""
import sys, glob, os, re, bisect, collections, time, gzip
log = lambda m: print(f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {m}", file=sys.stderr, flush=True)
def key(n):  # VCF sample or seg file name -> strain key (as scripts/gatk_bp.py)
    n = re.sub(r"_phased_possorted_bam$", "", n)
    if n.startswith("4512-JFI-0457_"): return "BXD128a"
    n = re.sub(r"^4512-JFI-\d+_", "", n)
    if "Tlr4" in n or n.startswith(("C57BL", "DBA")): return None
    if "Cep290" in n: return "BXD24_Cep290"
    return re.sub(r"^BXD0*", "BXD", n.split("_")[0])
def call(seg, c, p):  # block call at c:p, "." outside blocks
    L = seg.get(c, []); i = bisect.bisect_right([a for a, b, v in L], p) - 1
    return L[i][2] if i >= 0 and L[i][0] <= p <= L[i][1] else "."
if call({"chr1": [(10, 20, "B"), (30, 40, "D")]}, "chr1", 35) != "D" or call({"chr1": [(10, 20, "B")]}, "chr1", 25) != ".": sys.exit("FATAL: block lookup known answer")
GT, SITES, SEGD, EP, TAB, OUT = sys.argv[1:7]; log(f"inputs: {GT} {SITES} {SEGD} {EP} {TAB}")
P39 = {x[0]: x[5] for x in (l.rstrip("\n").split("\t") for l in gzip.open(TAB, "rt"))}
BASE = {"0/0": "new", "1/1": "old", "0/1": "both"}
SEG, NAME = {}, {}
for f in sorted(glob.glob(f"{SEGD}/*.seg.tsv")):
    n = re.match(r"[^.]+\.(.+)\.seg\.tsv$", os.path.basename(f)).group(1); k = "BXD128a" if n.startswith("BXD128a") else key(n)
    if k in SEG: sys.exit(f"FATAL: two seg files for {k}")
    d = collections.defaultdict(list)
    for l in list(open(f))[1:]:
        m, c, a, b, v = l.rstrip("\n").split("\t"); d[c].append((int(a), int(b), v))
    SEG[k] = {c: sorted(L) for c, L in d.items()}; NAME[k] = n
EPO = dict(l.rstrip("\n").split("\t") for l in list(open(EP))[1:])
ID = {(c, int(p)): i for c, p, i in (l.rstrip("\n").split("\t") for l in open(SITES))}
log(f"strains with segments {len(SEG)}, sites {len(ID)}")
rows, seen, used = [], set(), set()
with open(GT) as fh:
    S = next(fh).rstrip("\n").split("\t")[2:]
    for l in fh:
        x = l.rstrip("\n").split("\t"); c, p = x[0], int(x[1]); seen.add((c, p)); g = dict(zip(S, x[2:]))
        for s, v in g.items():
            if "C57BL_6J_" in s and "Tlr4" not in s and not v.startswith("0/0"): sys.exit(f"FATAL: {ID[(c, p)]} {s} {v}, expected 0/0")
            if "DBA_2J_" in s and not v.startswith("1/1"): sys.exit(f"FATAL: {ID[(c, p)]} {s} {v}, expected 1/1")
        for s, v in g.items():
            k = key(s)
            if k is None or k not in SEG: continue
            used.add(k); gt, ad = v.split(":")[:2]; ad = ad.split(",") if re.fullmatch(r"\d+,\d+", ad) else [".", "."]
            if P39.get(ID[(c, p)], ".") == ".": sys.exit(f"FATAL: no GRCm39 position for {ID[(c, p)]}")
            rows.append([ID[(c, p)], c, p, P39[ID[(c, p)]], NAME[k], EPO.get(NAME[k], "."), call(SEG[k], c, p), BASE.get(gt, "."), ad[0], ad[1]])
if seen != set(ID): sys.exit(f"FATAL: sites missing from the GATK table: {sorted(set(ID) - seen)}")
if used != set(SEG): sys.exit(f"FATAL: strains without GATK genotypes: {sorted(set(SEG) - used)}")
log(f"strains without epoch: {sorted({r[4] for r in rows if r[5] == '.'})}")
with open(OUT, "w") as o:
    o.write("marker\tchrom\tmm10_pos\tgrcm39_pos\tstrain\tepoch\tinherited\tbase\treads_new\treads_old\n")
    for r in rows: o.write("\t".join(map(str, r)) + "\n")
log(f"rows {len(rows)}; inherited x base: {dict(sorted(collections.Counter((r[6], r[7]) for r in rows).items()))}")
log("done")
