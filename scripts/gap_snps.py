#!/usr/bin/env python3
"""Real B/D SNPs to replace a hand-placed GN gap marker (N_GAP: rsm10000000883 chr2 "176 Mb", rsm10000010398 chr14 "3 Mb").
For every GATK founder SNP (C57BL/6J 0/0, DBA/2J 1/1) between the two real GN markers around the gap: BXD genotype counts, agreement with the strain's
calls/consensus block, and, for the strains where GN has H at the gap marker, the SNP genotype (a real marker gives B or D there).
Usage: gap_snps.py <sites dir: sites.<chrom>.tsv.gz> <seg dir> <GN genotype file .txt.gz> <gap marker> <left marker> <right marker> <out.tsv>
  (left marker "." = start of the chromosome)
Checks: known answer of the block lookup; GN markers found; at least one SNP in the interval.
"""
import sys, gzip, glob, re, os, bisect, collections, time
log = lambda m: print(f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {m}", file=sys.stderr, flush=True)
SD, SEGD, GNF, GAP, LEFT, RIGHT, OUT = sys.argv[1:8]
def key(n):  # VCF sample or seg file name -> strain key (as scripts/gatk_bp.py, GN column names)
    n = re.sub(r"_phased_possorted_bam$", "", n)
    if n.startswith("4512-JFI-0457_"): return "BXD128a"
    n = re.sub(r"^4512-JFI-\d+_", "", n)
    if "Tlr4" in n or n.startswith(("C57BL", "DBA")): return None
    if "Cep290" in n: return "BXD24_Cep290"
    return re.sub(r"^BXD0*", "BXD", n.split("_")[0])
def call(seg, c, p):
    L = seg.get(c, []); i = bisect.bisect_right([a for a, b, v in L], p) - 1
    return L[i][2] if i >= 0 and L[i][0] <= p <= L[i][1] else "."
if call({"chr1": [(10, 20, "B"), (30, 40, "D")]}, "chr1", 35) != "D" or key("4512-JFI-0382_BXD048a_RwwJ_phased_possorted_bam") != "BXD48a": sys.exit("FATAL: known answers")
log(f"inputs {SD} {SEGD} {GNF}; gap {GAP} between {LEFT} and {RIGHT}")
GN, H = {}, None
for l in gzip.open(GNF, "rt"):
    if l.startswith(("#", "@")): continue
    x = l.rstrip("\n").split("\t")
    if H is None: H = x; continue
    if x[1] in (GAP, LEFT, RIGHT): GN[x[1]] = (x[0], round(float(x[3]) * 1e6), dict(zip(H[4:], x[4:])))
for m in (GAP, RIGHT) + ((LEFT,) if LEFT != "." else ()):
    if m not in GN: sys.exit(f"FATAL: {m} not in {GNF}")
c = "chr" + GN[GAP][0]; a = GN[LEFT][1] if LEFT != "." else 0; b = GN[RIGHT][1]
gapH = sorted(s for s, v in GN[GAP][2].items() if v == "H")
log(f"{c}:{a}-{b}; GN H at {GAP}: {len(gapH)} strains")
SEG = {}
for f in glob.glob(f"{SEGD}/*.seg.tsv"):
    n = re.match(r"[^.]+\.(.+)\.seg\.tsv$", os.path.basename(f)).group(1); k = "BXD128a" if n.startswith("BXD128a") else key(n)
    d = collections.defaultdict(list)
    for l in list(open(f))[1:]:
        m, cc, s, e, v = l.rstrip("\n").split("\t"); d[cc].append((int(s), int(e), v))
    SEG[k] = {cc: sorted(L) for cc, L in d.items()}
log(f"strains with segments {len(SEG)}")
rows = []
fh = gzip.open(f"{SD}/sites.{c}.tsv.gz", "rt"); S = next(fh).rstrip("\n").split("\t")[2:]
for l in fh:
    x = l.rstrip("\n").split("\t"); p = int(x[1])
    if not a < p < b: continue
    G = {key(s): g for s, g in zip(S, x[2:]) if key(s)}
    n = collections.Counter({"0/0": "B", "1/1": "D", "0/1": "H"}.get(g, "miss") for g in G.values())
    t = collections.Counter()
    for k, g in G.items():
        blk, gg = call(SEG[k], c, p) if k in SEG else ".", {"0/0": "B", "1/1": "D"}.get(g)
        t["nocall" if blk not in ("B", "D") or not gg else "agree" if blk == gg else "disagree"] += 1
    h = collections.Counter({"0/0": "B", "1/1": "D"}.get(G.get(s), "other") if s in G else "unsequenced" for s in gapH)
    rows.append([c, p, n["B"], n["D"], n["H"], n["miss"], t["agree"], t["disagree"], t["nocall"], h["B"], h["D"], h["other"], h["unsequenced"]])
if not rows: sys.exit(f"FATAL: no founder SNP in {c}:{a}-{b}")
with open(OUT, "w") as o:
    o.write("chrom\tmm10_pos\tB\tD\tH\tmissing\tblock_agree\tblock_disagree\tblock_nocall\tgnH_B\tgnH_D\tgnH_other\tgnH_unsequenced\n")
    for r in rows: o.write("\t".join(map(str, r)) + "\n")
log(f"SNPs {len(rows)}; done")
