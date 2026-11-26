"""chrY per strain for the page: the calls of each method along mm10 chrY, the sex of the sequenced animal, and one Y call per strain.

GN has no chrY markers, so chrY is a check of our calls only. The Y does not recombine outside the pseudoautosomal region, so a male strain
carries one parent's Y over its whole length. Most of mm10 chrY is segmental duplication (genomicSuperDups), where k-mers and reads
place badly: the trusted part is the start of chrY up to the first 1 Mb window covered >= 0.9 by duplications. The Y call of a strain is
the call over most bp of that part. Sex of the sequenced animal from its 10x BAM index (samtools idxstats): chrX and chrY reads per bp over
autosome reads per bp; male below 0.7 on chrX and above 0.1 on chrY, female above 0.7 and below 0.1, else unclear.
Usage: chry.py <bam_idxstats.tsv> <kmer_names.txt> <epochs.txt> <genomicSuperDups.txt.gz> <out.json> <out.tsv> <label=dir/prefix:method>...
  bam_idxstats.tsv: sample, autosome reads, autosome bp, chrX reads, chrX bp, chrY reads, chrY bp (one line per BAM).
Checks: one sex per strain; a trusted part found; every strain with calls has an epoch; no overlapping segments.
"""
import collections, csv, glob, gzip, json, re, sys

IDX, NM, EPO, SD, OJ, OT = sys.argv[1:7]
ARMS = [(a.split("=")[0], *a.split("=")[1].split(":")) for a in sys.argv[7:]]
NAME = {}                                         # strain as in the BAM -> k-mer directory name, as gatk_seg.py
for l in open(NM):
    n = l.strip()
    NAME["BXD24_Cep290" if "Cep290" in n else re.sub(r"^BXD0*", "BXD", n.split("_")[0])] = n


def strain_of(s):   # as gatk_seg.py
    n = re.sub(r"^4512-JFI-\d+_", "", s)
    if "Tlr4" in n or n.startswith(("C57BL", "DBA")):
        return None
    if "Cep290" in n:
        return "BXD24_Cep290"
    return "BXD128a" if s.startswith("4512-JFI-0457_") else re.sub(r"^BXD0*", "BXD", n.split("_")[0])


SEX, YL = {}, None
for l in open(IDX):
    s, a, al, x, xl, y, yl = l.rstrip("\n").split("\t")
    a, al, x, xl, y, yl = map(int, (a, al, x, xl, y, yl))
    YL = YL or yl
    q = strain_of(s)
    if q is None:
        continue
    xr, yr = (x / xl) / (a / al), (y / yl) / (a / al)
    sx = "male" if xr < 0.7 and yr > 0.1 else "female" if xr > 0.7 and yr < 0.1 else "unclear"
    k = NAME.get(q, q)
    if k in SEX and SEX[k][0] != sx:
        sys.exit(f"FATAL: {k}: two BAMs with sex {SEX[k][0]} and {sx}")
    SEX[k] = (sx, round(xr, 3), round(yr, 3))
print(f"BAMs with a strain: {len(SEX)}; sex: " + "; ".join(f"{k} {v}" for k, v in collections.Counter(v[0] for v in SEX.values()).most_common()), file=sys.stderr)
SDI = [(int(f[2]), int(f[3])) for f in (l.split("\t") for l in gzip.open(SD, "rt")) if f[1] == "chrY"]


def cover(a, b):
    t, e = 0, a
    for x, y in sorted((max(x, a), min(y, b)) for x, y in SDI if y > a and x < b):
        x = max(x, e)
        if y > x:
            t, e = t + y - x, y
    return t / (b - a)


W = 1_000_000
WIN = [round(cover(w * W, min((w + 1) * W, YL)), 3) for w in range((YL + W - 1) // W)]
BOUND = next((w * W for w, v in enumerate(WIN) if v >= 0.9), None)
if not BOUND:
    sys.exit("FATAL: no trusted part at the start of chrY")
print(f"chrY {YL} bp, {len(WIN)} windows; trusted part 0-{BOUND} (first window covered >= 0.9 by segmental duplications)", file=sys.stderr)
EP = {r["sample"]: r["epoch"] for r in csv.DictReader(open(EPO), delimiter="\t")}
EPB = collections.defaultdict(set)   # by the name before the first '_' (GATK names BXD44, BXD90 have no k-mer directory)
for k, v in EP.items():
    EPB[k.split("_")[0]].add(v)
SEG = collections.defaultdict(dict)
for lab, d, m in ARMS:
    for f in glob.glob(f"{d}/{m}.*.seg.tsv"):
        q = f[len(f"{d}/{m}."):-len(".seg.tsv")]
        S = sorted((int(r["start"]), int(r["end"]), r["call"]) for r in csv.DictReader(open(f), delimiter="\t") if r["chr"] == "chrY")
        if any(b[0] <= a[1] for a, b in zip(S, S[1:])):
            sys.exit(f"FATAL: {f}: overlapping chrY segments")
        SEG[q][lab] = S


def ycall(S):
    c = collections.Counter()
    for a, b, v in S:
        if a < BOUND:
            c[v] += min(b, BOUND) - a
    t = sum(c.values())
    if not t:
        return ["", 0]
    v = max(c, key=c.get)
    return [v, round(c[v] / t, 3), {k: n for k, n in c.items()}]


rows, out = [], []
for q in sorted(SEG, key=lambda s: (int(re.sub(r"\D.*", "", s[3:]) or 0), s)):
    ep = EP.get(q.replace("_TyJ-Cep290_J", "_TyJ")) or (EPB[q.split("_")[0]].pop() if len(EPB[q.split("_")[0]]) == 1 else "")
    if not ep:
        sys.exit(f"FATAL: {q} has no epoch in {EPO}")
    sx = SEX.get(q, ("no BAM", None, None))
    yc = {lab: ycall(SEG[q].get(lab, [])) for lab, _, _ in ARMS}
    mixed = [lab for lab, v in yc.items() if v[0] and len({k for k in v[2] if k in "BD"}) > 1]
    flag = "; ".join(x for x in ("female: no Y, calls are noise" if sx[0] == "female" else "", f"B and D in the trusted part: {', '.join(mixed)}" if mixed else "") if x)
    rows.append([q, ep, *sx, {lab: [[a, b, v] for a, b, v in SEG[q].get(lab, [])] for lab, _, _ in ARMS}, {lab: v[:2] for lab, v in yc.items()}, flag])
    out.append([q, ep, *map(str, sx), *(f"{yc[lab][0]} {yc[lab][1]}" if yc[lab][0] else "" for lab, _, _ in ARMS), flag])
if [r[0] for r in rows if r[2] == "no BAM"]:
    sys.exit(f"FATAL: strains without a BAM: {[r[0] for r in rows if r[2] == 'no BAM']}")
json.dump(dict(len=YL, bound=BOUND, win=WIN, methods=[a[0] for a in ARMS], rows=rows), open(OJ, "w"), separators=(",", ":"))
with open(OT, "w") as o:
    o.write("strain\tepoch\tsex\tx_ratio\ty_ratio\t" + "\t".join(f"{a[0]}_y" for a in ARMS) + "\tflag\n")
    o.writelines("\t".join(r) + "\n" for r in out)
C = collections.Counter((r[1], r[6][ARMS[0][0]][0]) for r in rows if r[2] == "male")
print(f"strains {len(rows)}; {ARMS[0][0]} Y call of male strains by epoch: " + "; ".join(f"epoch {e} {v} {n}" for (e, v), n in sorted(C.items())), file=sys.stderr)
print("flagged: " + "; ".join(f"{r[0]} ({r[7]})" for r in rows if r[7]), file=sys.stderr)
