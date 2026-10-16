"""GeneNetwork genotypes v2: markers changed only where expression and aligned DNA agree with each other against GeneNetwork.

DNA = a segment source (dir:src:method), GATK calls on mm10 (B from mm10, not from the graph). A GeneNetwork marker is
changed from old to new only when DNA calls new at the marker. Evidence for new:
1. proposals.tsv (spleen, source gn, verdict 'correct source'), run +-FLANK Mb; rejected when the amygdala test contradicts.
2. hcalls.tsv: H markers within FLANK Mb of the gene, proposal B or D (DNA calling H keeps H).
3. loci.tsv (multi.py): confident loci (>= 2 datasets agree, none against) where GeneNetwork calls the other genotype;
   only markers between the locus genes (expression says nothing past them, where breakpoints sit).
Usage: make_gn_v2.py <truth.geno> <proposals.tsv> <hcalls.tsv> <loci.tsv> <dna=dir:src:method> <flank_mb> <out.geno> <log.tsv>
"""
import bisect, csv, glob, os, sys
from collections import defaultdict
import builtins as _b, gzip as _gz
open = lambda p, m="r", **k: _gz.open(p, m if "b" in m else m.replace("r", "rt").replace("w", "wt"), **k) if str(p).endswith(".gz") else _b.open(p, m, **k)   # .gz read and written transparently
G, PROP, HC, LOCI, DNA, FL, OUT, LOG = sys.argv[1:9]
FL = float(FL)
lines = open(G).read().split("\n")
hi = next(i for i, l in enumerate(lines) if l and l[0] not in "#@")
hdr = lines[hi].split("\t")
col = {h: j for j, h in enumerate(hdr)}
rows = [l.split("\t") for l in lines[hi + 1:] if l]
d, src, meth = DNA.split(":")
S = {}
for fn in glob.glob(f"{d}/{src}.*.seg.tsv"):
    q = os.path.basename(fn).split(".")[1]
    if "Cep290" in q:
        continue
    L = defaultdict(list)
    for l in open(fn):
        m, c, a, b, v = l.rstrip("\n").split("\t")
        if m == meth:
            L[c.replace("chr", "")].append((int(a), int(b), v))
    S[q.split("_")[0]] = {c: (sorted(v), [x[0] for x in sorted(v)]) for c, v in L.items()}
if not S:
    sys.exit(f"FATAL: no DNA segments for {DNA}")


def dna_at(q, c, p):
    L, st_ = S.get(q, {}).get(c, ([], []))
    k = bisect.bisect_right(st_, p) - 1
    return L[k][2] if k >= 0 and L[k][1] >= p else "U"


log = open(LOG, "w")
log.write("strain\tchr\tmarker\tmb\tfrom\tto\treason\n")
n = defaultdict(int)


def change(q, c, a, b, old, new, why):
    if q not in col:
        return
    j = col[q]
    for r in rows:
        if r[0] == c and a <= float(r[3]) <= b and r[j] == old and r[j] != new:
            if dna_at(q, c, int(round(float(r[3]) * 1e6))) == new:
                r[j] = new
                n[why.split(",")[0]] += 1
                log.write(f"{q}\t{c}\t{r[1]}\t{r[3]}\t{old}\t{new}\t{why}\n")
            else:
                n["DNA disagrees or no call"] += 1


for p in csv.DictReader(open(PROP), delimiter="\t"):
    if p["source"] != "gn" or p["verdict"] != "correct source":
        continue
    if int(p["amg_n"]) and float(p["amg_sum"]) < -1:
        n["runs rejected by amygdala"] += 1
        continue
    change(p["strain"], p["chr"], float(p["start_mb"]) - FL, float(p["end_mb"]) + FL, p["genotype"], p["expression"], f"spleen, {p['disagreeing_genes']}")
for h in csv.DictReader(open(HC), delimiter="\t"):
    if h["proposal"] in ("B", "D"):
        change(h["strain"], h["chr"], float(h["gene_mb"]) - FL, float(h["gene_mb"]) + FL, "H", h["proposal"], f"H, {h['gene']}")
ds = lambda r, x: {e.split(":")[0] for e in r["evidence"].split(",") if e.endswith(":" + x)}
for r in csv.DictReader(open(LOCI), delimiter="\t"):
    old = "D" if r["call"] == "B" else "B"
    ok = r["confident"] == "1" if "confident" in r else len(ds(r, r["call"])) >= 2 and not ds(r, old)   # roles loci carry their own column
    if r["call"] in ("B", "D") and r["genenetwork"] == old and ok:
        genes = sorted({e.split(":")[1].split("@")[0] for e in r["evidence"].split(",")})
        change(r["strain"], r["chr"], float(r["start_mb"]), float(r["end_mb"]), old, r["call"], f"loci, {len(ds(r, r['call']))} datasets, {' '.join(genes[:5])}")
log.close()
with open(OUT, "w") as o:
    o.write("\n".join(lines[:hi + 1]) + "\n" + "\n".join("\t".join(r) for r in rows) + "\n")
print("GeneNetwork v2: " + ", ".join(f"{k} {v}" for k, v in n.items()), file=sys.stderr)
if not sum(v for k, v in n.items() if k in ("spleen", "H", "loci")):
    sys.exit("FATAL: nothing changed")
