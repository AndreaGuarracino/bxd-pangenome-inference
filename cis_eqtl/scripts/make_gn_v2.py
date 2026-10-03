"""GeneNetwork genotypes v2: proposals where expression and DNA agree with each other against GeneNetwork, and H calls resolved.

Correct source (proposals.tsv, gn): GeneNetwork markers within FLANK Mb of the run whose call is the old genotype and where
k-mer MC (DNA) calls the new one are changed. Rejected when the amygdala test contradicts (sum of delta < -1).
H calls (hcalls.py, proposal B or D): H markers within FLANK Mb of the gene where k-mer MC calls the proposal are changed.
Usage: make_gn_v2.py <truth.geno> <proposals.tsv> <hcalls.tsv> <mc_seg_dir> <flank_mb> <out.geno> <log.tsv>
"""
import bisect, csv, glob, os, sys
G, PROP, HC, SD, FL, OUT, LOG = sys.argv[1:8]
FL = float(FL)
lines = open(G).read().split("\n")
hi = next(i for i, l in enumerate(lines) if l and l[0] not in "#@")
hdr = lines[hi].split("\t")
col = {h: j for j, h in enumerate(hdr)}
rows = [l.split("\t") for l in lines[hi + 1:] if l]
mc = {}
for fn in glob.glob(f"{SD}/mcdef.*.seg.tsv"):
    q = os.path.basename(fn).split(".")[1]
    if "Cep290" not in q:
        mc[q.split("_")[0]] = [l.rstrip("\n").split("\t") for l in open(fn) if l.startswith("hmm_scaled_neff20_bl\t")]
def mcat(q, c, p):
    for m, cc, a, b, v in mc.get(q, []):
        if cc == "chr" + c and int(a) <= p <= int(b):
            return v
    return "U"
log = open(LOG, "w")
log.write("strain\tchr\tmarker\tmb\tfrom\tto\treason\n")
n = {"changed": 0, "rejected runs": 0}
def change(q, c, a, b, old, new, why):
    j = col[q]
    for r in rows:
        if r[0] == c and a <= float(r[3]) <= b and r[j] == old and mcat(q, c, int(round(float(r[3]) * 1e6))) == new:
            r[j] = new
            n["changed"] += 1
            log.write(f"{q}\t{c}\t{r[1]}\t{r[3]}\t{old}\t{new}\t{why}\n")
for p in csv.DictReader(open(PROP), delimiter="\t"):
    if p["source"] != "gn" or p["verdict"] != "correct source":
        continue
    if int(p["amg_n"]) and float(p["amg_sum"]) < -1:
        n["rejected runs"] += 1
        log.write(f"{p['strain']}\t{p['chr']}\t\t{p['start_mb']}\t{p['genotype']}\t{p['expression']}\trejected: amygdala sum {p['amg_sum']}\n")
        continue
    change(p["strain"], p["chr"], float(p["start_mb"]) - FL, float(p["end_mb"]) + FL, p["genotype"], p["expression"], f"expression and DNA, {p['disagreeing_genes']}")
for h in csv.DictReader(open(HC), delimiter="\t"):
    if h["proposal"] in ("B", "D") and h["strain"] in col:
        change(h["strain"], h["chr"], float(h["gene_mb"]) - FL, float(h["gene_mb"]) + FL, "H", h["proposal"], f"H at {h['gene']}, expression position {h['position']}")
log.close()
with open(OUT, "w") as o:
    o.write("\n".join(lines[:hi + 1]) + "\n" + "\n".join("\t".join(r) for r in rows) + "\n")
if n["changed"] == 0:
    sys.exit("FATAL: nothing changed")
print(f"GeneNetwork v2: markers changed {n['changed']}, runs rejected {n['rejected runs']}")
