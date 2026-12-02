"""Pangenome genotypes by inheritance against GATK, at the founder SNPs (C57BL/6J 0/0, DBA/2J 1/1) that are SNV bubbles at the same
mm10 position: our genotype as B, D or H (the mhaESC allele, the DBA2J allele, both) against GATK 0/0, 1/1, 0/1 of the same strain.
Usage: pangeno_check.py <inherited.vcf.gz> <sites_dir with sites.chrN.tsv.gz> <kmer_names.txt> <out.tsv>
out.tsv: per strain, sites compared and the table ours x GATK; the log gives the pooled agreement.
Checks: every strain of the VCF matches one GATK sample (as gatk_seg.py names them); at a compared site the mhaESC allele is the
mm10 base (REF) in >= 99% of sites, else the comparison is not B/D aligned.
"""
import collections, gzip, re, sys, time

VCF, SD, NM, OUT = sys.argv[1:5]
log = lambda m: print(f"{time.strftime('%F %T')} {m}", file=sys.stderr, flush=True)
NAME = {}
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


T = collections.defaultdict(collections.Counter)
gmap, refb, nsite, strains = None, collections.Counter(), 0, None
G = {"0/0": "B", "1/1": "D", "0/1": "H"}


def compare(c, V):   # V: pos -> (mhaESC allele is REF, calls as one string, one character per strain)
    global gmap, nsite
    try:
        fh = gzip.open(f"{SD}/sites.{c}.tsv.gz", "rt")
    except FileNotFoundError:
        log(f"{c}: no GATK sites file, skipped ({len(V)} SNV bubbles)")
        return
    h = next(fh).rstrip("\n").split("\t")
    if gmap is None:
        by = {}
        for j, s in enumerate(h[2:], 2):
            q = strain_of(s)
            if q is not None:
                by.setdefault(NAME.get(q, q), []).append(j)
        miss = [s for s in strains if s not in by]
        if miss:
            sys.exit(f"FATAL: strains without a GATK sample: {miss}")
        gmap = [by[s][0] for s in strains]
        log(f"GATK samples matched for {len(strains)} strains (first column when a strain has several)")
    n0 = nsite
    for l in fh:
        f = l.rstrip("\n").split("\t")
        x = V.get(int(f[1]))
        if x is None:
            continue
        nsite += 1
        refb[x[0]] += 1
        for i, j in enumerate(gmap):
            o, g = x[1][i], G.get(f[j], ".")
            if o != "." and g != ".":
                T[strains[i]][(o, g)] += 1
    log(f"{c}: SNV bubbles {len(V)}, at GATK founder SNPs {nsite - n0}")


cur, V = None, {}
for l in gzip.open(VCF, "rt"):
    if l.startswith("##"):
        continue
    f = l.rstrip("\n").split("\t")
    if l.startswith("#"):
        strains = f[9:]
        continue
    if f[0] != cur:
        if cur is not None:
            compare(cur, V)
        cur, V = f[0], {}
    if not f[7].startswith("TYPE=SNV;"):
        continue
    info = dict(x.split("=", 1) for x in f[7].split(";") if "=" in x)   # flags such as YREP carry no value
    b, d = info["BAL"], info["DAL"]
    m = {f"{b}/{b}": "B", f"{d}/{d}": "D", f"{min(b, d)}/{max(b, d)}": "H"}
    V[int(f[1])] = (b == "0", "".join(m.get(g, ".") for g in f[9:]))
compare(cur, V)
if refb[True] < 0.99 * sum(refb.values()):
    sys.exit(f"FATAL: mhaESC allele is REF at only {refb[True]} of {sum(refb.values())} compared sites")
P = collections.Counter()
with open(OUT, "w") as o:
    keys = [(a, b) for a in "BDH" for b in "BDH"]
    o.write("strain\tcompared\tagree\t" + "\t".join(f"ours_{a}_gatk_{b}" for a, b in keys) + "\n")
    for s in strains:
        n = sum(T[s].values()); a = sum(v for (x, y), v in T[s].items() if x == y)
        P.update(T[s])
        o.write(f"{s}\t{n}\t{a / max(n, 1):.5f}\t" + "\t".join(str(T[s][k]) for k in keys) + "\n")
n = sum(P.values()); a = sum(v for (x, y), v in P.items() if x == y)
bd = sum(v for (x, y), v in P.items() if x in "BD" and y in "BD"); bda = P[("B", "B")] + P[("D", "D")]
log(f"sites {nsite} (mhaESC allele = REF at {refb[True]}); strain x site compared {n}, agree {a / max(n, 1):.5f}; B/D only {bda / max(bd, 1):.5f} of {bd}; table {dict(P)}")
