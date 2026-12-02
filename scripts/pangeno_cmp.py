"""Pangenome genotypes, the two ways against each other and against GATK: the strains sampled as paths of the founder graph (vg haplotypes
--preset diploid --diploid-sampling, one path on chrX and chrY in males, chrY by inheritance; merged with the founders, vg deconstruct on
mm10) and the genotypes by inheritance (pangeno.py).
Per strain and bubble type (from pangeno.py): bubbles where both have a call, agreeing; at the GATK founder SNPs (C57BL/6J 0/0, DBA/2J 1/1)
that are SNV bubbles, each way against GATK, and where the two ways differ, which one GATK sides with.
A sampled allele is B or D when it is the mhaESC or the DBA2J allele, "mm10" when it is the mm10 allele and neither founder's, else "other";
the sampled call is that label when the strain's alleles (one or two paths) carry one label, H when they are B and D, "." when one is
missing, else "mixed"; on chrX, chrY and chrM one path is the whole genotype (a male has one X and one Y, vg deconstruct writes "1|."), so
the missing second allele there is dropped;
an inherited call is B, D or H. Bubbles are matched on contig, position and the snarl id (the same founder graph).
Usage: pangeno_cmp.py <merged.vcf.gz> <inherited.vcf.gz> <sites_dir> <kmer_names.txt> <out.tsv>
Checks: the same strains in both VCFs; every inherited bubble found in the merged VCF; each strain matches one GATK sample.
"""
import collections, gzip, os, re, sys, time

MV, IV, SD, NM, OUT = sys.argv[1:6]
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


def records(path):   # yields header fields, then (contig, rows) per contig
    cur, rows = None, []
    for l in gzip.open(path, "rt"):
        if l.startswith("##"):
            continue
        f = l.rstrip("\n").split("\t")
        if l.startswith("#"):
            yield f
            continue
        c = f[0].split("#")[-1]
        if c != cur and rows:
            yield cur, rows
            rows = []
        cur = c
        rows.append(f)
    if rows:
        yield cur, rows


MI, II = records(MV), records(IV)
mh, ih = next(MI), next(II)
strains = ih[9:]
miss = [s for s in strains if s not in mh]
if miss:
    sys.exit(f"FATAL: strains of the inherited VCF missing from the merged VCF: {miss}")
mj = [mh.index(s) for s in strains]
log(f"strains {len(strains)}; merged VCF samples {len(mh) - 9}")
T = collections.defaultdict(collections.Counter)   # strain -> (type, result) counts
G = {"0/0": "B", "1/1": "D", "0/1": "H"}
gmap = None
mbuf = {}
for c, irows in II:
    while c not in mbuf:
        mc, mrows = next(MI)
        mbuf[mc] = {(f[1], f[2]): f for f in mrows}
    M = mbuf.pop(c)
    snv = {}
    for f in irows:
        m = M.get((f[1], f[2]))
        if m is None:
            sys.exit(f"FATAL: inherited bubble {c}:{f[1]} {f[2]} not in the merged VCF")
        info = dict(x.split("=", 1) for x in f[7].split(";") if "=" in x)   # flags such as YREP carry no value
        t, b, d = info["TYPE"], info["BAL"], info["DAL"]
        # allele sequences: the merged and the inherited VCF list alleles in their own order; compare by sequence
        ial = [f[3]] + f[4].split(","); mal = [m[3]] + m[4].split(",")
        bs, ds = ial[int(b)], ial[int(d)]
        lab = lambda a: "." if a == "." else "B" if mal[int(a)] == bs else "D" if mal[int(a)] == ds else "mm10" if a == "0" else "other"
        ic = []
        for i, s in enumerate(strains):
            g = f[9 + i]
            inh = "." if g == "." else "B" if g == f"{b}/{b}" else "D" if g == f"{d}/{d}" else "H"
            gs = {lab(a) for a in re.split(r"[|/]", m[mj[i]].split(":")[0])}
            if c in ("chrX", "chrY", "chrM") and len(gs) == 2 and "." in gs:
                gs.discard(".")
            smp = "." if "." in gs else gs.pop() if len(gs) == 1 else "H" if gs == {"B", "D"} else "mixed"
            ic.append((inh, smp))
            if inh != "." and smp != ".":
                T[s][(t, "agree" if inh == smp else f"inherited {inh}, sampled {smp}")] += 1
        if t == "SNV":
            snv[int(f[1])] = ic
    if not os.path.exists(f"{SD}/sites.{c}.tsv.gz"):   # GATK founder SNPs on chr1-19 and X only
        log(f"{c}: bubbles {len(irows)}, no GATK sites file")
        continue
    fh = gzip.open(f"{SD}/sites.{c}.tsv.gz", "rt")
    h = next(fh).rstrip("\n").split("\t")
    if gmap is None:
        by = {}
        for j, s in enumerate(h[2:], 2):
            q = strain_of(s)
            if q is not None:
                by.setdefault(NAME.get(q, q), []).append(j)
        bad = [s for s in strains if s not in by]
        if bad:
            sys.exit(f"FATAL: strains without a GATK sample: {bad}")
        gmap = [by[s][0] for s in strains]
    n0 = sum(v for x in T.values() for (t, k), v in x.items() if t == "GATK site")
    for l in fh:
        f = l.rstrip("\n").split("\t")
        ic = snv.get(int(f[1]))
        if ic is None:
            continue
        for i, s in enumerate(strains):
            g = G.get(f[gmap[i]])
            inh, smp = ic[i]
            if g is None or inh == "." or smp == ".":
                continue
            T[s][("GATK site", "both agree with GATK" if inh == smp == g else "inherited agrees with GATK" if inh == g else "sampled agrees with GATK" if smp == g else "neither agrees with GATK")] += 1
    log(f"{c}: bubbles {len(irows)}, GATK strain x site {sum(v for x in T.values() for (t, k), v in x.items() if t == 'GATK site') - n0}")
keys = sorted({k for x in T.values() for k in x})
with open(OUT, "w") as o:
    o.write("strain\t" + "\t".join(f"{t}: {k}" for t, k in keys) + "\n")
    o.writelines(f"{s}\t" + "\t".join(str(T[s][k]) for k in keys) + "\n" for s in strains)
P = collections.Counter()
for x in T.values():
    P.update(x)
for t in ("SNV", "indel", "MNV", "SV"):
    n = sum(v for (tt, k), v in P.items() if tt == t)
    log(f"{t}: compared {n}, agree {P[(t, 'agree')] / max(n, 1):.5f}; top differences " + "; ".join(f"{k} {v}" for (tt, k), v in P.most_common() if tt == t and k != "agree")[:400])
n = sum(v for (t, k), v in P.items() if t == "GATK site")
g = {k: v for (t, k), v in P.items() if t == "GATK site"}
log(f"GATK founder SNPs, strain x site {n}: sampled {(g.get('both agree with GATK', 0) + g.get('sampled agrees with GATK', 0)) / max(n, 1):.5f}, inherited {(g.get('both agree with GATK', 0) + g.get('inherited agrees with GATK', 0)) / max(n, 1):.5f}; {g}")
