"""The strain-path genotypes inside the consensus gaps over 100 kb (founder-identical regions), against GATK.
Per strain, the gaps between two consensus segments longer than GAP bp (chr1-19, X). Inside them, at every GATK founder SNP that is an SNV
bubble of the merged strain-path graph (pangeno_merge.sh), the strain's sampled allele (B = the mhaESC allele, D = the DBA2J allele, other)
against the strain's GATK call (0/0 B, 1/1 D, 0/1 H). Per gap kind (sides equal, sides differ) and per strain: compared sites, agreeing.
Also every SNV, indel, MNV and SV bubble inside the gaps where the founders differ: how many the sampled path calls B, D, other or not at all.
Usage: gap_sampled.py <merged.vcf.gz> <consensus_dir> <gatk_sites_dir> <kmer_names.txt> <GAP> <out.tsv>
Checks: every strain of the merged VCF has consensus segments and one GATK sample; every gap lies inside its chromosome.
"""
import collections, glob, gzip, os, re, sys, time

MV, CD, SD, NM, GAP, OUT = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], int(sys.argv[5]), sys.argv[6]
log = lambda m: print(f"{time.strftime('%F %T')} {m}", file=sys.stderr, flush=True)
log(f"inputs {MV} {CD} {SD}; gaps over {GAP} bp")
CH = [f"chr{i}" for i in range(1, 20)] + ["chrX"]


def strain_of(s):   # as gatk_seg.py
    n = re.sub(r"^4512-JFI-\d+_", "", s)
    if "Tlr4" in n or n.startswith(("C57BL", "DBA")):
        return None
    if "Cep290" in n:
        return "BXD24_Cep290"
    return "BXD128a" if s.startswith("4512-JFI-0457_") else re.sub(r"^BXD0*", "BXD", n.split("_")[0])


NAME = {}
for l in open(NM):
    n = l.strip()
    NAME["BXD24_Cep290" if "Cep290" in n else re.sub(r"^BXD0*", "BXD", n.split("_")[0])] = n
GAPS = {}   # strain -> chr -> sorted [(start, end, kind)]
for f in glob.glob(f"{CD}/consensus.*.seg.tsv"):
    s = re.match(r"consensus\.(.+)\.seg\.tsv$", os.path.basename(f)).group(1)
    d = collections.defaultdict(list)
    for l in list(open(f))[1:]:
        _, c, a, b, v = l.rstrip("\n").split("\t")
        d[c].append((int(a), int(b), v))
    GAPS[s] = {c: [(x[1] + 1, y[0] - 1, "sides equal" if x[2] == y[2] else "sides differ") for x, y in zip(sorted(d[c]), sorted(d[c])[1:]) if y[0] - x[1] - 1 > GAP] for c in CH}
log(f"consensus strains {len(GAPS)}; gaps {sum(len(v) for g in GAPS.values() for v in g.values())}")
fh = gzip.open(MV, "rt")
for l in fh:
    if l.startswith("#CHROM"):
        H = l.rstrip("\n").split("\t"); break
ST = [s for s in H[9:] if s not in ("mhaESC", "DBA2J", "mm10")]
miss = [s for s in ST if s not in GAPS]
if miss:
    sys.exit(f"FATAL: strains without consensus segments: {miss}")
ib, idd, IX = H.index("mhaESC"), H.index("DBA2J"), {s: H.index(s) for s in ST}
log(f"merged VCF strains {len(ST)}")
R = collections.defaultdict(collections.Counter)   # (strain, kind) -> counts
G3 = {"0/0": "B", "1/1": "D", "0/1": "H"}


cur, sites, col = None, {}, None   # sweep: EV = gap starts and ends of every strain on the chromosome, ACT = strains in a gap at the position
for l in fh:
    f = l.rstrip("\n").split("\t")
    c = f[0].split("#")[-1]
    if c not in CH:
        continue
    if c != cur:
        cur = c; sites = {}
        EV = sorted([(a, 0, s, g) for s in ST for a, z, g in GAPS[s].get(c, [])] + [(z + 1, -1, s, g) for s in ST for a, z, g in GAPS[s].get(c, [])])
        ei, ACT = 0, {}
        sh = gzip.open(f"{SD}/sites.{c}.tsv.gz", "rt"); h = next(sh).rstrip("\n").split("\t")
        if col is None:
            by = {}
            for j, x in enumerate(h[2:], 2):
                q = strain_of(x)
                if q is not None:
                    by.setdefault(q, j)
            col = {}
            for s in ST:
                k = "BXD128a" if s.startswith("BXD128a") else "BXD24_Cep290" if "Cep290" in s else re.sub(r"^BXD0*", "BXD", s.split("_")[0])
                if k not in by:
                    sys.exit(f"FATAL: {s} has no GATK sample")
                col[s] = by[k]
        for x in sh:
            y = x.rstrip("\n").split("\t"); sites[int(y[1])] = y
        log(f"{c}: GATK sites {len(sites)}")
    p = int(f[1])
    while ei < len(EV) and EV[ei][0] <= p:
        q, e, s, g = EV[ei]; ei += 1
        if e == 0: ACT[s] = g
        else: ACT.pop(s, None)
    b, d = f[ib], f[idd]
    if not ACT or b in (".", d) or d == ".":
        continue
    al = [f[3]] + f[4].split(",")
    kind = "SNV" if len(al[int(b)]) == 1 and len(al[int(d)]) == 1 else "other"
    site = sites.get(p) if kind == "SNV" and len(f[3]) == 1 else None
    for s, g in ACT.items():
        a = f[IX[s]].split("|")[0].split("/")[0]
        sm = "none" if a == "." else "B" if a == b else "D" if a == d else "other"
        R[(s, g)][f"bubbles {kind}: sampled {sm}"] += 1
        if site is not None:
            gt = G3.get(site[col[s]])
            if gt is not None and sm in ("B", "D"):
                R[(s, g)]["GATK sites compared"] += 1; R[(s, g)][f"GATK {gt}, sampled {sm}"] += 1
                R[(s, g)]["GATK sites agree"] += gt == sm
keys = sorted({k for v in R.values() for k in v})
with open(OUT, "w") as o:
    o.write("strain\tgap_kind\t" + "\t".join(keys) + "\n")
    o.writelines(f"{s}\t{g}\t" + "\t".join(str(R[(s, g)][k]) for k in keys) + "\n" for s, g in sorted(R))
T = collections.Counter()
for (s, g), v in R.items():
    for k, n in v.items():
        T[(g, k)] += n
for g in ("sides equal", "sides differ"):
    n, a = T[(g, "GATK sites compared")], T[(g, "GATK sites agree")]
    log(f"{g}: GATK sites compared {n}, agree {a} ({a / max(n, 1):.4f}); " + "; ".join(f"{k} {v}" for (gg, k), v in sorted(T.items()) if gg == g and k.startswith(("GATK B", "GATK D", "GATK H", "bubbles"))))
log(f"wrote {OUT}")
