"""Pangenome genotypes by inheritance: every bubble of the founder graph where the two founders differ, each strain given the allele
of the founder its consensus calls there (B = mhaESC allele, D = DBA2J allele, H = both, no call = missing). Where mhaESC has no allele
(mostly chrY: the haploid ES cell line has no Y), B is the mm10 allele (REF), since mm10 is C57BL/6J too; INFO BSRC says which.

Input: the vg deconstruct VCF of the founder graph on the mm10 path (samples DBA2J and mhaESC, haploid GT), the consensus segments.
A bubble is placed at its POS on mm10; its type comes from the founder alleles: SNV, MNV (same length), indel (< 50 bp length
difference), SV (>= 50 bp). Bubbles where DBA2J has no allele, or both founders carry the same allele, are not written.
Output: a VCF on mm10 (contig names without the mm10#0# prefix), diploid GT, one column per strain, INFO TYPE, LEN (allele length
difference), BAL and DAL (the founder allele indices); and a TSV of counts per chromosome, type and call.
chrY outside <ytrust> (start-end bp; the rest of chrY is repeats: 0-0.5 Mb one bubble per 17 bp, > 5 Mb ampliconic) gets the INFO flag YREP.
Usage: pangeno.py <deconstruct.vcf.gz> <consensus_dir/prefix> <strains.txt> <out.vcf> <out_counts.tsv> <ytrust start-end>
Checks: every strain has a consensus file; records sorted by position within each contig; founder GT haploid; records add up. Logged,
not checked: per strain and chromosome the share of bubbles with each call against the consensus share of bp (they differ where the
founders are nearly identical and bubbles are rare, chr10 30-80 Mb: 300-1650 bubbles per 5 Mb against 10000-36000 elsewhere); the
placement is checked against GATK at the founder SNPs (pangeno.py is followed by the GATK comparison in code.md).
"""
import collections, gzip, os, sys, time
import numpy as np

VCF, CONS, STR, OUT, CNT = sys.argv[1:6]
YA, YB = map(int, sys.argv[6].split("-"))
strains = [l.strip() for l in open(STR) if l.strip()]
log = lambda m: print(f"{time.strftime('%F %T')} {m}", file=sys.stderr, flush=True)
log(f"inputs {VCF} {CONS} strains {len(strains)} ({STR}) -> {OUT}, {CNT}")
SEG = {}
for s in strains:
    f = f"{CONS}.{s}.seg.tsv"
    if not os.path.exists(f):
        sys.exit(f"FATAL: no consensus file {f}")
    d = collections.defaultdict(list)
    for l in list(open(f))[1:]:
        m, c, a, b, v = l.rstrip("\n").split("\t")
        d[c].append((int(a), int(b), "BDH".index(v) + 1))
    SEG[s] = {c: (np.array([x[0] for x in sorted(L)]), np.array([x[1] for x in sorted(L)]), np.array([x[2] for x in sorted(L)], dtype=np.uint8)) for c, L in d.items()}
log("consensus read")


def codes(c, pos):   # strains x positions: 0 missing, 1 B, 2 D, 3 H
    out = np.zeros((len(strains), len(pos)), dtype=np.uint8)
    for i, s in enumerate(strains):
        if c not in SEG[s]:
            continue
        st, en, v = SEG[s][c]
        k = np.searchsorted(st, pos, side="right") - 1
        ok = (k >= 0) & (en[np.maximum(k, 0)] >= pos)
        out[i, ok] = v[k[ok]]
    return out


def vtype(a, b):
    d = abs(len(a) - len(b))
    return "SV" if d >= 50 else "indel" if d else "SNV" if len(a) == 1 else "MNV"


cnt = collections.Counter()
MAXDEV = [0.0]
nin = nout = 0
o = open(OUT, "w")
o.write("##fileformat=VCFv4.2\n##source=bxd-typer pangeno.py (founder bubbles of vg deconstruct, alleles by the consensus call)\n")
o.write('##INFO=<ID=TYPE,Number=1,Type=String,Description="SNV, MNV, indel (< 50 bp) or SV (>= 50 bp) between the founder alleles">\n')
o.write('##INFO=<ID=LEN,Number=1,Type=Integer,Description="Length difference between the founder alleles">\n')
o.write('##INFO=<ID=BSRC,Number=1,Type=String,Description="Source of the B allele: mhaESC, or mm10 where mhaESC has no allele">\n')
o.write('##INFO=<ID=BAL,Number=1,Type=Integer,Description="Allele index of the B founder (mhaESC, or mm10 = 0)">\n##INFO=<ID=DAL,Number=1,Type=Integer,Description="Allele index of DBA2J (D)">\n')
o.write(f'##INFO=<ID=YREP,Number=0,Type=Flag,Description="chrY outside {YA}-{YB} bp, in repeats: the bubble itself is uncertain">\n')
o.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype: the B or D founder allele by the consensus call; H both; . no call">\n')


def flush(c, rows):
    global nout
    if not rows:
        return
    pos = np.array([r[0] for r in rows])
    if np.any(np.diff(pos) < 0):
        sys.exit(f"FATAL: {c} not sorted")
    C = codes(c, pos)
    for r in rows:
        cnt[(c, r[5], "bubbles")] += 1
    for t in ("SNV", "MNV", "indel", "SV"):
        m = np.array([r[5] == t for r in rows])
        for k, lab in enumerate((".", "B", "D", "H")):
            cnt[(c, t, lab)] += int((C[:, m] == k).sum())
    for j, (p, idv, ref, alt, (b, d), t, ln, bs) in enumerate(rows):
        yr = ";YREP" if c == "chrY" and not YA <= p < YB else ""
        cnt[(c, "all", "YREP")] += bool(yr)
        tok = (".", f"{b}/{b}", f"{d}/{d}", f"{min(b, d)}/{max(b, d)}")
        o.write(f"{c}\t{p}\t{idv}\t{ref}\t{alt}\t.\t.\tTYPE={t};LEN={ln};BSRC={bs};BAL={b};DAL={d}{yr}\tGT\t" + "\t".join(tok[x] for x in C[:, j]) + "\n")
    nout += len(rows)
    for i, s in enumerate(strains):   # placement check: bubble shares vs consensus bp shares, chromosomes with >= 1000 bubbles
        if len(rows) < 1000 or c not in SEG[s]:
            continue
        st, en, v = SEG[s][c]
        bp = np.bincount(v, weights=en - st + 1, minlength=4)[1:]
        nb = np.bincount(C[i], minlength=4)[1:]
        dev = np.max(np.abs(nb / nb.sum() - bp / bp.sum())) if bp.sum() and nb.sum() else 0
        MAXDEV[0] = max(MAXDEV[0], dev)
    log(f"{c}: {len(rows)} bubbles written")


cur, rows, si, drop = None, [], None, collections.Counter()
for l in gzip.open(VCF, "rt"):
    if l.startswith("##contig=<ID="):   # contig lines carried over without the mm10#0# prefix, so bcftools reads the output
        o.write("##contig=<ID=" + l[len("##contig=<ID="):].split("#")[-1])
        continue
    if l.startswith("##"):
        continue
    f = l.rstrip("\n").split("\t")
    if l.startswith("#"):
        si = {n: f.index(n) for n in ("mhaESC", "DBA2J")}
        o.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(strains) + "\n")
        continue
    nin += 1
    c = f[0].split("#")[-1]
    if c != cur:
        flush(cur, rows)
        cur, rows = c, []
    gb, gd = f[si["mhaESC"]], f[si["DBA2J"]]
    if "/" in gb or "|" in gb or "/" in gd or "|" in gd:
        sys.exit(f"FATAL: founder GT not haploid at {f[0]}:{f[1]}: {gb} {gd}")
    if gd == ".":
        drop["DBA2J without an allele"] += 1
        continue
    bs = "mhaESC"
    if gb == ".":   # mhaESC does not pass the bubble: B from mm10, the REF
        gb, bs = "0", "mm10"
        cnt[(c, "all", "B from mm10")] += 1
    if gb == gd:
        drop["both founders the same allele"] += 1
        continue
    al = [f[3]] + f[4].split(",")
    b, d = int(gb), int(gd)
    rows.append((int(f[1]), f[2], f[3], f[4], (b, d), vtype(al[b], al[d]), abs(len(al[b]) - len(al[d])), bs))
flush(cur, rows)
o.close()
log(f"records {nin}, written {nout}, not written: {dict(drop)}; largest bubble vs bp call-share difference {MAXDEV[0]:.3f}")
if nin != nout + sum(drop.values()):
    sys.exit("FATAL: records do not add up")
with open(CNT, "w") as w:
    w.write("chr\ttype\tcall\tstrain_bubbles\n")
    w.writelines(f"{c}\t{t}\t{lab}\t{n}\n" for (c, t, lab), n in sorted(cnt.items()))
tot = collections.Counter()
for (c, t, lab), n in cnt.items():
    tot[(t, lab)] += n
log("strain x bubble calls by type: " + "; ".join(f"{t} {lab} {n}" for (t, lab), n in sorted(tot.items())))
