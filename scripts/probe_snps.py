#!/usr/bin/env python3
# DBA/2J SNPs inside the array probe sequences of the inversion genes (user 2026-12-11): a probe with a D base binds D RNA less, so D reads lower without any change in expression.
# Probes: probe_seqs.py FASTA (<probe set>|<index>|<GN record name>; Affymetrix 3' arrays give the target and each 25-mer probe, other arrays one target or probe sequence).
# Each record is placed on mm10 (C57BL/6J, the sequence the arrays were designed on) by exact 20-mers, both strands, within 1 Mb of the inversions:
#   locus = the 200 kb window with the most 20-mer hits; covered bp = union of the hit 20-mers there.
# SNPs: positions of the GATK founder SNPs (0/0 in both C57BL/6J, 1/1 in both DBA/2J samples, $c/gatk/founder.vcf.gz), positions only.
# Probes: the 25-mer records (Affymetrix) or, without 25-mers, each record (Illumina 50-mer, Agilent 60-mer); the Affymetrix target sequence is not a probe.
# Output per probe set: records, probes, probes placed (>= 80% of their bp covered), probes holding a founder SNP.
# Check: >= 90% of the probes placed, else FATAL (wrong region or wrong sequences); known answer: a SNP planted in a record is counted.
# Usage: probe_snps.py <probes.fa> <mm10.fa.gz> <founder.vcf.gz> <samtools> <bcftools> <out.tsv>
import sys, subprocess, collections, time, bisect
fa, ref, vcf, ST, BT, out = sys.argv[1:7]; K = 20
REG = {"chr3": (28849036 - 1_000_000, 31719001 + 1_000_000), "chr6": (132799312 - 1_000_000, 132987566 + 1_000_000)}
log = lambda m: print(f"{time.strftime('%F %T')} {m}", file=sys.stderr, flush=True)
rc = lambda s: s[::-1].translate(str.maketrans("ACGTN", "TGCAN"))
recs, name = [], None
for l in open(fa):
    l = l.strip()
    if l.startswith(">"): name = l[1:]
    elif l: recs.append((name, l))
log(f"records {len(recs)}, probe sets {len({n.split('|')[0] for n, _ in recs})}, regions {REG}")
seq = {}
for c, (a, b) in REG.items():
    s = subprocess.run([ST, "faidx", ref, f"{c}:{a}-{b}"], capture_output=True, text=True, check=True).stdout.split("\n", 1)[1].replace("\n", "").upper()
    if len(s) != b - a + 1: sys.exit(f"FATAL: {c} region {len(s)} bp, expected {b - a + 1}")
    seq[c] = s
snp = {c: sorted(int(x) for x in subprocess.run([BT, "query", "-r", f"{c}:{a}-{b}", "-f", "%POS\n", vcf], capture_output=True, text=True, check=True).stdout.split()) for c, (a, b) in REG.items()}
log("founder SNPs in the regions: " + ", ".join(f"{c} {len(v)}" for c, v in snp.items()))
want = {q[i:i + K] for _, s in recs for q in (s, rc(s)) for i in range(len(q) - K + 1)}
hits = collections.defaultdict(list)   # 20-mer -> mm10 positions (1-based start)
for c, s in seq.items():
    for i in range(len(s) - K + 1):
        if s[i:i + K] in want: hits[s[i:i + K]].append((c, REG[c][0] + i))
def place(s):
    pos = sorted({p for q in (s, rc(s)) for i in range(len(q) - K + 1) for p in hits.get(q[i:i + K], ())})
    if not pos: return None, []
    best = max(range(len(pos)), key=lambda j: sum(1 for p in pos[j:] if p[0] == pos[j][0] and p[1] - pos[j][1] < 200_000))
    c, p0 = pos[best]; iv = sorted((p, p + K) for cc, p in pos if cc == c and 0 <= p - p0 < 200_000)
    m = []
    for a, b in iv:
        if m and a <= m[-1][1]: m[-1][1] = max(m[-1][1], b)
        else: m.append([a, b])
    return c, m
def nsnp(c, m, S): return sum(bisect.bisect_left(S[c], b) - bisect.bisect_left(S[c], a) for a, b in m) if c else 0
# known answer: the first placed record, with a SNP planted at the middle of its covered bp, counts one more SNP
c0, m0 = next((c, m) for c, m in (place(s) for _, s in recs) if c)
planted = {k: v[:] for k, v in snp.items()}; bisect.insort(planted[c0], (m0[0][0] + m0[0][1]) // 2)
if nsnp(c0, m0, planted) != nsnp(c0, m0, snp) + 1: sys.exit("FATAL: planted SNP not counted")
log("known answer passed: planted SNP counted")
rows, by = {}, collections.defaultdict(list)
for n, q in recs: by[n.split("|")[0]].append(q)
for p, qs in by.items():   # probes = the 25-mers (Affymetrix) or, without 25-mers, each record (Illumina 50-mer, Agilent 60-mer)
    pr = [q for q in qs if len(q) == 25] or qs; pl = [place(q) for q in pr]
    rows[p] = [len(qs), len(pr), sum(sum(b - a for a, b in m) >= 0.8 * len(q) for q, (c, m) in zip(pr, pl)), sum(nsnp(c, m, snp) > 0 for c, m in pl)]
np = sum(r[1] for r in rows.values()); placed = sum(r[2] for r in rows.values())
log(f"probes placed {placed} of {np}")
if placed < 0.9 * np: sys.exit(f"FATAL: only {placed} of {np} probes placed on mm10")
with open(out, "w") as o:
    o.write("probe\trecords\tprobes\tprobes_placed\tprobes_with_snp\n")
    for p, r in sorted(rows.items()): o.write(f"{p}\t" + "\t".join(map(str, r)) + "\n")
log(f"probe sets {len(rows)}, with >= 1 probe holding a founder SNP {sum(r[3] > 0 for r in rows.values())}")
