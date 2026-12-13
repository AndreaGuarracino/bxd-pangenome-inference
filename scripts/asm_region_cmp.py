#!/usr/bin/env python3
# Compare two assemblies over one mm10 window (user 2026-12-11: our DBA/2J has unsupported founder k-mers in chr4 30-40 and chr16 80-90 Mb; is it an assembly error or another sequence?).
# Each assembly's contig pieces over the window come from its assembly-to-mm10 PAF (primary, MAPQ >= 5, >= 10 kb): the part of each alignment inside the window, moved to the contig by offset, merged per contig.
# Check: each assembly's pieces sum to 50-150% of the window (else FATAL).
# The pieces of the first assembly are aligned to those of the second (minimap2 -cx asm5 --eqx), and we report: bp, aligned bp, identity, indels >= 50 bp, and every
# stretch >= 1 kb of the first assembly that does not align, with its mm10 position from the first PAF.
# Check: each assembly has >= 50% of the window covered by its pieces on mm10, else FATAL.
# Usage: asm_region_cmp.py <paf1> <fa1> <paf2> <fa2> <chrom> <start> <end> <minimap2> <samtools> <out prefix>
import sys, subprocess, re, collections, time
p1, f1, p2, f2, C, S, E, MM, ST, out = sys.argv[1:11]; S, E = int(S), int(E)
log = lambda m: print(f"{time.strftime('%F %T')} {m}", file=sys.stderr, flush=True)
def pieces(paf):
    iv, al, cov = collections.defaultdict(list), [], 0
    for l in open(paf):
        t = l.rstrip("\n").split("\t")
        if t[5] != C or "tp:A:P" not in t[12:] or int(t[11]) < 5 or int(t[3]) - int(t[2]) < 10000 or int(t[8]) <= S or int(t[7]) >= E: continue
        qs, qe, ts, te = int(t[2]), int(t[3]), int(t[7]), int(t[8]); a, b = max(ts, S) - ts, min(te, E) - ts   # window part of the alignment, moved to the contig by offset (no CIGAR: indels shift it slightly)
        x, y = (qs + a, qs + b) if t[4] == "+" else (qe - b, qe - a); iv[t[0]].append([max(qs, x), min(qe, y)]); al.append(t); cov += b - a   # clamped to the aligned part
    m = {}
    for q, v in iv.items():
        v.sort(); r = [v[0]]
        for a, b in v[1:]:
            if a <= r[-1][1]: r[-1][1] = max(r[-1][1], b)
            else: r.append([a, b])
        m[q] = r
    return m, al, cov
def fetch(fa, m, fo):
    regs = [f"{q}:{a + 1}-{b}" for q, r in m.items() for a, b in r]
    with open(fo, "w") as o: o.write(subprocess.run([ST, "faidx", fa] + regs, capture_output=True, text=True, check=True).stdout)
    return sum(b - a for r in m.values() for a, b in r)
m1, al1, c1 = pieces(p1); m2, al2, c2 = pieces(p2)
log(f"window {C}:{S}-{E}; mm10 bp covered by alignments: first {c1}, second {c2}; pieces first {sum(len(v) for v in m1.values())}, second {sum(len(v) for v in m2.values())}")
if min(c1, c2) < 0.5 * (E - S): sys.exit("FATAL: an assembly covers < 50% of the window")
n1 = fetch(f1, m1, out + ".1.fa"); n2 = fetch(f2, m2, out + ".2.fa"); log(f"bp first {n1}, second {n2}")
if not all(0.5 * (E - S) <= n <= 1.5 * (E - S) for n in (n1, n2)): sys.exit("FATAL: pieces outside 50-150% of the window")
paf = subprocess.run([MM, "-cx", "asm5", "--eqx", "-t", "4", out + ".2.fa", out + ".1.fa"], capture_output=True, text=True, check=True).stdout
open(out + ".paf", "w").write(paf)
cov, mat, alen, ind = collections.defaultdict(list), 0, 0, []
for l in paf.splitlines():
    t = l.split("\t")
    if "tp:A:P" not in t[12:]: continue
    cov[t[0]].append((int(t[2]), int(t[3]))); mat += int(t[9]); alen += int(t[10])
    cg = next(x[5:] for x in t[12:] if x.startswith("cg:Z:"))
    ind += [(op, int(n)) for n, op in re.findall(r"(\d+)([ID])", cg) if int(n) >= 50]
log(f"aligned: identity {mat / alen:.5f} over {alen} bp; indels >= 50 bp: I {sum(1 for o, n in ind if o == 'I')} ({sum(n for o, n in ind if o == 'I')} bp), D {sum(1 for o, n in ind if o == 'D')} ({sum(n for o, n in ind if o == 'D')} bp)")
def mm10(q, a):   # mm10 position of a first-assembly contig coordinate
    for t in al1:
        if t[0] == q and int(t[2]) <= a < int(t[3]): return f"{C}:{int(t[7]) + (a - int(t[2]) if t[4] == '+' else int(t[3]) - a):,}"
    return "."
gaps = []
for l in open(out + ".1.fa"):
    if l[0] != ">": continue
    q, a, b = re.match(r">(.+):(\d+)-(\d+)", l.strip()).groups(); name = l[1:].strip(); a, b = int(a) - 1, int(b); e = 0
    for x, y in sorted(cov[name]) + [(b - a, b - a)]:
        if x - e >= 1000: gaps.append((q, a + e, a + x, mm10(q, a + e)))
        e = max(e, y)
with open(out + ".unaligned.tsv", "w") as o:
    o.write("contig\tstart\tend\tbp\tmm10\n"); [o.write(f"{q}\t{a}\t{b}\t{b - a}\t{p}\n") for q, a, b, p in gaps]
log(f"first-assembly stretches >= 1 kb not aligned to the second: {len(gaps)}, {sum(b - a for _, a, b, _ in gaps)} bp; " + "; ".join(f"{p} {b - a} bp" for q, a, b, p in gaps[:20]))
