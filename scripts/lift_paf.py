#!/usr/bin/env python3
# Lift positions from one genome to another with UCSC liftOver on a chain made from our own whole-genome alignment (user 2026-12-12: map all of mm10 to all of GRCm39, then liftover).
# PAF: query = source genome (mm10), target = destination (GRCm39), minimap2 -c --eqx; primary alignments (tp:A:P) become chains (t = source, + strand; q = destination, PAF strand).
# Chain blocks: = and X are aligned bases, I (source only) is a gap in t, D (destination only) a gap in q; on - the CIGAR is read backward so t runs forward and q runs on the reverse strand.
# Check 1 (known answer): a planted PAF with a + and a - alignment and an indel must lift 6 test positions through liftOver to hand-computed targets (one falls in the indel, unmapped).
# Check 2: for every lifted marker the 21 bp around it in the source and around the lifted base in the destination (reverse-complemented on -) are compared; the run fails if fewer than 95% are identical (only counts are printed, no sequence).
# Usage: lift_paf.py <paf> <positions.tsv: id chrom pos (1-based)> <source.fa.gz> <destination.fa.gz> <samtools> <liftOver> <out prefix>  -> <out>.chain, <out>.tsv (id src_chrom src_pos status dst_chrom dst_pos context strand)
import sys, re, subprocess, time, collections
log = lambda m: print(f"{time.strftime('%F %T')} {m}", file=sys.stderr, flush=True)
paf, posf, sfa, dfa, ST, LO, out = sys.argv[1:8]
def chains(lines, o):
    k = 0
    for l in lines:
        t = l.rstrip("\n").split("\t")
        if "tp:A:P" not in t[12:]: continue
        ops = [(int(n), op) for n, op in re.findall(r"(\d+)([=XIDM])", next(x[5:] for x in t[12:] if x.startswith("cg:Z:")))]
        qn, ql, qs, qe, sd, tn, tl, ts, te = t[0], int(t[1]), int(t[2]), int(t[3]), t[4], t[5], int(t[6]), int(t[7]), int(t[8])
        if sd == "-": ops = ops[::-1]; ts, te = tl - te, tl - ts
        bl = []; m = dt = dq = 0
        for n, op in ops:
            if op in "=XM":
                if (dt or dq) and m: bl.append(f"{m}\t{dt}\t{dq}"); m = dt = dq = 0
                m += n
            elif op == "I": dt += n
            else: dq += n
        bl.append(str(m)); k += 1
        o.write(f"chain {int(t[9])} {qn} {ql} + {qs} {qe} {tn} {tl} {sd} {ts} {te} {k}\n" + "\n".join(bl) + "\n\n")
    return k
def lift(chain, pos):
    bed = f"{out}.in.bed"
    with open(bed, "w") as o:
        for i, c, p in pos: o.write(f"{c}\t{int(p) - 1}\t{p}\t{i}\n")
    subprocess.run([LO, "-minMatch=1", bed, chain, f"{out}.lifted.bed", f"{out}.unmapped.bed"], check=True)
    r = {l.split("\t")[3].strip(): ("ok", l.split("\t")[0], int(l.split("\t")[2])) for l in open(f"{out}.lifted.bed")}
    why = None
    for l in open(f"{out}.unmapped.bed"):
        if l.startswith("#"): why = l[1:].strip()
        else: r[l.split("\t")[3].strip()] = (why.replace(" ", "_"), ".", ".")
    return r
# check 1: source Q 0-1000 -> T 100-1101 with 5= 2I 10= 3D 983= on +; Q 2000-2100 -> T 5000-5100 on - with 100=
with open(f"{out}.test.chain", "w") as o: chains(["Q\t5000\t0\t1000\t+\tT\t9000\t100\t1101\t998\t1001\t60\ttp:A:P\tcg:Z:5=2I10=3D983=", "Q\t5000\t2000\t2100\t-\tT\t9000\t5000\t5100\t100\t100\t60\ttp:A:P\tcg:Z:100="], o)
want = {"p1": 101, "p6": None, "p8": 106, "p18": 119, "p2001": 5100, "p2100": 5001}
got = {i: (v[2] if v[0] == "ok" else None) for i, v in lift(f"{out}.test.chain", [(f"p{p}", "Q", p) for p in (1, 6, 8, 18, 2001, 2100)]).items()}
if got != want: sys.exit(f"FATAL: known answer failed: {got} != {want}")
log(f"known answer passed: {got}")
with open(f"{out}.chain", "w") as o: n = chains(open(paf), o)
log(f"{out}.chain: {n} chains from the primary alignments of {paf}")
P = [l.rstrip("\n").split("\t") for l in open(posf) if l.strip()]
R = lift(f"{out}.chain", P)
if len(R) != len(P): sys.exit(f"FATAL: {len(P)} markers in, {len(R)} out")
log(f"markers {len(P)}: " + ", ".join(f"{k} {v}" for k, v in sorted(collections.Counter(v[0] for v in R.values()).items())))
rc = str.maketrans("ACGTN", "TGCAN"); ok = [(i, c, int(p)) + R[i][1:] for i, c, p in P if R[i][0] == "ok"]; same = 0; strand = {}
def ctx(fa, reg): return ["".join(x.split("\n")[1:]).upper() for x in subprocess.run([ST, "faidx", fa] + reg, capture_output=True, text=True, check=True).stdout.split(">")[1:]]
for k in range(0, len(ok), 2000):
    b = ok[k:k + 2000]; s = ctx(sfa, [f"{c}:{p - 10}-{p + 10}" for i, c, p, d, q in b]); t = ctx(dfa, [f"{d}:{q - 10}-{q + 10}" for i, c, p, d, q in b])
    for r, x, y in zip(b, s, t):
        strand[r[0]] = "+" if x == y else "-" if x == y.translate(rc)[::-1] else "?"; same += strand[r[0]] != "?"
log(f"lifted markers with an identical 21 bp context (either strand): {same} of {len(ok)}")
if ok and same < 0.95 * len(ok): sys.exit("FATAL: fewer than 95% of lifted markers keep their 21 bp context")
with open(f"{out}.tsv", "w") as o:
    o.write("id\tsrc_chrom\tsrc_pos\tstatus\tdst_chrom\tdst_pos\tcontext_strand\n")
    for i, c, p in P: s, d, q = R[i]; o.write(f"{i}\t{c}\t{p}\t{s}\t{d}\t{q}\t{strand.get(i, '.')}\n")
