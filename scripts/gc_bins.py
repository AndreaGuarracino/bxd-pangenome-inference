"""GC fraction per 1 Mb bin of a genome fasta: (G + C) / (A + C + G + T), N and other letters left out.

Usage: gc_bins.py <genome.fa> <out.tsv> [chr1,chr2,...]   (out: chr, bin start Mb, ACGT bases, GC fraction)
Checks: every listed chromosome found; ACGT plus other letters add up to the chromosome length in the .fai.
"""
import sys

FA, OUT = sys.argv[1:3]
WANT = set(sys.argv[3].split(",")) if len(sys.argv) > 3 else None
L = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(FA + ".fai")}
out, seen = [], set()


def flush(c, seq):
    s = "".join(seq).upper()
    if len(s) != L[c]:
        sys.exit(f"FATAL: {c} length {len(s)} != {L[c]} in .fai")
    for k in range(0, len(s), 1_000_000):
        w = s[k:k + 1_000_000]
        gc, at = w.count("G") + w.count("C"), w.count("A") + w.count("T")
        out.append((c, k // 1_000_000, gc + at, round(gc / (gc + at), 4) if gc + at else ""))
    seen.add(c)
    print(f"{c}: {len(s)} bp, {len(s) // 1_000_000 + 1} bins", file=sys.stderr)


c, seq = None, []
for l in open(FA):
    if l[0] == ">":
        if c and (WANT is None or c in WANT):
            flush(c, seq)
        c, seq = l[1:].split()[0], []
    elif WANT is None or c in WANT:
        seq.append(l.strip())
if c and (WANT is None or c in WANT):
    flush(c, seq)
if WANT and WANT - seen:
    sys.exit(f"FATAL: not in {FA}: {sorted(WANT - seen)}")
with open(OUT, "w") as o:
    o.write("chr\tbin_mb\tacgt\tgc\n")
    o.writelines("\t".join(map(str, r)) + "\n" for r in out)
print(f"bins {len(out)}; wrote {OUT}", file=sys.stderr)
