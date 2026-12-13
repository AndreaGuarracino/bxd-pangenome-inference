#!/usr/bin/env python3
# For markers whose mm10 base differs from the GRCm39 base at the lifted position: count BC-BXD parental reads (mm10 BAMs) that show the mm10 base, the GRCm39 base, or another base.
# Prints counts only. Known answer: the pileup parser on a planted string must give fixed counts.
# Usage: base_reads.py <base_diff.tsv: id mm10_chrom mm10_pos mm39_chrom mm39_pos strand diffs> <samtools> <mm10.fa.gz> <mm39.fa.gz> <bam dir> <id:strain ...>
import sys, re, subprocess, collections
def bases(s):  # mpileup read-base string -> list of read bases (indels and markers removed)
    s = re.sub(r"\^.", "", s).replace("$", ""); out = []; i = 0
    while i < len(s):
        if s[i] in "+-":
            m = re.match(r"[+-](\d+)", s[i:]); i += len(m.group(0)) + int(m.group(1)); continue
        out.append(s[i].upper()); i += 1
    return out
if collections.Counter(bases("^]AAc$+2GTa-1Nt*")) != collections.Counter("AACAT*"): sys.exit(f"FATAL: parser known answer {bases('^]AAc$+2GTa-1Nt*')}")
f, ST, F10, F39, BD = sys.argv[1:6]; S = [x.split(":", 1) for x in sys.argv[6:]]
ref = lambda fa, r: subprocess.run([ST, "faidx", fa, r], capture_output=True, text=True, check=True).stdout.split("\n", 1)[1].replace("\n", "").upper()
print("id\tmm10\tGRCm39\tstrain\tsample\treads_mm10_base\treads_GRCm39_base\treads_other")
for l in open(f):
    i, c, p, c39, p39, sd, nd = l.rstrip("\n").split("\t")
    b10, b39 = ref(F10, f"{c}:{p}-{p}"), ref(F39, f"{c39}:{p39}-{p39}")
    if sd == "-": b39 = b39.translate(str.maketrans("ACGT", "TGCA"))
    if b10 == b39: sys.exit(f"FATAL: {i} has the same base in both references")
    for sid, strain in S:
        o = subprocess.run([ST, "mpileup", "-Q", "20", "-q", "20", "-r", f"{c}:{p}-{p}", f"{BD}/{sid}/sample.bwa.sort.bam"], capture_output=True, text=True, check=True).stdout.split("\t")
        r = bases(o[4]) if len(o) > 4 else []; n = collections.Counter(r)
        print(f"{i}\t{c}:{p}\t{c39}:{p39}\t{strain}\t{sid}\t{n[b10]}\t{n[b39]}\t{len(r) - n[b10] - n[b39]}")
