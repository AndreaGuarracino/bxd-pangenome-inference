"""The GeneNetwork genotype file with the checked marker positions (user 2026-12-02: write the position found, the GN one kept apart): the Mb of
each marker corrected by gn_marker_positions.py (status corrected_eva or corrected_array) set to the position found; genotypes, names, cM and
every other marker unchanged; rows re-sorted by position within each chromosome if a moved marker changes order. One '#' line records it.
Also the assembly category table for the moved markers: at the position found there is a GATK C57BL/6J vs DBA/2J SNP, so 'B/D SNP' with the
source; the other markers keep their category.
Usage: gn_positions_apply.py <GN geno.txt[.gz]> <gn_marker_positions.tsv> <gn_markers_asm.tsv.gz> <out_geno.txt> <out_asm.tsv>
Checks: every corrected marker found once; only its Mb field changes; the same rows and columns; counts logged.
"""
import csv, gzip, sys, time

GENO, POS, ASM, OUT, OASM = sys.argv[1:6]
log = lambda m: print(f"{time.strftime('%F %T')} {m}", file=sys.stderr, flush=True)
op = lambda p: gzip.open(p, "rt") if p.endswith(".gz") else open(p)
C = {r["marker"]: r for r in csv.DictReader(open(POS), delimiter="\t") if r["status"] in ("corrected_eva", "corrected_array")}
lines = op(GENO).read().split("\n")
if lines[-1] == "":
    lines.pop()
head = [l for l in lines if l.startswith(("#", "@"))]; body = [l for l in lines if not l.startswith(("#", "@"))]
H, R = body[0], [l.split("\t") for l in body[1:]]
seen = 0; moved = []
for r in R:
    c = C.get(r[1])
    if c:
        if r[0] != c["chr"] or int(round(float(r[3]) * 1e6)) != int(c["gn_pos"]):
            sys.exit(f"FATAL: {r[1]} at {r[0]}:{r[3]} in the GN file, {c['chr']}:{c['gn_pos']} in {POS}")
        r[3] = f"{int(c['pos']) / 1e6:.6f}"; seen += 1; moved.append(r[1])
if seen != len(C):
    sys.exit(f"FATAL: corrected markers found {seen}, in {POS} {len(C)}")
order = {c: k for k, c in enumerate(dict.fromkeys(r[0] for r in R))}
S = sorted(R, key=lambda r: (order[r[0]], float(r[3])))
reordered = sum(1 for a, b in zip(R, S) if a is not b)
with open(OUT, "w") as o:
    o.write("\n".join(head + [f"# positions-20261202: {seen} marker positions set to the position found (EVA or MUGA-family array probe on a GATK C57BL/6J vs DBA/2J SNP; scripts/gn_marker_positions.py), the GN position in fixed/gn_marker_positions.tsv", H] + ["\t".join(r) for r in S]) + "\n")
n = 0
with gzip.open(ASM, "rt") as f, open(OASM, "w") as o:
    for l in f:
        x = l.rstrip("\n").split("\t")
        if x[0] in C:
            c = C[x[0]]; x[2] = c["pos"]
            x[3] = f"B/D SNP: position found by {'EVA' if c['status'] == 'corrected_eva' else 'array probe ' + c['array_marker'].split(':')[0]}, a GATK founder SNP"
            n += 1
        o.write("\t".join(x) + "\n")
if n != seen:
    sys.exit(f"FATAL: {n} moved markers in {ASM}, {seen} moved")
log(f"markers {len(R)}; positions set {seen}; rows whose order changed {reordered}; assembly categories set {n}; wrote {OUT}, {OASM}")
