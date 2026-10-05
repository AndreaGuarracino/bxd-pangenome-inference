"""-logP of each cis-eQTL after flipping one strain B<->D at the peak marker, every strain, one GEMMA run per probe set.

The 74 flipped copies of the peak marker go to GEMMA as extra SNP rows beside the unflipped one, which must match the scan.
Usage: flipall.py <scan_dir> <expr.txt> <best.tsv> <min_logp> <out.tsv>
"""
import math, os, subprocess, sys, tempfile
import builtins as _b, gzip as _gz
open = lambda p, m="r", **k: _gz.open(p, m if "b" in m else m.replace("r", "rt").replace("w", "wt"), **k) if str(p).endswith(".gz") else _b.open(p, m, **k)   # .gz read and written transparently

D, EXPR, BEST, MIN, OUT = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4]), sys.argv[5]
GEMMA = "/lustre/isaac24/proj/UTHSC0007/guarracino/condatools/gemma/0.98.5/bin/gemma"
W = tempfile.mkdtemp(dir=os.environ.get("TMPDIR", "/tmp"))
samples = [l.strip() for l in open(f"{D}/samples.txt")]
geno = {l.split(",", 1)[0]: l.rstrip("\n").split(",") for l in open(f"{D}/geno.txt")}
chrom = {l.split(",")[0]: l.rstrip("\n").split(",")[2] for l in open(f"{D}/snps.txt")}
eh, E = None, {}
for l in open(EXPR):
    if l.startswith("ProbeSet"):
        eh = l.rstrip("\n").split("\t")
    elif eh:
        f = l.rstrip("\n").split("\t")
        if len(f) == len(eh):
            E[f[0]] = dict(zip(eh, f))
todo = []
for l in open(BEST):
    p, v, m, _ = l.rstrip("\n").split("\t")
    if v != "NA" and float(v) >= MIN:
        todo.append((p, float(v), m))
print(f"{D}: probe sets with cis -logP >= {MIN}: {len(todo)}, strains {len(samples)}", file=sys.stderr)
if not todo:
    sys.exit("FATAL: nothing to do")
out = open(OUT, "w")
out.write("probe\tmarker\tlogp\tstrain\tfrom\tlogp_flip\n")
nrow = nna = 0
for k, (pr, v0, m) in enumerate(todo):
    with open(f"{W}/ph.txt", "w") as o:
        o.writelines((E[pr][s] if E[pr][s] not in ("", "x") else "NA") + "\n" for s in samples)
    row, rows = geno[m], [",".join(geno[m])]
    for i, s in enumerate(samples):
        if row[3 + i] in ("0", "2") and E[pr][s] not in ("", "x"):
            r2 = list(row); r2[0] = f"flip{i}"; r2[3 + i] = "2" if row[3 + i] == "0" else "0"
            rows.append(",".join(r2))
    open(f"{W}/g.txt", "w").write("\n".join(rows) + "\n")
    r = subprocess.run([GEMMA, "-g", f"{W}/g.txt", "-p", f"{W}/ph.txt", "-k", f"{D}/K{chrom[m]}.cXX.txt",
                        "-lmm", "2", "-maf", "0.01", "-outdir", W, "-o", "f"], capture_output=True, text=True)
    if r.returncode:
        sys.exit(f"FATAL: gemma {pr}: {r.stderr[-300:]}")
    res = {}
    for l in open(f"{W}/f.assoc.txt").read().splitlines()[1:]:
        f = l.split("\t")
        p = float(f[-1])
        res[f[1]] = -math.log10(p) if p > 0 and math.isfinite(p) else None
    if res.get(m) is None or abs(res[m] - v0) > 0.01:
        sys.exit(f"FATAL: {pr} {m}: unflipped -logP {res.get(m)} differs from the scan's {v0}")
    if len(res) != len(rows):
        sys.exit(f"FATAL: {pr}: GEMMA returned {len(res)} of {len(rows)} rows")
    for i, s in enumerate(samples):
        if f"flip{i}" in res:
            x = res[f"flip{i}"]
            nna += x is None
            nrow += 1
            out.write(f"{pr}\t{m}\t{v0:.4f}\t{s}\t{'B' if row[3 + i] == '0' else 'D'}\t{'NA' if x is None else f'{x:.4f}'}\n")
    if k % 200 == 0:
        print(f"{k + 1}/{len(todo)} {pr}: {len(rows) - 1} flips", file=sys.stderr)
out.close()
print(f"done {len(todo)} probe sets, {nrow} flips, NA {nna}", file=sys.stderr)
