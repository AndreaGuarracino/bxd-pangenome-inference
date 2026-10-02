"""Greedy genotype flips that raise a cis-eQTL's -logP, one strain at a time.

For each probe set, strongest first, at its best cis marker: flip each strain
B<->D, keep the flip with the largest gain, repeat up to MAX_STEPS times.
Every step is written, gain included, so a threshold can be chosen afterwards.
Usage: flip.py <scan_dir> <expr.txt> <traits.json> <min_logp> <out.tsv>
"""
import json, math, os, subprocess, sys, tempfile

D, EXPR, TRAITS, MIN, OUT = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4]), sys.argv[5]
GEMMA = "/lustre/isaac24/proj/UTHSC0007/guarracino/condatools/gemma/0.98.5/bin/gemma"
MAX_STEPS = 5
W = tempfile.mkdtemp(dir=os.environ.get("TMPDIR", "/tmp"))

samples = [l.strip() for l in open(f"{D}/samples.txt")]
geno = {l.split(",", 1)[0]: l.rstrip("\n").split(",") for l in open(f"{D}/geno.txt")}
T = {t["Name"]: t for t in json.load(open(TRAITS))}
eh, E = None, {}
for l in open(EXPR):
    if l.startswith("ProbeSet"):
        eh = l.rstrip("\n").split("\t")
    elif eh:
        f = l.rstrip("\n").split("\t")
        if len(f) == len(eh):
            E[f[0]] = dict(zip(eh, f))

# best cis marker per probe set, from the scan
best = {}
for l in open(f"{D}/scan.tsv"):
    f = l.rstrip("\n").split("\t")
    if f[0] == "probe" or f[7] == "NA":
        continue
    v = float(f[7])
    if not math.isfinite(v):
        sys.exit(f"FATAL: non-finite -logP in {D}/scan.tsv: {l.strip()}")
    if v > best.get(f[0], (0,))[0]:
        best[f[0]] = (v, f[3], f[1])
todo = sorted((p for p in best if best[p][0] >= MIN), key=lambda p: -best[p][0])
print(f"{D}: probe sets with cis -logP >= {MIN}: {len(todo)}", file=sys.stderr)
if not todo:
    sys.exit("FATAL: nothing to do")


def logp(row, chrom):
    open(f"{W}/g.txt", "w").write(",".join(row) + "\n")
    r = subprocess.run([GEMMA, "-g", f"{W}/g.txt", "-p", f"{W}/ph.txt", "-a", f"{D}/snps.txt",
                        "-k", f"{D}/K{chrom}.cXX.txt", "-lmm", "2", "-maf", "0.01", "-outdir", W, "-o", "f"],
                       capture_output=True, text=True)
    if r.returncode:
        sys.exit(f"FATAL: gemma: {r.stderr[-300:]}")
    p = float(open(f"{W}/f.assoc.txt").read().splitlines()[1].split("\t")[-1])
    return -math.log10(p) if p > 0 and math.isfinite(p) else None


out = open(OUT, "w")
out.write("probe\tsymbol\tchr\tmb\tmarker\tlogp\tstep\tstrain\tfrom\tto\tlogp_after\tgain\n")
for pr in todo:
    v0, m, chrom = best[pr]
    t = T[pr]
    with open(f"{W}/ph.txt", "w") as o:
        o.writelines((E[pr][s] if E[pr][s] not in ("", "x") else "NA") + "\n" for s in samples)
    row = list(geno[m])
    base = logp(row, chrom)
    if base is None or abs(base - v0) > 0.01:
        sys.exit(f"FATAL: {pr} {m}: recomputed -logP {base} differs from the scan's {v0}")
    for step in range(1, MAX_STEPS + 1):
        trials = []
        for i, s in enumerate(samples):
            g = row[3 + i]
            if g not in ("0", "2") or E[pr][s] in ("", "x"):
                continue
            r2 = list(row); r2[3 + i] = "2" if g == "0" else "0"
            v = logp(r2, chrom)
            if v is not None:
                trials.append((v - base, s, i, g, v))
        if not trials:
            break
        gain, s, i, g, v = max(trials)
        print(f"{pr} {t['Symbol']} step {step}: {len(trials)} flips tried, best {s} gain {gain:.3f}", file=sys.stderr)
        if gain <= 0:
            break
        out.write(f"{pr}\t{t['Symbol']}\t{t['Chr']}\t{t['Mb']}\t{m}\t{v0:.4f}\t{step}\t{s}\t"
                  f"{'B' if g == '0' else 'D'}\t{'D' if g == '0' else 'B'}\t{v:.4f}\t{gain:.4f}\n")
        row[3 + i] = "2" if g == "0" else "0"
        base = v
    out.flush()
out.close()
print(f"done {len(todo)} probe sets", file=sys.stderr)
