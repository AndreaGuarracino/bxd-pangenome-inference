"""Test a proposed genotype correction: flip one strain B<->D over a region, rescan every cis gene the region touches.

Region: candidate start-FLANK to end+FLANK Mb. A gene is touched when one of its usable cis markers (within 1 Mb, scan.py filters)
is flipped. Before and after are the best cis -logP over the same markers, original and flipped rows in one GEMMA run.
Genes named in the candidate's disagreeing_genes are "used" (chosen by expression, gain by construction); the rest are "independent".
Usage: corrtest.py <scan_dir> <expr.txt> <traits.json> <best.tsv> <cand.tsv> <min_logp> <flank_mb> <out.tsv> [i/n]
"""
import csv, json, math, os, subprocess, sys, tempfile
from collections import defaultdict
import builtins as _b, gzip as _gz
open = lambda p, m="r", **k: _gz.open(p, m if "b" in m else m.replace("r", "rt").replace("w", "wt"), **k) if str(p).endswith(".gz") else _b.open(p, m, **k)   # .gz read and written transparently

D, EXPR, TRAITS, BEST, CAND, MINP, FL, OUT = sys.argv[1:9]
MINP, FL = float(MINP), float(FL)
I, N = map(int, sys.argv[9].split("/")) if len(sys.argv) > 9 else (1, 1)
GEMMA = "/lustre/isaac24/proj/UTHSC0007/guarracino/condatools/gemma/0.98.5/bin/gemma"
W = tempfile.mkdtemp(dir=os.environ.get("TMPDIR", "/tmp"))
samples = [l.strip() for l in open(f"{D}/samples.txt")]
geno = {l.split(",", 1)[0]: l.rstrip("\n").split(",") for l in open(f"{D}/geno.txt")}
snps = [l.rstrip("\n").split(",") for l in open(f"{D}/snps.txt")]
bychr = defaultdict(list)
for m, p, c in snps:
    bychr[c].append((int(p), m))


def usable(m):                                   # scan.py filters: missing <= 5%, maf >= 0.01
    v = [int(x) for x in geno[m][3:] if x != "NA"]
    if len(v) < 0.95 * len(samples):
        return False
    f = sum(v) / (2 * len(v))
    return min(f, 1 - f) >= 0.01


use = {m for m in geno if usable(m)}
T = {t["Name"]: t for t in json.load(open(TRAITS))}
best = {}
for l in open(BEST):
    p, v, m, _ = l.rstrip("\n").split("\t")
    if v != "NA" and float(v) >= MINP and p in T:
        best[p] = float(v)
genes = defaultdict(list)                         # chr -> (bp, probe)
for p in best:
    genes[str(T[p]["Chr"])].append((int(T[p]["Mb"] * 1e6), p))
eh, E = None, {}
for l in open(EXPR):
    if l.startswith("ProbeSet"):
        eh = l.rstrip("\n").split("\t")
    elif eh:
        f = l.rstrip("\n").split("\t")
        if len(f) == len(eh) and f[0] in best:
            E[f[0]] = dict(zip(eh, f))
cands = list(csv.DictReader(open(CAND), delimiter="\t"))
mine = [c for j, c in enumerate(cands) if j % N == I - 1]
print(f"{D}: samples {len(samples)}, usable markers {len(use)}, cis genes -logP >= {MINP:g}: {len(best)}; candidates {len(cands)}, this chunk {len(mine)}", file=sys.stderr)


def run(rows, pr, c):
    with open(f"{W}/ph.txt", "w") as o:
        o.writelines((E[pr][s] if E[pr].get(s) not in ("", "x", None) else "NA") + "\n" for s in samples)
    open(f"{W}/g.txt", "w").write("\n".join(rows) + "\n")
    r = subprocess.run([GEMMA, "-g", f"{W}/g.txt", "-p", f"{W}/ph.txt", "-k", f"{D}/K{c}.cXX.txt", "-lmm", "2", "-maf", "0.01",
                        "-outdir", W, "-o", "t"], capture_output=True, text=True)
    if r.returncode:
        sys.exit(f"FATAL: gemma {pr}: {r.stderr[-300:]}")
    out = {}
    for l in open(f"{W}/t.assoc.txt").read().splitlines()[1:]:
        f = l.split("\t")
        p = float(f[-1])
        out[f[1]] = -math.log10(p) if p > 0 and math.isfinite(p) else None
    return out


o = open(OUT, "w")
o.write("cand\tstrain\tchr\tstart_mb\tend_mb\tregion_a\tregion_b\tflipped\tprobe\tsymbol\tgene_mb\trole\tbefore\tafter\tdelta\n")
nskip = ntest = 0
for c in mine:
    cid, q, ch = f"{c['strain']}:{c['chr']}:{c['start_mb']}", c["strain"], c["chr"]
    a, b = float(c["start_mb"]) - FL, float(c["end_mb"]) + FL
    if q not in samples:
        nskip += 1
        o.write(f"{cid}\t{q}\t{ch}\t{c['start_mb']}\t{c['end_mb']}\t{a:.3f}\t{b:.3f}\t0\t\t\t\tno_genotypes\t\t\t\n")
        continue
    j = 3 + samples.index(q)
    flip = {m for p, m in bychr[ch] if a * 1e6 <= p <= b * 1e6 and geno[m][j] in ("0", "2")}
    used = set(c["disagreeing_genes"].split(","))
    ntouch = 0
    for gp, pr in sorted(genes[ch]):
        cis = [m for p, m in bychr[ch] if abs(p - gp) <= 1_000_000 and m in use]
        fm = [m for m in cis if m in flip]
        if not fm or pr not in E:
            continue
        rows = [",".join(geno[m]) for m in cis]
        for m in fm:
            r = list(geno[m]); r[0] = "f:" + m; r[j] = "2" if r[j] == "0" else "0"
            rows.append(",".join(r))
        res = run(rows, pr, ch)
        bef = [res.get(m) for m in cis]
        aft = [res.get("f:" + m) if m in flip else res.get(m) for m in cis]
        bef = max((x for x in bef if x is not None), default=None)
        aft = max((x for x in aft if x is not None), default=None)
        if bef is None or aft is None:
            continue
        if abs(bef - best[pr]) > 0.01:
            sys.exit(f"FATAL: {pr}: recomputed cis -logP {bef:.4f} differs from the scan's {best[pr]:.4f}")
        sym = T[pr]["Symbol"]
        o.write(f"{cid}\t{q}\t{ch}\t{c['start_mb']}\t{c['end_mb']}\t{a:.3f}\t{b:.3f}\t{len(flip)}\t{pr}\t{sym}\t{gp / 1e6:.3f}\t"
                f"{'used' if sym in used else 'independent'}\t{bef:.4f}\t{aft:.4f}\t{aft - bef:.4f}\n")
        ntouch += 1
    ntest += 1
    if ntouch == 0:
        o.write(f"{cid}\t{q}\t{ch}\t{c['start_mb']}\t{c['end_mb']}\t{a:.3f}\t{b:.3f}\t{len(flip)}\t\t\t\tno_gene_touched\t\t\t\n")
    o.flush()
o.close()
print(f"done: candidates tested {ntest}, no genotypes {nskip}", file=sys.stderr)
