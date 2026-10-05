"""GEMMA LMM with LOCO kinship, as GeneNetwork runs it, on any genotype source.

source: geno:<file.geno>  or  seg:<dir>:<src>:<method> (genotype read at each marker of <markers.geno>)
cis: markers within 1 Mb of each probe set; all: every marker (control).
Usage: scan.py <source> <markers.geno> <expr.txt> <traits.json> <out_dir> <cis|all> [probe,...|@probes.txt|-] [strains.txt]
strains.txt restricts the scan to those strains (GeneNetwork names), so sources compare on the same animals.
"""
import bisect, glob, json, math, os, subprocess, sys
from collections import defaultdict
import builtins as _b, gzip as _gz
open = lambda p, m="r", **k: _gz.open(p, m if "b" in m else m.replace("r", "rt").replace("w", "wt"), **k) if str(p).endswith(".gz") else _b.open(p, m, **k)   # .gz read and written transparently

SRC, MK, EXPR, TRAITS, OUT, MODE = sys.argv[1:7]
ONLY = None if len(sys.argv) <= 7 or sys.argv[7] == "-" else {l.strip() for l in open(sys.argv[7][1:])} if sys.argv[7].startswith("@") else set(sys.argv[7].split(","))
KEEP = {l.strip() for l in open(sys.argv[8])} if len(sys.argv) > 8 else None
GEMMA = "/lustre/isaac24/proj/UTHSC0007/guarracino/condatools/gemma/0.98.5/bin/gemma"
CODE = {"B": "0", "D": "2", "H": "1"}          # dosage of the D allele
os.makedirs(OUT, exist_ok=True)


def read_geno(p):
    hdr, rows = None, []
    for l in open(p):
        if l[0] in "#@" or not l.strip():
            continue
        f = l.rstrip("\n").split("\t")
        if hdr is None:
            hdr = f
        else:
            rows.append(f)
    return hdr, rows


# markers and genotypes, strain names as GeneNetwork writes them
mh, mrows = read_geno(MK)
markers = [(f[1], f[0], int(round(float(f[3]) * 1e6))) for f in mrows]
G = {}
if SRC.startswith("geno:"):
    h, rows = read_geno(SRC[5:])
    by = {f[1]: f for f in rows}
    for j, s in enumerate(h):
        if j >= 4 and not s.endswith("F1"):
            G[s] = [CODE.get(by[m][j], "NA") if m in by else "NA" for m, _, _ in markers]
else:
    _, d, src, meth = SRC.split(":")
    for fn in glob.glob(f"{d}/{src}.*.seg.tsv"):
        st = os.path.basename(fn).split(".")[1]
        if "Cep290" in st:
            continue
        seg = defaultdict(list)
        for l in open(fn):
            m, c, a, b, v = l.rstrip("\n").split("\t")
            if m == meth:
                seg[c].append((int(a), int(b), v))
        idx = {c: (sorted(L), [x[0] for x in sorted(L)]) for c, L in seg.items()}
        g = []
        for _, c, p in markers:
            L, starts = idx.get("chr" + c, ([], []))
            k = bisect.bisect_right(starts, p) - 1
            g.append(CODE[L[k][2]] if k >= 0 and L[k][1] >= p else "NA")
        G[st.split("_")[0]] = g
if not G:
    sys.exit(f"FATAL: no strains from {SRC}")

# expression: strains with genotypes, GeneNetwork column names
eh, E = None, {}
for l in open(EXPR, errors="replace"):        # descriptions carry latin-1 bytes; never read
    if l.startswith("ProbeSet"):
        eh = l.rstrip("\n").split("\t")
    elif eh:
        f = l.rstrip("\n").split("\t")
        if len(f) == len(eh):
            E[f[0]] = dict(zip(eh, f))
samples = [s for s in eh[14:] if s in G and (KEEP is None or s in KEEP)]
if KEEP is not None and len(samples) != len(KEEP & set(eh[14:])):
    sys.exit(f"FATAL: {len(KEEP & set(eh[14:]))} listed strains have expression, only {len(samples)} have genotypes in {SRC}")
if len(samples) < 12:                        # 5 B + 5 D + the voting strain, and a margin
    sys.exit(f"FATAL: {len(samples)} strains shared by expression and {SRC}")
pos = {t["Name"]: (str(t["Chr"]), int(t["Mb"] * 1e6)) for t in json.load(open(TRAITS))
       if t.get("Mb") and str(t.get("Chr")) not in ("Un", "UN", "M", "Y", "None")}
probes = [p for p in E if p in pos and (ONLY is None or p in ONLY)]
print(f"{SRC}: strains {len(G)}, with expression {len(samples)}, markers {len(markers)}, probe sets {len(probes)}", file=sys.stderr)
if not probes:
    sys.exit("FATAL: no probe set with an mm10 position")

# BIMBAM files and LOCO kinships, one per chromosome
with open(f"{OUT}/geno.txt", "w") as o:
    for i, (m, c, p) in enumerate(markers):
        o.write(f"{m},D,B," + ",".join(G[s][i] for s in samples) + "\n")
GL = {l.split(",", 1)[0]: l for l in open(f"{OUT}/geno.txt")}
with open(f"{OUT}/snps.txt", "w") as o:
    o.writelines(f"{m},{p},{c}\n" for m, c, p in markers)
with open(f"{OUT}/samples.txt", "w") as o:
    o.writelines(s + "\n" for s in samples)
chroms = sorted({c for _, c, _ in markers})
# GEMMA's own SNP filters: missing <= 5%, maf >= 0.01
def ok(i):
    v = [int(G[s][i]) for s in samples if G[s][i] != "NA"]
    if len(v) < 0.95 * len(samples):
        return False
    f = sum(v) / (2 * len(v))
    return min(f, 1 - f) >= 0.01
usable = {m for i, (m, _, _) in enumerate(markers) if ok(i)}
print(f"markers passing GEMMA filters {len(usable)} of {len(markers)}", file=sys.stderr)


def gemma(args, tag, fatal=True):
    r = subprocess.run([GEMMA] + args + ["-outdir", OUT, "-o", tag], capture_output=True, text=True)
    if r.returncode and fatal:
        sys.exit(f"FATAL: gemma {tag}: {r.stderr[-400:]}")
    return r.returncode == 0


for c in chroms:
    with open(f"{OUT}/not{c}.txt", "w") as o:
        o.writelines(m + "\n" for m, cc, _ in markers if cc != c)
    with open(f"{OUT}/on{c}.txt", "w") as o:
        o.writelines(m + "\n" for m, cc, _ in markers if cc == c)
    with open(f"{OUT}/ph0.txt", "w") as o:
        o.writelines("1\n" for _ in samples)
    gemma(["-g", f"{OUT}/geno.txt", "-p", f"{OUT}/ph0.txt", "-a", f"{OUT}/snps.txt",
           "-snps", f"{OUT}/not{c}.txt", "-gk", "1"], f"K{c}")

# one LMM per probe set, on its own chromosome's markers
res = open(f"{OUT}/scan.tsv", "w")
res.write("probe\tchr\tmb\tmarker\tmarker_chr\tmarker_mb\tp_lrt\tminus_log10_p\n")
done, untested, nan_rows, failed = 0, [], 0, []
for pr in probes:
    c, p = pos[pr]
    keep = {m for m, cc, pp in markers if m in usable and (MODE == "all" or (cc == c and abs(pp - p) <= 1_000_000))}
    if not keep:
        untested.append(pr)
        continue
    with open(f"{OUT}/ph.txt", "w") as o:
        o.writelines((E[pr][s] if E[pr][s] not in ("", "x") else "NA") + "\n" for s in samples)
    for cc in (chroms if MODE == "all" else [c]):
        ks = [m for m, c2, _ in markers if c2 == cc and m in keep]
        if not ks:
            continue
        # only this probe set's markers: GEMMA reads a small file, not 21,056 lines
        with open(f"{OUT}/sub.txt", "w") as o:
            o.writelines(GL[m] for m in ks)
        if not gemma(["-g", f"{OUT}/sub.txt", "-p", f"{OUT}/ph.txt", "-a", f"{OUT}/snps.txt",
                      "-k", f"{OUT}/K{cc}.cXX.txt", "-lmm", "2", "-maf", "0.01"], "a", fatal=False):
            failed.append(pr)                     # GEMMA error on this phenotype: counted, listed, not scanned
            print(f"gemma failed on {pr}", file=sys.stderr)
            break
        for l in open(f"{OUT}/a.assoc.txt"):
            f = l.split("\t")
            if f[0] == "chr":
                continue
            pw = float(f[-1])
            # nan: GEMMA could not test the marker; never a signal
            if math.isnan(pw) or pw <= 0:
                nan_rows += 1
                res.write(f"{pr}\t{c}\t{p/1e6:.6f}\t{f[1]}\t{f[0]}\t{int(f[2])/1e6:.6f}\tNA\tNA\n")
                continue
            res.write(f"{pr}\t{c}\t{p/1e6:.6f}\t{f[1]}\t{f[0]}\t{int(f[2])/1e6:.6f}\t{pw:.6g}\t{-math.log10(pw)}\n")
    done += not failed or failed[-1] != pr
res.close()
with open(f"{OUT}/untested.txt", "w") as o:
    o.writelines(p + "\n" for p in untested)
with open(f"{OUT}/failed.txt", "w") as o:
    o.writelines(p + "\n" for p in failed)
if done == 0 or done + len(untested) + len(failed) != len(probes) or len(failed) > 0.01 * len(probes):
    sys.exit(f"FATAL: scanned {done}, untested {len(untested)}, probe sets {len(probes)}")
print(f"scanned {done} probe sets, untested {len(untested)} (no marker within 1 Mb passes the filters), marker tests GEMMA returned nan {nan_rows}, probe sets GEMMA failed on {len(failed)}", file=sys.stderr)
