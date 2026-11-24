"""Segments B/D/H per strain from the GATK joint calls of the 10x BAMs aligned to mm10 (Ashbrook, April 2022, VQSR PASS).

Input: sites.chr*.tsv.gz, biallelic SNPs where both C57BL/6J samples are 0/0 and both DBA/2J samples 1/1 (B = mm10 allele).
Per strain, SNPs in WIN bp windows: B or D when >= MINF of its homozygous calls agree, H when >= MINF of its calls are 0/1,
U otherwise or with fewer than MINN calls; equal neighbours merge, U windows break runs (no guessing), segments span first to last SNP.
Sample to strain: the part before the first '_' after the 4512-JFI id, leading zeros dropped, written under the k-mer
directory name of that strain when names.txt has one; the Tlr4 congenic is dropped, the Cep290 congenic kept by name.
Library 4512-JFI-0457 is labelled BXD151 in the BAMs but is BXD128a (BXD_extracted/BXD128a_RwwJ; 0.9994 with GeneNetwork BXD128a).
Check: per strain, agreement with GeneNetwork at every marker where both call B or D; FATAL when the median is < 0.95.
Usage: gatk_seg.py <sites_dir> <geno.txt> <win_bp> <min_calls> <min_frac> <out_dir> <names.txt>
Mode ad: gatk_seg.py ad <sites_dir> <win_bp> <names.txt> <out.tsv>: from ad.chr*.tsv.gz (AD at the same founder SNPs), per strain and
window the SNPs with reads, the reads with the B (mm10) allele and with the D allele. Checks: every AD field is ref,alt or missing.
"""
import glob, gzip, os, re, statistics as st, sys
from collections import defaultdict
import builtins as _b, gzip as _gz
open = lambda p, m="r", **k: _gz.open(p, m if "b" in m else m.replace("r", "rt").replace("w", "wt"), **k) if str(p).endswith(".gz") else _b.open(p, m, **k)   # .gz read and written transparently
AD = sys.argv[1] == "ad"
if AD:
    SD, WIN, NM, OUT = sys.argv[2], int(sys.argv[3]), sys.argv[4], sys.argv[5]
else:
    SD, G, WIN, MINN, MINF, OD, NM = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5]), sys.argv[6], sys.argv[7]
    os.makedirs(OD, exist_ok=True)
NAME = {}                                         # truth name -> k-mer directory name
for l in open(NM):
    n = l.strip()
    NAME["BXD24_Cep290" if "Cep290" in n else re.sub(r"^BXD0*", "BXD", n.split("_")[0])] = n
METH = f"gatk_w{WIN // 1000}k"


def strain_of(s):
    n = re.sub(r"^4512-JFI-\d+_", "", s).replace("_phased_possorted_bam", "")
    if "Tlr4" in n or n.startswith(("C57BL", "DBA")):
        return None
    if "Cep290" in n:
        return "BXD24_Cep290"
    return "BXD128a" if s.startswith("4512-JFI-0457_") else re.sub(r"^BXD0*", "BXD", n.split("_")[0])


if AD:
    with open(OUT, "w") as o:
        o.write("strain\tchr\tstart\tsnps\tb_reads\td_reads\n")
        for fn in sorted(glob.glob(f"{SD}/ad.chr*.tsv.gz")):
            W, n = defaultdict(lambda: [0, 0, 0]), 0   # (strain, window) -> SNPs with reads, B reads, D reads
            with gzip.open(fn, "rt") as f:
                hdr = f.readline().rstrip("\n").split("\t")
                cols = [(j + 2, s) for j, s in enumerate(strain_of(x) for x in hdr[2:]) if s]
                for l in f:
                    r = l.rstrip("\n").split("\t")
                    w, n = int(r[1]) // WIN, n + 1
                    for j, s in cols:
                        if r[j] in (".", ".,."):
                            continue
                        a, b = r[j].split(",")
                        if int(a) + int(b):
                            v = W[(s, w)]; v[0] += 1; v[1] += int(a); v[2] += int(b)
            c = r[0]
            o.writelines(f"{NAME.get(s, s)}\t{c}\t{w * WIN}\t{k}\t{a}\t{b}\n" for (s, w), (k, a, b) in sorted(W.items()))
            print(f"{fn}: SNPs {n}, strains {len(cols)}, strain x window {len(W)}, B reads {sum(v[1] for v in W.values())}, D reads {sum(v[2] for v in W.values())}", file=sys.stderr)
    raise SystemExit(0)
segs = defaultdict(list)                          # strain -> (chr, start, end, call)
names = None
for fn in sorted(glob.glob(f"{SD}/sites.chr*.tsv.gz")):
    W = defaultdict(lambda: defaultdict(lambda: [0, 0, 0, 0, 0]))   # strain -> window -> nB, nD, nH, first, last
    n = 0
    with gzip.open(fn, "rt") as f:
        hdr = f.readline().rstrip("\n").split("\t")
        S = [strain_of(x) for x in hdr[2:]]
        cols = [(j + 2, s) for j, s in enumerate(S) if s]
        if names is None:
            names = [s for _, s in cols]
            if len(set(names)) != len(names):
                sys.exit(f"FATAL: duplicate strain names {sorted(x for x in names if names.count(x) > 1)}")
            print(f"samples {len(hdr) - 2}, strains {len(names)}, dropped {[x for x, s in zip(hdr[2:], S) if not s]}", file=sys.stderr)
        elif [s for _, s in cols] != names:
            sys.exit(f"FATAL: {fn} has other samples")
        for l in f:
            r = l.rstrip("\n").split("\t")
            c, p = r[0], int(r[1])
            w = p // WIN
            n += 1
            for j, s in cols:
                g = r[j].replace("|", "/")
                k = {"0/0": 0, "1/1": 1, "0/1": 2}.get(g)
                if k is None:
                    continue
                v = W[s][w]
                v[k] += 1
                v[3] = v[3] or p
                v[4] = p
    print(f"{fn}: {n} SNPs", file=sys.stderr)
    for s in names:
        for w in sorted(W[s]):
            nb, nd, nh, a, b = W[s][w]
            tot, hom = nb + nd + nh, nb + nd
            call = "U"
            if tot >= MINN:
                call = "H" if nh >= MINF * tot else "B" if hom and nb >= MINF * hom else "D" if hom and nd >= MINF * hom else "U"
            L = segs[s]
            if L and L[-1][0] == c and L[-1][3] == call:
                L[-1][2] = b
            else:
                L.append([c, a, b, call])
# write, check no overlap
for s, L in segs.items():
    for x, y in zip(L, L[1:]):
        if x[0] == y[0] and y[1] <= x[2]:
            sys.exit(f"FATAL: {s} overlapping segments {x} {y}")
    with open(f"{OD}/gatk.{NAME.get(s, s)}.seg.tsv", "w") as o:
        o.write("method\tchr\tstart\tend\tcall\n")
        o.writelines(f"{METH}\t{c}\t{a}\t{b}\t{v}\n" for c, a, b, v in L if v != "U")
# agreement with GeneNetwork
hdr, mk = None, []
for l in open(G):
    if l[0] in "#@" or not l.strip():
        continue
    f = l.rstrip("\n").split("\t")
    if hdr is None:
        hdr = f
    else:
        mk.append(f)
agree = {}
for s, L in segs.items():
    if s not in hdr:
        continue
    j, ok, n = hdr.index(s), 0, 0
    D = defaultdict(list)
    for c, a, b, v in L:
        D[c].append((a, b, v))
    for m in mk:
        g, p = m[j], int(round(float(m[3]) * 1e6))
        v = next((v for a, b, v in D.get("chr" + m[0], []) if a <= p <= b), "U")
        if g in "BD" and v in "BD":
            n += 1
            ok += g == v
    agree[s] = (ok / max(n, 1), n)
called = {s: sum(b - a for _, a, b, v in L if v != "U") for s, L in segs.items()}
print(f"strains {len(segs)}, in GeneNetwork {len(agree)}; called bp median {st.median(called.values()):.0f}", file=sys.stderr)
for s, (a, n) in sorted(agree.items(), key=lambda x: x[1][0])[:8]:
    print(f"  lowest agreement {s:8s} {a:.4f} over {n} markers", file=sys.stderr)
med = st.median(a for a, _ in agree.values())
print(f"median agreement with GeneNetwork {med:.4f}", file=sys.stderr)
if med < 0.95:
    sys.exit("FATAL: median agreement with GeneNetwork < 0.95")
