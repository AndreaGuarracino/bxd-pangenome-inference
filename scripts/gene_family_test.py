"""Are GN error markers enriched in clustered gene families or segmental duplications? (Rob Williams, call 2026-11-12)

Families by refGene symbol (NM_ transcripts): a cluster is >= 5 genes of one family with gaps <= 0.5 Mb, widened by 50 kb.
Background: every GN marker on chr1-19 and X. Per group of distinct markers: how many fall in a family cluster and in a segdup,
against the background share; exact one-sided binomial p (enrichment) and its complement (depletion).
Usage: gene_family_test.py <truth.txt.gz> <refGene.txt.gz> <annot.json> <gn_small_errors.tsv> <gn_genotype_fixes.tsv> <gn_doubtful_regions.tsv> <out.tsv>
Checks: every group marker is a truth marker; known answer: the MHC (H2) cluster on chr17 and an Olfr cluster exist.
"""
import collections, csv, gzip, json, math, re, sys

TRUTH, GENES, ANNOT, RUNS, FIXES, DOUBT, OUT = sys.argv[1:8]
FAM = {"olfactory receptors": r"^Olfr", "vomeronasal receptors": r"^Vmn[12]r", "trace amine receptors": r"^Taar", "keratins": r"^Krt(\d|ap)",
       "protocadherins": r"^Pcdh[abg]", "MHC (H2)": r"^H2-", "NK complex (Klr)": r"^Klr", "Hox": r"^Hox[a-d]", "immunoglobulins": r"^Ig[hkl][vjdc]",
       "T cell receptors": r"^Tr[abgd][vjc]", "defensins": r"^Def[ab]", "zinc fingers (Zfp)": r"^Zfp\d", "major urinary proteins": r"^Mup\d",
       "serpins A": r"^Serpina", "carboxylesterases": r"^Ces\d", "UDP glucuronosyltransferases": r"^Ugt", "cytochromes P450 2": r"^Cyp2",
       "secretoglobins": r"^Scgb", "speer": r"^Speer"}
CH = [str(c) for c in range(1, 20)] + ["X"]
G = collections.defaultdict(list)
for l in gzip.open(GENES, "rt"):
    x = l.split("\t")
    c = x[2].replace("chr", "")
    if c in CH and x[1].startswith("NM_"):
        for f, rx in FAM.items():
            if re.match(rx, x[12]):
                G[(f, c)].append((int(x[4]), int(x[5]), x[12]))
CL = collections.defaultdict(list)   # chr -> (start, end, family)
for (f, c), L in G.items():
    L.sort(); cur = [L[0]]
    for g in L[1:] + [None]:
        if g and g[0] - cur[-1][1] <= 500000:
            cur.append(g); continue
        if len({x[2] for x in cur}) >= 5:
            CL[c].append((min(x[0] for x in cur) - 50000, max(x[1] for x in cur) + 50000, f))
        cur = [g] if g else []
ncl = sum(map(len, CL.values()))
print(f"family clusters {ncl}, {sum(b - a for v in CL.values() for a, b, _ in v) / 1e6:.1f} Mb: " +
      ", ".join(f"{f} {n}" for f, n in collections.Counter(f for v in CL.values() for _, _, f in v).most_common()), file=sys.stderr)
if not any(f == "MHC (H2)" for _, _, f in CL["17"]) or not any(f == "olfactory receptors" for v in CL.values() for _, _, f in v):
    sys.exit("FATAL: known answer failed: no MHC cluster on chr17 or no Olfr cluster")
SD = {c.replace("chr", ""): v for c, v in json.load(open(ANNOT))["segdup"].items()}
inside = lambda c, p, iv: any(a <= p <= b for a, b, *_ in iv.get(c, []))
pos = {}
for l in gzip.open(TRUTH, "rt"):
    if l[0] in "#@":
        continue
    x = l.split("\t")
    if x[0] in CH:
        pos[x[1]] = (x[0], int(round(float(x[3]) * 1e6)))
pos.pop("Locus", None)
fam = {m: next((f for a, b, f in CL.get(c, []) if a <= p <= b), "") for m, (c, p) in pos.items()}
sd = {m: inside(c, p, SD) for m, (c, p) in pos.items()}
FX = list(csv.DictReader(open(FIXES), delimiter="\t"))
groups = {"doubtful markers (kept as GN says)": {r["marker"] for r in csv.DictReader(open(DOUBT), delimiter="\t")},
          "GN marker errors (fixed)": {r["loci"] for r in FX if r["basis"].startswith("GN marker error")},
          "all fixed markers": {m for r in FX for m in r["loci"].split(",")},
          "markers of the runs left": {m for r in csv.DictReader(open(RUNS), delimiter="\t") for m in r["loci"].split(",")}}
bad = {g: [m for m in M if m not in pos] for g, M in groups.items()}
if any(bad.values()):
    sys.exit(f"FATAL: markers not in the truth: {bad}")


def binom(k, n, p, up=True):
    r = range(k, n + 1) if up else range(0, k + 1)
    return min(1.0, sum(math.comb(n, i) * p ** i * (1 - p) ** (n - i) for i in r))


N = len(pos); p_f = sum(1 for v in fam.values() if v) / N; p_s = sum(sd.values()) / N
rows = [["group", "markers", "in_family_cluster", "share", "background", "p_more", "p_fewer", "in_segdup", "share_sd", "background_sd", "p_more_sd", "p_fewer_sd", "families"]]
for g, M in groups.items():
    n = len(M); kf = sum(1 for m in M if fam[m]); ks = sum(sd[m] for m in M)
    rows.append([g, n, kf, f"{kf / n:.4f}", f"{p_f:.4f}", f"{binom(kf, n, p_f):.3g}", f"{binom(kf, n, p_f, False):.3g}", ks, f"{ks / n:.4f}", f"{p_s:.4f}",
                 f"{binom(ks, n, p_s):.3g}", f"{binom(ks, n, p_s, False):.3g}", "; ".join(f"{f} {k}" for f, k in sorted(collections.Counter(fam[m] for m in M if fam[m]).items(), key=lambda t: (-t[1], t[0])))])   # ties by name: the order of a set changes between runs
with open(OUT, "w") as o:
    o.writelines("\t".join(map(str, r)) + "\n" for r in rows)
print(f"background: {N} GN markers, in family clusters {p_f:.4f}, in segdups {p_s:.4f}", file=sys.stderr)
for r in rows[1:]:
    print(f"{r[0]}: {r[1]} markers; family clusters {r[2]} ({r[3]} vs {r[4]}, p more {r[5]}, p fewer {r[6]}); segdups {r[7]} ({r[8]} vs {r[9]}, p more {r[10]}, p fewer {r[11]}); {r[12]}", file=sys.stderr)
