"""Data for the page's cis-eQTL explorer: cis genes, -logP and peak per source, expression, genotypes at each peak.

Usage: explore.py <expr.txt> <traits.json> <refGene.txt.gz> <best_dir> <dna_dir> <tracts.tsv> <tracts_dna.tsv> <genes_dna.tsv> <flip_dir> <min_logp> <out.json> <key|label>... [props=<proposals.tsv>] [hcalls=<gn_hcalls.tsv>] [mono=<monomorphic.tsv>] [recal=<recal_tiles.tsv>] [arb=<dir with arb_<key>.tsv>]
flip_dir holds flipall_spl_<key>.tsv; only flips that raise -logP are kept.
best_dir holds spl_<key>.tsv (probe, -logP, marker, marker Mb); dna_dir/<key> holds the scan's geno.txt and samples.txt.
"""
import bisect, csv, gzip, json, os, sys
from collections import defaultdict

EXPR, TRAITS, REF, BD, DD, TR, TRD, GDNA, FD, MINP, OUT = sys.argv[1:12]
MINP = float(MINP)
OPT = dict(x.split("=", 1) for x in sys.argv[12:] if "=" in x and "|" not in x)
SRC = [x.split("|") for x in sys.argv[12:] if "|" in x]
T = {t["Name"]: t for t in json.load(open(TRAITS))}

# expression: BXD samples plus the two parents
eh, E = None, {}
for l in open(EXPR):
    if l.startswith("ProbeSet"):
        eh = l.rstrip("\n").split("\t")
    elif eh:
        f = l.rstrip("\n").split("\t")
        if len(f) == len(eh):
            E[f[0]] = dict(zip(eh, f))
samples = [s for s in eh[14:] if s.startswith("BXD")]
val = lambda p, s: None if E[p].get(s) in ("", "x", None) else round(float(E[p][s]), 3)

best = {}
for k, _ in SRC:
    best[k] = {}
    for l in open(f"{BD}/spl_{k}.tsv"):
        p, v, m, mb = l.rstrip("\n").split("\t")
        best[k][p] = (None if v == "NA" else float(v), m, float(mb))
keep = [p for p in E if p in T and any(p in best[k] and best[k][p][0] is not None and best[k][p][0] >= MINP for k, _ in SRC)]
print(f"expression probe sets {len(E)}, samples {len(samples)}; cis -logP >= {MINP:g} in any source: {len(keep)}")

# genotype strings per source, one char per sample: B D H, ? missing, - not in source
G = {}
for k, _ in SRC:
    S = [l.strip() for l in open(f"{DD}/{k}/samples.txt")]
    miss = set(S) - set(samples)
    if miss:
        sys.exit(f"FATAL: {k}: strains without expression {sorted(miss)}")
    j = [S.index(s) if s in S else None for s in samples]
    G[k] = {}
    for l in open(f"{DD}/{k}/geno.txt"):
        f = l.rstrip("\n").split(",")
        v = f[3:]
        if len(v) != len(S):
            sys.exit(f"FATAL: {k}: marker {f[0]} has {len(v)} values, expected {len(S)}")
        G[k][f[0]] = "".join("-" if i is None else {"0": "B", "2": "D", "1": "H"}.get(v[i], "?") for i in j)
    print(f"{k}: strains {len(S)}, markers {len(G[k])}")

# gene name: array symbol, else the refGene gene over or nearest the probe set (100 kb)
genes = defaultdict(list)
with gzip.open(REF, "rt") as fh:
    for l in fh:
        f = l.split("\t")
        genes[f[2]].append((int(f[4]), int(f[5]), f[12]))
for c in genes:
    genes[c].sort()
starts = {c: [g[0] for g in L] for c, L in genes.items()}


def gene(t):
    s = t["Symbol"] or ""
    if s and not s.startswith("Affy_"):
        return s
    c, x = "chr" + str(t["Chr"]), t["Mb"] * 1e6
    L = genes.get(c, [])
    i = bisect.bisect_right(starts.get(c, []), x)
    near = sorted((max(a - x, x - b, 0), n) for a, b, n in L[max(0, i - 200):i + 50])
    return (near[0][1] if near[0][0] == 0 else "near " + near[0][1]) if near and near[0][0] <= 1e5 else s


probes, named = [], 0
for p in sorted(keep, key=lambda p: (str(T[p]["Chr"]).zfill(2), T[p]["Mb"])):
    t = T[p]
    lp, mk = [], []
    for k, _ in SRC:
        b = best[k].get(p)
        if b and b[1] not in G[k]:
            sys.exit(f"FATAL: {k}: peak marker {b[1]} of {p} not in genotypes")
        lp.append(None if not b else b[0])          # unrounded: thresholds must match the scan
        mk.append([b[1], b[2]] if b else None)
    g = gene(t)
    named += g != t["Symbol"]
    probes.append(dict(id=p, sym=g, chr=str(t["Chr"]), mb=round(t["Mb"], 4), lp=lp, mk=mk,
                       g=[G[k][b[0]] if b else "" for (k, _), b in zip(SRC, mk)],
                       e=[val(p, s) for s in samples], par=[val(p, "C57BL/6J"), val(p, "DBA/2J")]))
print(f"probe sets kept {len(probes)}; named from refGene {named}; without a gene name {sum(x['sym'].startswith('Affy_') for x in probes)}")
# DNA k-mers at each gene, per strain, as percent B and D seen (-1 none)
pi = {x["id"]: x for x in probes}
for x in probes:
    x["d"] = [-1] * (2 * len(samples))
nd = 0
for r in csv.DictReader(open(GDNA), delimiter="\t"):
    if r["id"] in pi and r["strain"] in samples and r["B_frac"] != "NA" and r["D_frac"] != "NA":
        i = samples.index(r["strain"])
        pi[r["id"]]["d"][2 * i:2 * i + 2] = [round(100 * float(r["B_frac"])), round(100 * float(r["D_frac"]))]
        nd += 1
print(f"gene-strain DNA calls {nd}")
if nd == 0:
    sys.exit("FATAL: no DNA calls at genes")
# single-strain flips that raise -logP, per source
nf = 0
for s, (k, _) in enumerate(SRC):
    for x in probes:
        x.setdefault("f", [{} for _ in SRC])
    n = up = 0
    for r in csv.DictReader(open(f"{FD}/flipall_spl_{k}.tsv"), delimiter="\t"):
        n += 1
        x = pi.get(r["probe"])
        if x is None or x["lp"][s] is None:
            continue
        if abs(float(r["logp"]) - x["lp"][s]) > 0.001:
            sys.exit(f"FATAL: {k} {r['probe']}: flip base -logP {r['logp']} differs from best {x['lp'][s]}")
        if r["logp_flip"] != "NA" and float(r["logp_flip"]) > x["lp"][s]:
            x["f"][s][samples.index(r["strain"])] = round(float(r["logp_flip"]), 2)
            up += 1
    nf += up
    print(f"{k}: flips {n}, raising -logP {up}")
    if n == 0:
        sys.exit(f"FATAL: no flips for {k}")

# tracts, with the DNA call for strain tracts
dna = {(r["strain"], r["chr"], r["start_mb"]): r for r in csv.DictReader(open(TRD), delimiter="\t")}
tracts = []
for r in csv.DictReader(open(TR), delimiter="\t"):
    d = dna.get((r["strain"], r["chr"], r["start_mb"]))
    if r["class"] == "strain" and not d:
        sys.exit(f"FATAL: no DNA check for tract {r['strain']} chr{r['chr']} {r['start_mb']}")
    cls = "not checked" if not d else "animals differ" if d["dna"] == r["genotype"] else "source error" if d["dna"] == r["expression"] else "undecided"
    tracts.append([r["strain"], r["chr"], float(r["start_mb"]), float(r["end_mb"]), int(r["genes"]), int(r["disagree"]), r["genotype"],
                   r["expression"], d["dna"] if d else "", f"{float(d['B_frac']):.3f}/{float(d['D_frac']):.3f}" if d else "", r["class"], cls, r["disagreeing_genes"]])
print(f"tracts {len(tracts)}: " + ", ".join(f"{c} {sum(t[11] == c for t in tracts)}" for c in sorted({t[11] for t in tracts})))

# known answers: BXD69 at Trim12a and BXD65b at Ifi202b disagree with their own genotype in every source
for sym, q in (("Trim12a", "BXD69"), ("Ifi202b", "BXD65b")):
    x = [p for p in probes if p["sym"] == sym]
    if len(x) != 1:
        sys.exit(f"FATAL: {len(x)} probe sets for {sym}")
    x, i = x[0], samples.index(q)
    for (k, _), g in zip(SRC, x["g"]):
        if g[i] not in "BD":
            continue
        m = {c: [e for e, h, s in zip(x["e"], g, samples) if h == c and s != q and e is not None] for c in "BD"}
        mb, md = (sum(v) / len(v) for v in (m["B"], m["D"]))
        call = "B" if abs(x["e"][i] - mb) < abs(x["e"][i] - md) else "D"
        if call == g[i]:
            sys.exit(f"FATAL: {q} at {sym} agrees with {k} ({call}); known answer is a disagreement")
    print(f"known answer: {q} disagrees at {sym} in every source that genotypes it")
# correction proposals per source, and GeneNetwork H calls
props, hcalls = [], []
if "props" in OPT:
    keys = [k for k, _ in SRC]
    for r in csv.DictReader(open(OPT["props"]), delimiter="\t"):
        if r["source"] not in keys:
            sys.exit(f"FATAL: proposal for unknown source {r['source']}")
        props.append([keys.index(r["source"]), r["strain"], r["chr"], float(r["start_mb"]), float(r["end_mb"]), int(r["genes"]), int(r["disagree"]),
                      r["genotype"], r["expression"], r["dna"], r["dna_B"], r["dna_D"], int(r["spl_ind_n"]), int(r["spl_ind_up"]), int(r["spl_ind_down"]),
                      float(r["spl_ind_sum"]), int(r["amg_n"]), int(r["amg_up"]), int(r["amg_down"]), float(r["amg_sum"]), r["verdict"], r["disagreeing_genes"], r["source_at_run"]])
    print(f"proposals {len(props)}")
if "hcalls" in OPT:
    hcalls = [r for r in csv.DictReader(open(OPT["hcalls"]), delimiter="\t")]
    print(f"GeneNetwork H calls {len(hcalls)}")
# non-segregating regions per source, DNA recalibration, expression votes on GeneNetwork vs source runs inside
mono = []
if "mono" in OPT:
    tiles = defaultdict(lambda: [set(), set(), 0, 0])   # recal_tiles.tsv: per tile id, resolved?, GN compared, agree
    for r in csv.DictReader(open(OPT["recal"]), delimiter="\t") if "recal" in OPT else []:
        t = tiles[(r["chr"], float(r["start_mb"]), float(r["end_mb"]))]
        (t[0] if r["call"] in ("B", "D") else t[1]).add(r["id"])
        if r["call"] in ("B", "D") and r["gn"] in ("B", "D"):
            t[2] += 1; t[3] += r["call"] == r["gn"]
    labels = {l: k for k, l in SRC}
    arb = {}
    for k, _ in SRC:
        f = f"{OPT.get('arb', '-')}/arb_{k}.tsv"
        if os.path.exists(f):
            arb[k] = [r for r in csv.DictReader(open(f), delimiter="\t") if r["kind"] == "disagree"]
    for r in csv.DictReader(open(OPT["mono"]), delimiter="\t"):
        k = labels[r["source"]]
        a, b = float(r["start_mb"]), float(r["end_mb"])
        v = [x["verdict"] for x in arb.get(k, []) if x["chr"] == r["chr"] and float(x["start_mb"]) <= b + 1 and float(x["end_mb"]) >= a - 1]
        T = [t for (c, ta, tb), t in tiles.items() if c == r["chr"] and ta <= b + 1 and tb >= a - 1]
        res = sum(bool(t[0]) for t in T)
        mono.append([[l for _, l in SRC].index(r["source"]), r["chr"], a, b, int(r["markers"]), r["source_call"], float(r["gn_D_share"]),
                     f"{res} of {len(T)} tiles", sum(t[2] for t in T), sum(t[3] for t in T), v.count("GeneNetwork"), v.count("source")])
    print(f"non-segregating regions {len(mono)}")
json.dump(dict(samples=samples, sources=[l for _, l in SRC], minp=MINP, probes=probes, tracts=tracts, props=props, hcalls=hcalls, mono=mono), open(OUT, "w"), separators=(",", ":"))
print(f"wrote {OUT}")
