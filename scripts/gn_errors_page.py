"""GN errors tab data (mosaic.py gnerr=): the corrections applied to our copies of the inputs, the methods on them, and candidate smaller GN errors.

Usage: gn_errors_page.py <brief.md> <expr_fixes.tsv> <gn_genotype_fixes.tsv> <gn_doubtful_regions.tsv> <truth.fixed.txt.gz> <bcbxd_windows.tsv.gz> <calls_dir: our renamed 10x calls> <methods.tsv>
       <gatk_check.orig.log> <gatk_check.fixed.log> <gn_small_errors.tsv> <votes.tsv.gz> <expr_dir> <expr_identify.tsv> <expr_identify.json.gz> <call_bias.summary.tsv> <gn_errors_perm.tsv> <gene_family_test.tsv>
       <asm_check.tsv> <gn_markers_snp.tsv.gz> <epochs.txt> <region_annot dir> <gn_markers_asm.tsv.gz> <bam_align_date.tsv> <out.json>
Per run: GN marker positions, strains sharing a marker, cis-eQTL votes near peak (-logP >= 7, >= 1 sd, not GN1051) within 2 Mb of the flanks;
per voting probe set, every strain's expression (expr_dir/<dataset>.expr.tsv), by chromosome;
per candidate strain x voting dataset, the sample's genome-wide agreement with its label (expr_identify), none for fixed samples.
B/D bias per 1 Mb window and per chromosome: <call_bias prefix>.windows.tsv and .chroms.tsv beside the summary.
Epoch markers (asm_check.tsv, scripts/asm_diff.py): per site, the GN marker there and its gene, the assemblies' base against mm10, and per breeding epoch
the GATK call at the SNP (gn_markers_snp.tsv.gz) inside each consensus block call; regions of 100 kb or more, with their genes.
Every GN marker in the assemblies (gn_markers_asm.tsv.gz, asm_diff.py markers): per category, the GN markers, those with a GATK B/D SNP at
the marker bp in any strain, the fix cells B to D and D to B, the doubtful markers, the marker cells of the runs left (open, GN right, marker not
genotypable and kept as GN says); per
run left, the categories of its markers.
Checks: every brief row gets a status proven from the files (column removed, votes fixed, BC-BXD run relabelled or absent,
library renamed); cis-eQTL logs parse to the same methods; candidate runs add up.
"""
import collections, csv, glob, gzip, json, re, sys

BRIEF, FIX, GFIX, DOUBT, TRUTH, BCW, SEGK, METH, LOG0, LOG1, CAND, VOTES, EXPR, IDT, IDJ, BIAS, PERM, FAMT, ASM, SNPF, EPO, RANNO, AMK, BAMD, OUT = sys.argv[1:26]


def md_tables(p):
    T, cur = [], None
    for l in open(p):
        if l.startswith("## Table"):
            cur = []; T.append(cur)
        elif cur is not None and re.match(r"\| \d+ \|", l):
            cur.append([c.strip() for c in l.strip().strip("|").split("|")])
    return T


T1, T2 = md_tables(BRIEF)
print(f"brief rows: table 1 {len(T1)}, table 2 {len(T2)}", file=sys.stderr)
FX = list(csv.DictReader(open(FIX), delimiter="\t"))
fixes = {r["gn_row"]: r for r in FX if r["gn_row"]}   # sent in the brief, by its row
LATER = [[r["strain"], r["dataset"], r["action"], r["new"], r["found"]] for r in FX if not r["gn_row"]]   # found after the brief, applied, not sent
for s_, d, *_ in LATER:
    with open(f"{EXPR}/{d}.expr.tsv") as f:
        if s_ not in f.readline().rstrip("\n").split("\t"):
            sys.exit(f"FATAL: later fix {s_} not a sample of {d}")
print(f"expression fixes: sent {len(fixes)}, found later and applied {len(LATER)}", file=sys.stderr)
GFR = [l.rstrip("\n").split("\t") for l in list(open(GFIX))[1:]]
GF = [r[:15] for r in GFR]   # genotype fixes applied to our GN copy, without the loci
if not any(f"genotype fixes {len(GF)} runs" in l for l in gzip.open(TRUTH, "rt") if l.startswith("#")):
    sys.exit(f"FATAL: {TRUTH} does not carry the {len(GF)} genotype fixes of {GFIX}")
print(f"genotype fixes: {len(GF)} runs, {sum(int(r[4]) for r in GF)} markers", file=sys.stderr)
DB = [l.rstrip("\n").split("\t") for l in list(open(DOUBT))[1:]]   # GN markers kept, flagged
print(f"doubtful GN markers kept: {len(DB)}", file=sys.stderr)
removed = next((l.split("removed columns", 1)[1].split() for l in gzip.open(TRUTH, "rt") if "removed columns" in l), [])
runs = collections.defaultdict(set)
for l in gzip.open(BCW, "rt"):
    x = l.split("\t")
    runs[x[1]].add(x[2])
kmer = {f.split(".")[1].split("_")[0] for f in glob.glob(f"{SEGK}/*.seg.tsv")}
OURS = []   # (table, row, sample, where, error, sent, status, copy)
for r in T1:
    n, s, w, _, err, fix = r[:6]
    if s.endswith("column"):
        col = s.split()[0]
        if col not in removed:
            sys.exit(f"FATAL: {col} not removed in {TRUTH}")
        st, cp = "applied: column removed", TRUTH
    elif n in fixes:
        f = fixes[n]
        if f["dataset"] not in w or f["strain"] != s:
            sys.exit(f"FATAL: brief row {n} ({s} {w}) != fix {f}")
        st = "applied: " + ("sample removed" if f["action"] == "remove" else f"sample renamed {f['new']}")
        cp = f"cis_eqtl/data/api_fixed/{f['dataset']}.expr.tsv (ISAAC)"
    else:
        st, cp = "nothing to apply: BXD194 column removed", ""
    OURS.append(("GeneNetwork", n, s, w, err, fix, st, cp))
for r in T2:
    n, s, w, lab, err, fix = r[:6]
    if w.startswith("BC-BXD"):
        got = runs.get(s, set())
        if err.startswith("is "):
            if got != {err[3:]}:
                sys.exit(f"FATAL: BC-BXD {s} labelled {got}, expected {err[3:]}")
            st = f"applied: renamed {err[3:]}"
        elif got:
            sys.exit(f"FATAL: BC-BXD {s} ({err}) still in {BCW}")
        else:
            st = "applied: removed"
        cp = BCW
    elif w.startswith("our 10x") and err.startswith("is "):
        if err[3:] not in kmer:
            sys.exit(f"FATAL: no {err[3:]} in {SEGK}")
        st, cp = f"applied: renamed {err[3:]}", SEGK
    elif w.startswith("our 10x"):
        st, cp = "nothing to apply: BXD194 column removed", ""
    else:
        st, cp = "not used: not in our scores", ""
    OURS.append(("outside GeneNetwork", n, s, w, err, fix, st, cp))


def cis_log(p):
    D, on = {}, False
    for l in open(p):
        if l.startswith("== confident column"):
            on = True
        elif on and l.startswith("  GeneNetwork,"):
            break
        elif on:
            m = re.match(r"\s+(.+?)\s+compared\s+(\d+), errors\s+(\d+)", l)
            D[m.group(1)] = (int(m.group(2)), int(m.group(3)))
    return D


C0, C1 = cis_log(LOG0), cis_log(LOG1)
if set(C0) != set(C1) or not C0:
    sys.exit(f"FATAL: cis-eQTL logs differ in methods {set(C0) ^ set(C1)}")
KEEP = ["GeneNetwork", "k-mer, MC graph", "k-mer, PGGB graph", "node coverage", "consensus", "GATK alignment"]
M = {r["method"]: r for r in csv.DictReader(open(METH), delimiter="\t")}
if set(KEEP) - set(M):
    sys.exit(f"FATAL: {set(KEEP) - set(M)} not in {METH}")
R = list(csv.DictReader(open(CAND), delimiter="\t"))
if not R or any(int(r["markers"]) != len(r["loci"].split(",")) for r in R):
    sys.exit("FATAL: candidate runs empty or marker count mismatch")
TR = [l.rstrip("\n").split("\t") for l in gzip.open(TRUTH, "rt") if not l.startswith(("#", "@"))]
TH, TR = TR[0], TR[1:]
MB = {r[1]: round(float(r[3]), 6) for r in TR}
TCH = collections.defaultdict(list)   # chr -> markers sorted
for r in TR:
    TCH[r[0]].append((float(r[3]), r[1], r))
for c in TCH:
    TCH[c].sort()
share = collections.Counter(m for r in R for m in r["loci"].split(","))
W = collections.defaultdict(list)
for k, r in enumerate(R):
    r["mk_mb"] = [MB[m] for m in r["loci"].split(",")]
    r["shared"] = max(share[m] for m in r["loci"].split(","))
    W[(r["strain"], r["chr"])].append((int(r["prev_agree"] or r["start"]) - 2_000_000, int(r["next_agree"] or r["end"]) + 2_000_000, k))
GMK = []   # per run: every GN marker of the strain within 2 Mb beyond the flanks: [Mb, name, call]
for r in R:
    a, b, j = (int(r["prev_agree"] or r["start"]) - 2_000_000) / 1e6, (int(r["next_agree"] or r["end"]) + 2_000_000) / 1e6, TH.index(r["strain"])
    GMK.append([[round(mb, 6), n, x[j]] for mb, n, x in TCH[r["chr"]] if a <= mb <= b])
if any(not set(r["loci"].split(",")) <= {m[1] for m in g} for r, g in zip(R, GMK)):
    sys.exit("FATAL: a run's markers are missing from its window markers")
print(f"GN markers in run windows: {sum(map(len, GMK))}", file=sys.stderr)
DSN, VO, NEED = {}, collections.defaultdict(list), collections.defaultdict(dict)
with gzip.open(VOTES, "rt") as f:
    next(f)
    for l in f:
        q, c, p, ds, gene, probe, call, sdm, lp, sep, near, _pos = l.rstrip("\n").split("\t")
        if near != "1" or ds == "GN1051" or float(lp) < 7 or float(sep) < 1:
            continue
        for a, b, k in W.get((q, c), ()):
            if a <= int(p) <= b:
                VO[k].append([DSN.setdefault(ds, len(DSN)), gene, round(int(p) / 1e6, 3), call, round(float(lp), 1), round(float(sep), 1), probe])
                NEED[ds][probe] = c
print(f"votes in run windows {sum(map(len, VO.values()))}, runs with votes {len(VO)} of {len(R)}, datasets {len(DSN)}", file=sys.stderr)
EX, ST = collections.defaultdict(dict), {}   # chr -> "dataset|probe" -> values in strain order ST
for ds, P in NEED.items():
    with open(f"{EXPR}/{ds}.expr.tsv") as f:
        h = f.readline().rstrip("\n").split("\t")
        fx = {f["strain"]: f for f in FX if f["dataset"] == ds}   # the sample fixes, as in the votes
        h = [(fx[n]["new"] if fx[n]["action"] == "relabel" else None) if n in fx else n for n in h]
        J = [(j, ST.setdefault(n, len(ST))) for j, n in enumerate(h) if n and n.startswith("BXD")]
        for l in f:
            x = l.rstrip("\n").split("\t")
            if x[0] in P:
                v = [None] * max(i for _, i in J) + [None]
                for j, i in J:
                    v[i] = round(float(x[j]), 3) if x[j] not in ("", "x", "NA") else None
                EX[P[x[0]]][f"{DSN[ds]}|{x[0]}"] = v
miss = sum(len(P) for P in NEED.values()) - sum(map(len, EX.values()))
if miss:
    sys.exit(f"FATAL: {miss} voting probe sets not in {EXPR}")
print(f"expression of {sum(map(len, EX.values()))} probe sets, {len(ST)} strains", file=sys.stderr)
FIXED = {(f["strain"], f["dataset"]) for f in FX} | {(f["new"], f["dataset"]) for f in FX if f["new"]}
QS = {r["strain"] for r in R}
IDN = {f"{r['strain']}|{DSN[r['dataset']]}": [int(r["votes"]), float(r["expected_agree"]), r["best"], float(r["best_agree"]), r["verdict"]]
       for r in csv.DictReader(open(IDT), delimiter="\t") if r["dataset"] in DSN and r["strain"] in QS and (r["strain"], r["dataset"]) not in FIXED}
MED = {DSN[d]: v for d, v in json.load(gzip.open(IDJ, "rt"))["median"].items() if d in DSN}
print(f"sample identity: {len(IDN)} strain x dataset pairs, {len(MED)} dataset medians", file=sys.stderr)
MEDA = json.load(gzip.open(IDJ, "rt"))["median"]
UNSENT = [[r["strain"], r["dataset"], int(r["votes"]), r["verdict"], r["best"], float(r["best_agree"]), float(r["expected_agree"]), MEDA.get(r["dataset"]),
           round(int(r["votes"]) * (float(r["best_agree"]) - float(r["expected_agree"])))]
          for r in csv.DictReader(open(IDT), delimiter="\t") if r["verdict"] != "OK" and (r["strain"], r["dataset"]) not in FIXED]
print(f"not OK on the corrected votes, not in the brief: {len(UNSENT)} strain x dataset pairs", file=sys.stderr)
if not BIAS.endswith(".summary.tsv"):
    sys.exit(f"FATAL: {BIAS} is not a call_bias.py summary")
BW = [l.rstrip("\n").split("\t") for l in open(BIAS[:-len(".summary.tsv")] + ".windows.tsv")]   # per 1 Mb window, beside the summary
BC = [l.rstrip("\n").split("\t") for l in open(BIAS[:-len(".summary.tsv")] + ".chroms.tsv")]   # per chromosome, beside the summary
print(f"bias windows: {len(BW) - 1} rows, q < 0.05: {sum(float(r[7]) < 0.05 for r in BW[1:])}", file=sys.stderr)
AS = [l.rstrip("\n").split("\t") for l in list(open(ASM))[1:]]   # assemblies against mm10 (scripts/asm_diff.py)
SITE = sorted({r[2] for r in AS if r[0] == "site"})
EPS = {r["sample"]: r["epoch"] for r in csv.DictReader(open(EPO), delimiter="\t")}
BAD = collections.defaultdict(set)   # strain -> Long Ranger alignment dates of its 10x BAMs (the @RG DT; strain from the BAM name as gatk_seg.py)
for r in csv.DictReader(open(BAMD), delimiter="\t"):
    n = re.sub(r"^4512-JFI-\d+_", "", r["bam"])
    if "Tlr4" in n or n.startswith(("C57BL", "DBA")):
        continue
    q = "BXD24_Cep290" if "Cep290" in n else "BXD128a" if r["bam"].startswith("4512-JFI-0457_") else re.sub(r"^BXD0*", "BXD", n.split("_")[0])
    BAD[q].add(r["longranger_rg_date"])
EPB = collections.defaultdict(set)   # epoch by the name before the first '_', for a strain listed under that name only (BXD224 for BXD224_RwwJ), as mosaic.py
for k, v in EPS.items():
    EPB[k.split("_")[0]].add(v)
BLK = {}   # (GN name, site) -> (consensus call, epoch); BXD24 is BXD24_TyJ, as in mosaic.py
for f in glob.glob(f"{SEGK}/*.seg.tsv"):
    q = f.split("/")[-1].split(".")[1]
    if "Cep290" in q:
        continue
    if q not in EPS and len(EPB.get(q.split("_")[0], ())) == 1:
        EPS[q] = next(iter(EPB[q.split("_")[0]]))
    if q not in EPS:
        sys.exit(f"FATAL: {q} has no epoch in {EPO}")
    for r in csv.DictReader(open(f), delimiter="\t"):
        for s in SITE:
            if r["chr"] == s.split(":")[0] and int(r["start"]) <= int(s.split(":")[1]) <= int(r["end"]):
                BLK[(q.split("_")[0], s)] = (r["call"], EPS[q])
ASITE, EPT, ATB = {}, collections.Counter(), set()
for s in SITE:
    c, p = s.split(":")[0], int(s.split(":")[1])
    mk = [n for mb, n, _ in TCH[c[3:]] if round(mb * 1e6) == p]
    GE = json.load(open(f"{RANNO}/{c}.json"))["genes"]
    g = [x[3] for x in GE if x[0] <= p <= x[1]] or [min(GE, key=lambda x: min(abs(x[0] - p), abs(x[1] - p)))[3] + " (nearest)"]
    if len(mk) != 1:
        sys.exit(f"FATAL: {s}: GN markers at the site {mk}")
    ASITE[s] = [mk[0], ",".join(g)]
with gzip.open(SNPF, "rt") as f:
    next(f)
    for l in f:
        x = l.split("\t", 4)
        s = f"chr{x[1]}:{x[2]}"
        if x[3] in ("B", "D", "H"):
            ATB.add(s)
        if s in ASITE:
            b = BLK.get((x[0], s))
            EPT[(s, b[1] if b else "-", b[0] if b else "no consensus", x[3])] += 1
AREG = {}   # regions of 100 kb or more (the 4 places where mm10 differs, the chr8 repeat): the refGene genes inside
for r in AS:
    m = re.fullmatch(r"(chr\w+)[_:](\d+)[_-](\d+)", r[2])
    if r[0] in ("region", "copies") and m and int(m[3]) - int(m[2]) >= 100_000 and r[2] not in AREG:
        c, a, b = m[1], int(m[2]), int(m[3])
        g = [x[3] for x in json.load(open(f"{RANNO}/{c}.json"))["genes"] if x[0] <= b and x[1] >= a]
        AREG[r[2]] = [c, a, b, ", ".join(g[:3]) + (f" and {len(g) - 3} more" if len(g) > 3 else "") if g else "no refGene gene"]
if len(AREG) < 2:
    sys.exit(f"FATAL: {ASM} has {len(AREG)} regions of 100 kb or more")
print("assembly regions: " + "; ".join(f"{k} ({v[3]})" for k, v in AREG.items()), file=sys.stderr)
if any(not any(k[0] == s for k in EPT) for s in SITE):
    sys.exit(f"FATAL: a site of {ASM} is not in {SNPF}")
print(f"epoch markers: {len(AS)} assembly rows; " + "; ".join(f"{s} {ASITE[s][0]} ({ASITE[s][1]})" for s in SITE), file=sys.stderr)
for k in sorted(EPT):
    print(f"  {k}: {EPT[k]}", file=sys.stderr)
AM = {r["marker"]: r["category"].split(":")[0] for r in csv.DictReader(gzip.open(AMK, "rt"), delimiter="\t")}   # every GN marker in the assemblies
AMS = {r["marker"]: f"{r['chr']}:{r['pos']}" for r in csv.DictReader(gzip.open(AMK, "rt"), delimiter="\t")}
if set(AM) != {n for c in TCH for _, n, _ in TCH[c]}:
    sys.exit(f"FATAL: {AMK} and {TRUTH} hold different GN markers")
kind_ = lambda r: 1 if r["snp_verdict"].startswith("GN right") else 2 if r["snp_verdict"].startswith("marker not genotypable") else 0   # open, GN right, kept as GN
for r in R:
    r["asm"] = "; ".join(f"{k} {n}" for k, n in sorted(collections.Counter(AM[m] for m in r["loci"].split(",")).items()))
FC = collections.Counter((AM[m], f[5] + f[6]) for f in GFR for m in f[-1].split(","))
AMT = [[k, n, sum(AM[m] == k and AMS[m] in ATB for m in AM), FC[(k, "BD")], FC[(k, "DB")], sum(AM[d[0]] == k for d in DB),
        *(sum(AM[m] == k for r in R if kind_(r) == i for m in r["loci"].split(",")) for i in (0, 1, 2))]
       for k, n in collections.Counter(AM.values()).most_common()]
if sum(r[3] + r[4] for r in AMT) != sum(int(f[4]) for f in GFR) or sum(r[5] for r in AMT) != len(DB):
    sys.exit("FATAL: assembly categories do not add up to the fix cells or the doubtful markers")
print("GN markers in the assemblies (category, markers, GATK SNP at the bp, fix cells B>D, D>B, doubtful, runs left open, GN right, not genotypable): " + "; ".join(map(str, AMT)), file=sys.stderr)
data = dict(ours=OURS, cis=[(k, *C0[k], *C1[k]) for k in C0], dna=[[k] + [M[k][c] for c in ("genome called", "agreement", "disagreeing pairs", "quality")] for k in KEEP],
            cand=[{**{k: r[k] for k in r}, "aligned": ", ".join(sorted(BAD[r["strain"]]))} for r in R], dsn=list(DSN), votes=[VO.get(k, []) for k in range(len(R))], gm=GMK, expr=dict(strains=list(ST), chr=EX), ident=dict(pairs=IDN, median=MED), unsent=UNSENT, later=LATER, gfix=GF, doubt=DB,
            bias=[l.rstrip("\n").split("\t") for l in open(BIAS)], biasw=BW, biasc=BC, perm=[l.rstrip("\n").split("\t") for l in open(PERM)], fam=[l.rstrip("\n").split("\t") for l in open(FAMT)],
            asm=AS, asite=ASITE, areg=AREG, epo=[[*k, n] for k, n in sorted(EPT.items())], amk=AMT)
nod = sorted({r["strain"] for r in R if not BAD[r["strain"]]})
if nod:
    sys.exit(f"FATAL: runs of strains without a 10x BAM date: {nod}")
print(f"BAM alignment dates: {len(BAD)} strains; runs by year " + str(collections.Counter(min(BAD[r['strain']])[:4] for r in R)), file=sys.stderr)
json.dump(data, open(OUT, "w"), separators=(",", ":"))
V = collections.Counter(r["verdict"] for r in R)
print(f"corrections {len(OURS)} ({sum(o[6].startswith('applied') for o in OURS)} applied); cis methods {len(C0)}; runs {len(R)}, markers {sum(int(r['markers']) for r in R)}; {dict(V)}; wrote {OUT}", file=sys.stderr)
