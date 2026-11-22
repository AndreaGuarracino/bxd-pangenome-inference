"""Report for Rob, every number read from files (run from the repository root).

Inputs, fixed paths: loci, check logs, threshold sweep, GeneNetwork changes, anomalies, non-segregating regions, founder
shares, concordance tables, identity tables, GATK segments. Output: markdown on stdout.
Usage: report.py <truth.geno> <min_sep_sd used by multi.py>
"""
import bisect, csv, glob, json, os, re, statistics as st, sys
from collections import Counter, defaultdict
import builtins as _b, gzip as _gz
open = lambda p, m="r", **k: _gz.open(p, m if "b" in m else m.replace("r", "rt").replace("w", "wt"), **k) if str(p).endswith(".gz") else _b.open(p, m, **k)   # .gz read and written transparently
G, SEP = sys.argv[1], float(sys.argv[2])
C = "cis_eqtl/corr"
tsv = lambda p: list(csv.DictReader(open(p), delimiter="\t"))
pct = lambda a, b: f"{100 * a / b:.2f}%"
n_ = lambda x: f"{x:,}"


def seg_load(d, src, meth):
    S = {}
    for fn in glob.glob(f"{d}/{src}.*.seg.tsv"):
        q = os.path.basename(fn).split(".")[1]
        if "Cep290" in q:
            continue
        L = defaultdict(list)
        for l in open(fn):
            m, c, a, b, v = l.rstrip("\n").split("\t")
            if m == meth:
                L[c.replace("chr", "")].append((int(a), int(b), v))
        S[q.split("_")[0]] = {c: (sorted(v), [x[0] for x in sorted(v)]) for c, v in L.items()}
    return S


def seg_at(S, q, c, p):
    L, s_ = S.get(q, {}).get(c, ([], []))
    k = bisect.bisect_right(s_, p) - 1
    return L[k][2] if k >= 0 and L[k][1] >= p else "U"


# loci and thresholds
log = open(f"{C}/multi_t15.log").read()
minp = re.search(r"cis -logP >= ([0-9.]+)", log).group(1)
nds = len(set(re.findall(r"^(\S+): cis probe sets", log, re.M)))
silent = int(re.search(r"datasets without votes (\d+)", log).group(1))
R = tsv(f"{C}/roles.loci.tsv.gz")
ds = lambda r, x: {e.split(":")[0] for e in r["evidence"].split(",") if e.endswith(":" + x)}
conf = [r for r in R if r["confident"] == "1"]
RU = json.load(open(f"{C}/roles.rule.json"))
SW = tsv(f"{C}/sweep_roles.roles.tsv.gz")
row = lambda an, cf, vt, k: next(r for r in SW if [float(r["anchor_logp"]), float(r["anchor_sd"])] == an and [float(r["confirm_logp"]), float(r["confirm_sd"])] == cf
                                  and [float(r["veto_logp"]), float(r["veto_sd"])] == vt and float(r["min_datasets"]) == k)
ch, old = row(RU["anchor"], RU["confirm"], RU["veto"], RU["min_datasets"]), row([15, 3], [15, 3], [15, 3], 2)
if int(ch["confident"]) != RU["confident"]:
    sys.exit(f"FATAL: sweep row {ch['confident']} loci, loci file {RU['confident']}")
SRC = [("GeneNetwork", "genenetwork"), ("k-mer MC v1", "k-mer, MC"), ("k-mer MC v2", "k-mer, MC v2"), ("k-mer PGGB v1", "k-mer, PGGB"),
       ("k-mer PGGB v2", "k-mer, PGGB v2"), ("node coverage v1", "node coverage"), ("node coverage v2", "node coverage v2")]
err = {}
for lab, col in SRC:
    cmp_ = [r for r in conf if r[col] in ("B", "D")]
    e = [r for r in cmp_ if r[col] != r["call"]]
    err[lab] = (len(cmp_), len(e), sum(r["strain"] != "BXD65b" for r in e))
gk = open(f"{C}/gatk_check_roles.log").read()
g_n, g_e, g_e65 = map(int, re.search(r"GATK\s+compared\s+(\d+), errors\s+(\d+) \([0-9.]+\); without BXD65b (\d+)", gk).groups())
g_all3 = int(re.search(r"\(False, False, False\) (\d+)", gk).group(1))
bk = open(f"{C}/bcbxd_check_roles.log").read()
b_n, b_e = map(int, re.search(r"BC-BXD\s+compared\s+(\d+), errors\s+(\d+)", bk).groups())
# GeneNetwork vs v2 on confident loci, judged by GATK
GATK = seg_load("calls/gatk", "gatk", "gatk_w100k")
gv = []
for r in conf:
    g, v = r["genenetwork"], r["k-mer, MC v2"]
    if g in ("B", "D") and v in ("B", "D") and g != v:
        mid = int((float(r["start_mb"]) + float(r["end_mb"])) / 2 * 1e6)
        genes = sorted({e.split(":")[1].split("@")[0] for e in r["evidence"].split(",")})
        gv.append((r["strain"], r["chr"], r["start_mb"], r["end_mb"], r["call"], g, v, seg_at(GATK, r["strain"], r["chr"], mid), len(ds(r, r["call"])), genes))
# GeneNetwork changes
L = tsv(f"{C}/v2_gn.log.tsv")
runs = defaultdict(list)
for x in L:
    runs[(x["strain"], x["chr"], x["from"], x["to"], x["reason"])].append(float(x["mb"]))
kinds = Counter(x["reason"].split(",")[0] for x in L)
n194 = sum(x["strain"] == "BXD194" for x in L)   # one error: the whole column, not markers
A = json.load(open("delivery/anomalies.json"))
dup = [p for p in A["gn_pairs"] if "BXD194" in p[:2]]
# v1 to v2 against GeneNetwork markers, k-mer MC
def conc(p, meth):
    t = [r for r in tsv(p) if r["source"] == "mcdef" and r["method"] == meth]
    return sum(int(r["called"]) - int(r["correct"]) for r in t), st.median(int(r["breaks"]) for r in t if r["group"] == "F2"), st.median(int(r["breaks"]) for r in t if r["group"] == "AI")
v1c, v2c = conc("concordance.tsv", "hmm_scaled_neff20_bl"), conc("v2.mcdef.concordance.tsv", "hmm_scaled_neff20_bl_v2")
mono = [r for r in tsv(f"{C}/monomorphic.tsv") if r["source"] == "k-mer, MC"]
FS = tsv(f"{C}/founder_share.tsv")
# DNA checks: 100 kb agreement
gc = open(f"{C}/gatk_check.log").read()
pts = lambda lab: re.search(re.escape(lab) + r"\s+outside v2 changes: compared\s+(\d+), agree ([0-9.]+), uncalled\s+\d+ \| inside: compared\s+(\d+), agree ([0-9.]+)", gc).groups()
mc1, mc2 = pts("k-mer, MC v1"), pts("k-mer, MC v2")
bc = open("cis_eqtl/corr/bcbxd_check.log").read()
bmc1 = re.search(r"k-mer, MC v1\s+outside.*?inside: compared\s+(\d+), agree ([0-9.]+)", bc).groups()
bmc2 = re.search(r"k-mer, MC v2\s+outside.*?inside: compared\s+(\d+), agree ([0-9.]+)", bc).groups()
nb_str = len({r["strain"] for r in tsv(f"{C}/bcbxd_runs_id.tsv") if r["strain"].startswith("BXD")})
GI = {r["sample"]: r for r in tsv(f"{C}/gatk_identify.tsv")}
own_gn = [float(r["expected_agree"]) for q, r in GI.items() if r["expected_agree"] and "Cep290" not in q]
med_gn = st.median(own_gn)
BI = tsv(f"{C}/bcbxd_identify.tsv")
bv = Counter(r["verdict"] for r in BI)
swaps = [r for r in BI if r["verdict"] == "SWAP"]
# expression animals that are not the sequenced strain: share of votes against MC v2, per strain and dataset
V2 = seg_load("seg_v2dna/mcdef", "mcdef", "hmm_scaled_neff20_bl_v2")
sd = defaultdict(lambda: [0, 0])
for r in R:
    for e in r["evidence"].split(","):
        d, rest = e.split(":", 1)
        mb, call = rest.rsplit("@", 1)[1].split(":")
        g = seg_at(V2, r["strain"], r["chr"], int(float(mb) * 1e6))
        if g in ("B", "D"):
            sd[(r["strain"], d)][0] += 1
            sd[(r["strain"], d)][1] += call != g
odd = sorted(((q, d, n, a) for (q, d), (n, a) in sd.items() if n >= 50 and a / n >= 0.25), key=lambda x: (-x[3] / x[2]))

o = []
w = o.append
w("## Summary\n")
w(f"Strong cis-eQTLs read each strain's genotype off its expression. {nds} GeneNetwork expression datasets, one per study, give {n_(len(conf))} confident strain-locus calls; aligned DNA (GATK on the same libraries, and {nb_str} strains of independent animals) checks them.\n")
ge, me = err["GeneNetwork"], err["k-mer MC v2"]
w(f"1. GeneNetwork's genotypes disagree with expression at {pct(ge[1], ge[0])} of confident loci ({ge[1]} of {n_(ge[0])}); {ge[1] - ge[2]} of these are BXD65b. We propose {len(L) - n194} marker changes, each confirmed by expression and by aligned DNA, and flag the BXD194 column as one error ({n194} markers would change), which equals BXD87 ({dup[0][2]} over {n_(dup[0][3])} markers)." if dup else "")
w(f"2. Our sequence-based genotypes (v2) disagree with expression at {pct(me[1], me[0])} ({me[1]} of {n_(me[0])}), down from {pct(err['k-mer MC v1'][1], err['k-mer MC v1'][0])} in v1. Aligned DNA disagrees at {pct(g_e, g_n)} ({g_e} of {n_(g_n)}; {g_e - g_e65} are BXD65b); in {g_all3} of the {g_e} GeneNetwork and v2 disagree too, so the expression animals differ from the sequenced animal there.")
w(f"3. v2 and GeneNetwork disagree on {len(gv)} confident loci: expression sides with GeneNetwork in {sum(x[4] == x[5] for x in gv)} and with v2 in {sum(x[4] == x[6] for x in gv)}.\n")
w("## GeneNetwork genotypes: proposed changes\n")
w(f"{len(L) - n194} markers of BXD_current_rev050423.txt change, only where aligned DNA (GATK) calls the new genotype at the marker: {kinds.get('spleen', 0)} from spleen proposals, {kinds.get('loci', 0) - n194} from confident loci across all datasets, {kinds.get('H', 0)} H calls made homozygous. BXD194 is listed apart: its {n194} changes are one error, the column itself.\n")
w("| Strain | Region (mm10) | Markers | Change | Evidence |\n| --- | --- | --- | --- | --- |")
for (q, c, a, b, why), mbs in sorted(((k, v) for k, v in runs.items() if k[0] != "BXD194"), key=lambda x: -len(x[1])):
    rg = f"chr{c} {min(mbs):.2f} Mb" if len(mbs) == 1 else f"chr{c} {min(mbs):.2f}-{max(mbs):.2f} Mb"
    w(f"| {q} | {rg} | {len(mbs)} | {a} to {b} | {why} |")
w("")
if dup:
    w(f"The GeneNetwork column BXD194 agrees with its BXD87 column at {dup[0][2]} over {n_(dup[0][3])} markers, while our BXD194 reads match no GeneNetwork column (own {next(r[1] for r in A['own'] if r[0] == 'BXD194')}): the BXD194 column appears to hold BXD87's genotypes.\n")
w("## v2 and GeneNetwork disagree\n")
w("| Strain | Locus (mm10) | Datasets | Expression | GeneNetwork | v2 | GATK | Genes |\n| --- | --- | --- | --- | --- | --- | --- | --- |")
for q, c, a, b, call, g, v, gt, k, genes in gv:
    w(f"| {q} | chr{c} {a}-{b} Mb | {k} | {call} | {g} | {v} | {gt} | {', '.join(genes[:4])} |")
w("\nGATK U: no GATK call at the locus.\n")
w("## Expression samples that are not the sequenced strain\n")
w(f"Strain and dataset pairs with at least 50 votes and at least 25% of them against v2. Where aligned DNA disagrees with expression on a confident locus, GeneNetwork and v2 disagree with it too in {g_all3} of {g_e} loci: the animals measured differ from the animal sequenced.\n")
w("| Strain | Dataset | Votes | Against v2 |\n| --- | --- | --- | --- |")
for q, d, n, a in odd:
    w(f"| {q} | {d} | {n} | {a} ({pct(a, n)}) |")
w("")
w("## Our sequence-based genotypes\n")
w("Errors on the confident loci, where each source calls B or D:\n")
w("| Source | Compared | Errors | Without BXD65b |\n| --- | --- | --- | --- |")
for lab, _ in SRC:
    n, e, e65 = err[lab]
    w(f"| {lab} | {n_(n)} | {e} ({pct(e, n)}) | {e65} |")
w(f"| GATK (aligned DNA) | {n_(g_n)} | {g_e} ({pct(g_e, g_n)}) | {g_e65} |")
w(f"| BC-BXD (other animals) | {n_(b_n)} | {b_e} ({pct(b_e, b_n)}) | |\n")
w(f"Against GeneNetwork markers, k-mer MC disagreement falls from {n_(v1c[0])} to {n_(v2c[0])} SNP-strain pairs from v1 to v2; median breakpoints {v1c[1]:g} to {v2c[1]:g} (F2) and {v1c[2]:g} to {v2c[2]:g} (advanced intercross).\n")
w("## Why v1 failed\n")
w(f"In {len(mono)} regions ({sum(float(r['end_mb']) - float(r['start_mb']) for r in mono):.2f} Mb) v1 k-mer MC called at least 90% of strains D while GeneNetwork calls D in 20-80% of them. The graph's B is the assembly mhaESC.C57BL_6, not mm10; in these regions mhaESC departs from mm10 while DBA/2J does not. v2 recalls these regions from each strain's reads on 250 kb tiles, without GeneNetwork. Share of each 1 Mb window of mm10 walked by the best contig of each founder:\n")
w("| Window (mm10) | mhaESC | DBA/2J |\n| --- | --- | --- |")
for r in FS:
    w(f"| {r['chr']} {r['start_mb']}-{r['end_mb']} Mb | {r['mhaESC_pct']}% | {r['DBA2J_pct']}% |")
w("")
w("## Checked by DNA\n")
w(f"GATK joint calls of the same 10x libraries on mm10 (David Ashbrook, April 2022, VQSR PASS), at SNPs where both C57BL/6J samples are homozygous reference and both DBA/2J samples homozygous alternate. Median agreement of each strain with its own GeneNetwork column over {len(own_gn)} strains: {100 * med_gn:.2f}%.\n")
w("| Comparison with GATK, one point every 100 kb | Points | Agreement |\n| --- | --- | --- |")
w(f"| k-mer MC v1, outside regions v2 recalled | {n_(int(mc1[0]))} | {100 * float(mc1[1]):.3f}% |")
w(f"| k-mer MC v2, outside regions v2 recalled | {n_(int(mc2[0]))} | {100 * float(mc2[1]):.3f}% |")
w(f"| k-mer MC v1, inside regions v2 recalled | {n_(int(mc1[2]))} | {100 * float(mc1[3]):.2f}% |")
w(f"| k-mer MC v2, inside regions v2 recalled | {n_(int(mc2[2]))} | {100 * float(mc2[3]):.2f}% |\n")
w(f"Independent animals (BC-BXD, 109 low-coverage genomes of 2023): {bv['OK']} samples are the strain on their label, {bv['SWAP']} carry another strain's genome ({'; '.join(f'labelled {r['title_strain']} is {r['best']}' for r in swaps)}), {bv['NOT_IN_GN']} have no GeneNetwork column. Inside the regions v2 recalled, k-mer MC agrees with them at {100 * float(bmc1[1]):.2f}% in v1 and {100 * float(bmc2[1]):.2f}% in v2 ({bmc2[0]} points).\n")
b128 = GI.get("BXD128a_RwwJ")
if b128:
    w(f"Library 4512-JFI-0457 is labelled BXD151 in the BAMs and the joint VCF; its calls agree {100 * float(b128['best_agree']):.2f}% with GeneNetwork BXD128a, and our reads of it are named BXD128a.\n")
w("## Method\n")
w(f"1. Data: every public BXD expression dataset on GeneNetwork, one per study (ProbeFreezeId), with at least 12 sequenced strains: {nds} datasets, {silent} without votes. Two datasets of one study confirm each other's colony differences and are never counted as two.")
w(f"2. Cis-eQTL: GEMMA 0.98.5, LOCO kinship, likelihood-ratio test; a gene votes when its best -logP within 1 Mb is at least {minp} and its GeneNetwork genome-wide peak lies within 5 Mb.")
w(f"3. Vote: a strain is called B or D by the nearer of the B and D group means (v2 genotypes, the strain left out); every vote has -logP {RU['min_vote'][0]:g} or more and means {RU['min_vote'][1]:g} pooled sd or more apart; votes within {RU['merge_mb']:g} Mb pool per strain into {n_(RU['candidates'])} candidate loci.")
w(f"4. Confident locus: starts at a vote with -logP {RU['anchor'][0]:g} and {RU['anchor'][1]:g} sd; needs {RU['min_datasets']} or more datasets voting the same parent within {RU['merge_mb']:g} Mb (votes of -logP {RU['confirm'][0]:g} and {RU['confirm'][1]:g} sd count); one opposite vote of -logP {RU['veto'][0]:g} and {RU['veto'][1]:g} sd blocks it. Chosen by the user over {n_(len(SW))} combinations for the most loci; the rule with every cut at 15, 3 sd and 2 datasets keeps {n_(int(old['confident']))} loci, GATK {pct(int(old['tune_against']), int(old['tune_compared']))}; chosen: {n_(int(ch['confident']))} loci ({pct(int(ch['confident']), RU['candidates'])} of candidates), GATK {pct(int(ch['tune_against']), int(ch['tune_compared']))}, BC-BXD (never used to choose) {pct(int(ch['hold_against']), int(ch['hold_compared']))}.\n")
w("## Open items\n")
w("- [ ] Rob: confirm the BXD194 column and whether GeneNetwork takes the marker changes.")
w("- [ ] Rob: tell us where the animals in the table of expression samples came from.")
w("- [ ] Rob and David: library 4512-JFI-0457 is BXD128a, not BXD151.")
w("- [ ] Us: rebuild the graph's B k-mers from mm10 and rerun, which fixes the non-segregating regions at the source.")
w("- [ ] Us: RNA-seq of the expression animals, aligned, to check them directly.")
print("\n".join(x for x in o if x is not None))
