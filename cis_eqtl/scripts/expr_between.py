"""Expression samples whose cis genes sit between the B and D group means: why.
For every strain x dataset pair with a between-groups share of at least CUT (expr_identify.py table): the votes at the anchor cut (as
expr_identify.py), the between votes (0.25-0.75 of the way from the B to the D mean) and where they lie. Three readings, each measured:
  dataset: the dataset's own median between share (a noisy dataset puts many samples there);
  strain: the same strain's median share in its other datasets (a strain that segregates puts its samples there everywhere);
  tracts: the share of the between votes inside the strain's consensus H segments, and the largest share of them on one chromosome
  (a heterozygous stretch in the animal puts them in one place; mixed RNA spreads them over the genome).
Usage: expr_between.py <expr_identify.tsv> <votes.tsv.gz> <loci.rule.json> <consensus_dir/prefix> <CUT> <out.tsv>
Checks: every listed pair has its votes; vote counts equal the identify table's.
"""
import collections, csv, glob, gzip, json, os, re, statistics, sys, time

IDT, VOTES, RULE, PRE, CUT, OUT = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], float(sys.argv[5]), sys.argv[6]
log = lambda m: print(f"{time.strftime('%F %T')} {m}", file=sys.stderr, flush=True)
R = json.load(open(RULE))
T = list(csv.DictReader(open(IDT), delimiter="\t"))
ds_med = {d: statistics.median(float(r["between"]) for r in T if r["dataset"] == d) for d in {r["dataset"] for r in T}}
st_all = collections.defaultdict(list)
for r in T:
    st_all[r["strain"]].append((r["dataset"], float(r["between"])))
P = [r for r in T if float(r["between"]) >= CUT]
log(f"inputs {IDT} {VOTES} {RULE}; pairs {len(T)}, at or above {CUT}: {len(P)}")
want = {(r["strain"], r["dataset"]) for r in P}
V = collections.defaultdict(list)
for r in csv.DictReader(gzip.open(VOTES, "rt"), delimiter="\t"):
    if (r["strain"], r["dataset"]) in want and r["near"] == "1" and r["dataset"] not in R["excluded"] and float(r["logp"]) >= R["anchor"][0] and float(r["sep_sd"]) >= R["anchor"][1]:
        V[(r["strain"], r["dataset"])].append((r["chr"], int(r["bp"]), float(r["pos"]), r["gene"]))
H = {}
for f in glob.glob(f"{PRE}.*.seg.tsv"):
    s = re.match(rf"{re.escape(os.path.basename(PRE))}\.(.+)\.seg\.tsv$", os.path.basename(f)).group(1)
    H["BXD24-Cep290" if "Cep290" in s else s.split("_")[0]] = [(c[3:], int(a), int(b)) for _, c, a, b, v in (l.rstrip("\n").split("\t") for l in list(open(f))[1:]) if v == "H"]
rows = []
for r in sorted(P, key=lambda r: -float(r["between"])):
    k = (r["strain"], r["dataset"]); L = V[k]
    if len(L) != int(r["votes"]):
        sys.exit(f"FATAL: {k}: {len(L)} votes here, {r['votes']} in the identify table")
    bw = [x for x in L if 0.25 <= x[2] <= 0.75]
    inH = sum(any(c == x[0] and a <= x[1] <= b for c, a, b in H.get(r["strain"], [])) for x in bw)
    bych = collections.Counter(x[0] for x in bw)
    other = [b for d, b in st_all[r["strain"]] if d != r["dataset"]]
    rows.append(dict(strain=r["strain"], dataset=r["dataset"], votes=len(L), between=r["between"], between_votes=len(bw), dataset_median=f"{ds_med[r['dataset']]:.3f}",
                     strain_other_datasets=len(other), strain_other_median=f"{statistics.median(other):.3f}" if other else "", between_in_H=inH,
                     chromosomes_with_between=len(bych), top_chromosome=f"{bych.most_common(1)[0][0]}:{bych.most_common(1)[0][1]}" if bw else "",
                     identity_verdict=r["verdict"], fits_own_label=r["expected_agree"]))
with open(OUT, "w") as o:
    o.write("\t".join(rows[0]) + "\n")
    o.writelines("\t".join(str(x) for x in d.values()) + "\n" for d in rows)
log(f"all pairs: between share median {statistics.median(float(r['between']) for r in T):.3f}; wrote {OUT}")
