"""Corrections for GeneNetwork, one Markdown file for the GN team (Arthur Centeno): sample-level fixes and the BXD194 column.

Two tables with the same columns: changes inside GN, and errors in samples outside GN (no GN change). Each row: error,
correction, evidence, and where its data are on ISAAC. Then the method, the paths, and every cis-eQTL vote as a TSV appendix.
Usage: arthur_md.py <truth.txt> <out.md>
Checks: agreement recomputed from the votes equals expr_identify.json; 16 GN sample rows and 18 outside rows, as on the page.
"""
import csv, gzip, json, re, sys

TRUTH, MD = sys.argv[1:3]
C = "cis_eqtl/corr"
OUT = "/lustre/isaac24/proj/UTHSC0007/guarracino/t2t-mouse/vg-haplotypes"
CE = f"{OUT}/cis_eqtl"
BC = "/lustre/isaac24/proj/UTHSC0007/BC-BXD-WGS_Dec_2023/BXD"
J = json.load(gzip.open(f"{C}/expr_identify.json.gz", "rt"))
DS = {r["name"]: r for r in csv.DictReader(open(f"{C}/gn_dataset_info.tsv"), delimiter="\t")}
pairs = {(r["strain"], r["dataset"]): r for r in csv.DictReader(open(f"{C}/expr_identify.tsv"), delimiter="\t")}
PAGE = json.loads(re.search(r"const D = (\{.*?\});\n", open("delivery/bxd-label-corrections.html").read()).group(1))
STRONG = 50
pc = lambda x, n: f"{x:,} of {n:,} ({100 * x / n:.2f}%)"
cnt = lambda vs, j: (sum(v[3] == v[j] for v in vs if v[j] in ("B", "D")), sum(v[j] in ("B", "D") for v in vs))
gn_rows = []
for p in J["pairs"]:
    m, n = J["median"][p["d"]], len(p["votes"])
    k = "unclear" if p["v"] == "UNCLEAR" else "relabel" if p["ba"] >= m - 0.1 else "drop"
    if k == "unclear" or round(n * ((m - p["own"]) if k == "drop" else (p["ba"] - p["own"]))) < STRONG:
        continue
    own, best = cnt(p["votes"], 4), cnt(p["votes"], 5)
    if abs(own[0] / own[1] - p["own"]) > 0.00006 or (k == "relabel" and abs(best[0] / best[1] - p["ba"]) > 0.00006):
        sys.exit(f"FATAL: {p['s']} {p['d']}: votes give {own} {best}, stored {p['own']} {p['ba']}")
    where, data = f"GN{DS[p['d']]['id']} {p['d']}", f"`{CE}/data/api/{p['d']}.expr.tsv`"
    if p["s"] == "BXD194":
        err, fix = "agrees with no GN strain", "none now: the BXD194 column is wrong (row 1); check again once fixed"
        ev = f"{pc(*own)} cis-eQTL agree with BXD194; a typical sample of the dataset agrees at {100 * m:.2f}%"
    elif k == "drop":
        err, fix = "agrees with no GN strain: another animal", "remove or flag the sample"
        ev = f"{pc(*own)} cis-eQTL agree with {p['s']}; a typical sample of the dataset agrees at {100 * m:.2f}%"
    else:
        d = pairs.get((p["best"], p["d"]))
        err = f"is {p['best']}"
        fix = (f"swap with the sample labelled {p['best']}" if d and d["verdict"] == "SWAP" and d["best"] == p["s"]
               else f"second {p['best']} animal (the {p['best']} sample is right, {100 * float(d['expected_agree']):.2f}%): relabel as a {p['best']} replicate, or remove" if d
               else f"relabel as {p['best']}")
        ev = f"{pc(*best)} cis-eQTL agree with {p['best']}; {pc(*own)} with {p['s']}"
    gn_rows.append((p["s"], where, p["s"], err, fix, ev, data, p))
gn_rows.sort(key=lambda r: (r[3].startswith("agrees"), r[1], r[0]))
rows = [l.rstrip("\n").split("\t") for l in open(TRUTH) if not l.startswith(("#", "@"))]
a, b = rows[0].index("BXD194"), rows[0].index("BXD87")
both = [(x[a], x[b]) for x in rows[1:] if x[a] in ("B", "D") and x[b] in ("B", "D")]
same = sum(x == y for x, y in both)
X = PAGE["b194"]["cross"]
cx = lambda q, c: next(pc(x["agree"], x["n"]) for x in X if x["dna"] == q and x["col"] == c)
col194 = ("BXD194 column", "GN genotype file BXD_current_rev050423.txt", "BXD194", "holds the BXD87 genotypes", "remove the BXD194 column",
          f"BXD194 column = BXD87 column at {pc(same, len(both))} markers; BXD194 DNA agrees with the BXD194 column at {cx('BXD194', 'BXD194')}, with BXD87 at {cx('BXD194', 'BXD87')}; BXD87 DNA agrees with BXD87 at {cx('BXD87', 'BXD87')}",
          f"`{OUT}/geno.txt`; DNA calls `{OUT}/calls/gatk/gatk.BXD194_RwwJ.seg.tsv`, `gatk.BXD87_RwwJ.seg.tsv`")
# samples outside GN, as on the page
WHAT = {"Our": "our 10x DNA library", "Public": "public RNA-seq run (SRA/ENA)", "BC-BXD": "BC-BXD whole genome"}
WHO = {"Our": "fix the library label in our BAM/VCF records; no GN change", "Public": "the submitting lab; no GN change", "BC-BXD": "the BC-BXD data owner; no GN change"}
ext = []
for r in PAGE["seq"]:
    if r["tier"] != "strong" or r["finding"].startswith(("old name", "unclear")):
        continue
    kind = r["source"].split()[0]
    sample = r["specimen"].split(",")[0] if kind == "Our" and r["specimen"] != r["run"] else r["run"]
    if r["label"] == "BXD194":
        err, fix = "agrees with no GN strain", "none: fails only because the BXD194 column is wrong (row 1)"
    else:
        err, fix = r["finding"].replace("matches no strain", "agrees with no GN strain"), WHO[kind]
    n = r["markers"]
    if err.startswith("is "):
        ev = f"{pc(round(r['best_agree'] * n), n)} markers agree with {r['best']}; " + (f"{pc(round(r['own'] * n), n)} with {r['label']}" if r["own"] is not None else f"{r['label']} has no GN column")
    else:
        ev = f"{pc(round((r['own'] if r['own'] is not None else r['best_agree']) * n), n)} markers agree with " + (r["label"] if r["own"] is not None else f"the nearest strain, {r['best']}")
    data = {"Our": f"`{OUT}/calls/gatk/gatk.{r['run']}.seg.tsv`; reads `/lustre/isaac24/proj/UTHSC0007/data/BXD_extracted/{r['run']}`",
            "Public": f"`{CE}/rna/calls520/rna_windows.tsv.gz` (run {r['run']}); reads on ENA",
            "BC-BXD": f"`{CE}/bcbxd/calls/rna.{r['run']}.seg.tsv`; BAM `{BC}/bam/{r['run']}/sample.bwa.sort.bam`"}[kind]
    ext.append((sample, WHAT[kind] + (f" {r['project']}" if kind == "Public" else ""), r["specimen"] or r["label"], err, fix, ev, data))
ext.sort(key=lambda r: (r[1], r[0]))
H = ["| # | sample | where | current label | error | correction | evidence | data on ISAAC |", "|---|---|---|---|---|---|---|---|"]
row = lambda i, r: f"| {i} | {r[0]} | {r[1]} | {r[2]} | {r[3]} | {r[4]} | {r[5]} | {r[6]} |"
g65 = next(100 * float(r["expected_agree"]) for r in csv.DictReader(open(f"{C}/gatk_bam_identify.tsv"), delimiter="\t") if r["sample"] == "BXD65b_RwwJ")
L = ["# GeneNetwork corrections, BXD (Andrea Guarracino, 2026-10-21)", "",
     "Sample-level corrections only: whole samples and one whole genotype column; no single-marker genotype changes.", "",
     "## Table 1. Changes in GeneNetwork", ""] + H + [row(1, col194)] + [row(i + 2, r) for i, r in enumerate(gn_rows)]
L += ["", "Notes:",
      "- In GN854, GN887, GN1012 (and GN839 for BXD77) the BXD68 sample is BXD34 and the BXD77 sample is BXD75, while each dataset also has a correct BXD34 and BXD75 sample, in datasets from different groups: this points to the animals (colony labels), not to data entry.",
      f"- The GN BXD65b genotypes are right: our BXD65b 10x DNA agrees with the BXD65b column at {g65:.2f}%. The BXD65b expression samples above are other animals.", "",
      "## Table 2. Errors in samples outside GeneNetwork (no GN change)", "",
      "These rows were on the HTML page next to the GN rows; they are listed so every page row has its action.", ""] + H + [row(i + 1, r) for i, r in enumerate(ext)]
L += ["", "## How each row was decided", "",
      "- Expression samples (table 1): strong cis-eQTL = probe sets with cis -logP >= 15 whose genome-wide peak in GN is on the same chromosome within 5 Mb. At each gene, strains are split into B and D groups by their sequenced genotype at the gene (k-mer calls, the strain itself left out); the gene votes only if the group means are at least 3 pooled sd apart. A sample votes B or D by the nearer group mean, and its votes are compared with every GN genotype column at the marker nearest each gene.",
      "- DNA and RNA-seq samples (table 2, and row 1): reads called B or D at C57BL/6J vs DBA/2J SNPs (1 Mb windows for RNA-seq and BC-BXD, GATK calls for the 10x libraries), compared with every GN column at the GN markers.",
      "- 'is X': the sample agrees with column X within 10 percentage points of a typical sample with its own label, and by at least 50 cis-eQTL (or 1,000 markers) more than with its current label. 'agrees with no GN strain': no column comes that close, and the sample is at least 50 cis-eQTL (or 1,000 markers) below a typical sample.", "",
      "## Data on ISAAC", "",
      f"- Project directory: `{OUT}`.",
      f"- GN genotype file: `{OUT}/geno.txt` (= BXD_current_rev050423.txt, md5 faaad431ff63c79f245e20690f3c8446).",
      f"- GN expression data as downloaded from the GN API: `{CE}/data/api/<dataset>.expr.tsv` and `.traits.json`.",
      f"- Every cis-eQTL vote of every strain in every dataset: `{CE}/corr/multi_t15.votes.tsv.gz`; loci `{CE}/corr/multi_t15.loci.tsv`.",
      f"- 10x DNA calls per strain: `{OUT}/calls/gatk/gatk.<strain>.seg.tsv` (columns method, chr, start, end, call B/D).",
      f"- Public RNA-seq calls: `{CE}/rna/calls520/rna_windows.tsv.gz`; BC-BXD calls: `{CE}/bcbxd/calls/`; BC-BXD BAMs: `{BC}/bam/`.", "",
      "## Appendix: the cis-eQTL votes behind table 1", "",
      "Columns: GN id, dataset, sample, chr, Mb, gene, expression vote, GN genotype of the current label, GN genotype of the best-matching strain, that strain.", "",
      "```tsv", "gn_id\tdataset\tsample\tchr\tmb\tgene\texpression_vote\tgn_current\tgn_best\tbest_strain"]
for r in gn_rows:
    p = r[7]
    L += [f"GN{DS[p['d']]['id']}\t{p['d']}\t{p['s']}\t{v[0]}\t{v[1]}\t{v[2]}\t{v[3]}\t{v[4]}\t{v[5]}\t{p['best']}" for v in p["votes"]]
L += ["```"]
if len(gn_rows) != 16 or len(ext) != 18:
    sys.exit(f"FATAL: expected 16 GN sample rows and 18 outside rows, got {len(gn_rows)} and {len(ext)}")
open(MD, "w").write("\n".join(L) + "\n")
print(f"table 1: {1 + len(gn_rows)} rows; table 2: {len(ext)} rows; BXD194 = BXD87 at {same} of {len(both)}; wrote {MD}", file=sys.stderr)
