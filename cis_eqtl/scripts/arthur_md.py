"""Corrections for GeneNetwork, as a Markdown brief plus a per-gene vote table, for the GN team (Arthur Centeno).

Only what changes in GeneNetwork: expression samples to relabel or to drop, and the BXD194 genotype column.
Usage: arthur_md.py <truth.txt> <out.md>   (one file: brief, then every vote as a TSV appendix)
Checks: every listed pair has its votes; agreement counts recomputed from the votes equal expr_identify.json.
"""
import csv, gzip, json, re, sys

TRUTH, MD = sys.argv[1:3]
C = "cis_eqtl/corr"
OUT = "/lustre/isaac24/proj/UTHSC0007/guarracino/t2t-mouse/vg-haplotypes"
J = json.load(gzip.open(f"{C}/expr_identify.json.gz", "rt"))
DS = {r["name"]: r for r in csv.DictReader(open(f"{C}/gn_dataset_info.tsv"), delimiter="\t")}
pairs = {(r["strain"], r["dataset"]): r for r in csv.DictReader(open(f"{C}/expr_identify.tsv"), delimiter="\t")}
STRONG = 50
rel, drop, keep194 = [], [], []
for p in J["pairs"]:
    m, n = J["median"][p["d"]], len(p["votes"])
    k = "unclear" if p["v"] == "UNCLEAR" else "relabel" if p["ba"] >= m - 0.1 else "drop"
    st = round(n * ((m - p["own"]) if k == "drop" else (p["ba"] - p["own"])))
    if k == "unclear" or st < STRONG:
        continue
    own = (sum(v[3] == v[4] for v in p["votes"] if v[4] in ("B", "D")), sum(v[4] in ("B", "D") for v in p["votes"]))
    best = (sum(v[3] == v[5] for v in p["votes"] if v[5] in ("B", "D")), sum(v[5] in ("B", "D") for v in p["votes"]))
    row = dict(p=p, gn=f"GN{DS[p['d']]['id']}", full=DS[p["d"]]["full_name"], n=n, own=own, best=best, med=m, dup=pairs.get((p["best"], p["d"])))
    (keep194 if p["s"] == "BXD194" else rel if k == "relabel" else drop).append(row)
for r in rel + drop + keep194:   # agreement from the votes must match the stored shares
    p = r["p"]
    if abs(r["own"][0] / r["own"][1] - p["own"]) > 0.00006 or (r in rel and abs(r["best"][0] / r["best"][1] - p["ba"]) > 0.00006):
        sys.exit(f"FATAL: {p['s']} {p['d']}: votes give {r['own']} and {r['best']}, stored {p['own']} and {p['ba']}")
rows = [l.rstrip("\n").split("\t") for l in open(TRUTH) if not l.startswith(("#", "@"))]
a, b = rows[0].index("BXD194"), rows[0].index("BXD87")
both = [(x[a], x[b]) for x in rows[1:] if x[a] in ("B", "D") and x[b] in ("B", "D")]
same = sum(x == y for x, y in both)
pc = lambda x, n: f"{x:,} of {n:,} ({100 * x / n:.2f}%)"
X = json.loads(re.search(r"const D = (\{.*?\});\n", open("delivery/bxd-label-corrections.html").read()).group(1))["b194"]["cross"]   # DNA vs columns, from fix_page.py
cx = lambda q, c: next(pc(x["agree"], x["n"]) for x in X if x["dna"] == q and x["col"] == c)
L = [f"# GeneNetwork corrections, BXD (Andrea Guarracino, 2026-10-21)", "",
     "Scope: sections 1-3 are the changes inside GeneNetwork; section 4 lists the rows of the HTML page that are samples outside GN and need no GN change.", "",
     "## 1. Genotype file BXD_current_rev050423.txt: remove the BXD194 column", "",
     f"- The BXD194 column equals the BXD87 column at {pc(same, len(both))} markers where both are B or D.",
     f"- DNA of BXD194 (our 10x reads, GATK) agrees with the BXD194 column at {cx('BXD194', 'BXD194')} markers and with BXD87 at {cx('BXD194', 'BXD87')}; DNA of BXD87 agrees with the BXD87 column at {cx('BXD87', 'BXD87')}.",
     "- So the column holds BXD87 genotypes. Correct BXD194 genotypes are not in the file; remove the column until they are.", "",
     "## 2. Expression datasets: samples of another strain", "",
     "In the dataset named, the sample carrying the current label is the strain in the fixed label.", "",
     "| GN id | dataset | current label | fixed label | cis-eQTL votes | agree with current | agree with fixed | sample labelled with the fixed strain | action |",
     "|---|---|---|---|---|---|---|---|---|"]
for r in sorted(rel, key=lambda r: (r["gn"], r["p"]["s"])):
    p = r["p"]
    d = r["dup"]
    other = "none" if not d else f"{d['verdict']}, agrees with its label at {100 * float(d['expected_agree']):.2f}%"
    act = "relabel" if not d else "swap the two labels" if d["verdict"] == "SWAP" and d["best"] == p["s"] else f"second {p['best']} animal: relabel and treat as a replicate, or drop" if d["verdict"] == "OK" else "ask Andrea"
    L.append(f"| {r['gn']} | {p['d']} | {p['s']} | {p['best']} | {r['n']} | {pc(*r['own'])} | {pc(*r['best'])} | {other} | {act} |")
L += ["", "BXD68 samples that are BXD34, and BXD77 samples that are BXD75, recur in liver datasets from different groups, while each dataset also has a correct BXD34 and BXD75 sample: this points to the animals (colony labels) rather than to data entry.", "",
      "## 3. Expression datasets: these samples match no GN strain (remove or flag)", "",
      "| GN id | dataset | label | cis-eQTL votes | agree with label | a typical sample of this dataset agrees at |", "|---|---|---|---|---|---|"]
G65 = next(r for r in csv.DictReader(open(f"{C}/gatk_bam_identify.tsv"), delimiter="\t") if r["sample"] == "BXD65b_RwwJ")
for r in sorted(drop, key=lambda r: (r["p"]["s"], r["gn"])):
    p = r["p"]
    L.append(f"| {r['gn']} | {p['d']} | {p['s']} | {r['n']} | {pc(*r['own'])} | {100 * r['med']:.2f}% |")
L += ["", f"The GN BXD65b column is right: DNA of BXD65b (our 10x reads) agrees with it at {100 * float(G65['expected_agree']):.2f}% of {int(G65['markers']):,} markers. These BXD65b samples are other animals."]
for r in keep194:
    L += ["", f"Keep the BXD194 sample in {r['gn']} ({r['p']['d']}): it agrees with the BXD194 column at {pc(*r['own'])} only because that column holds BXD87 genotypes (section 1). Judge it again once the column is fixed."]
SEQ = json.loads(re.search(r"const D = (\{.*?\});\n", open("delivery/bxd-label-corrections.html").read()).group(1))["seq"]
WHAT = {"Our": "10x DNA library (our sequencing)", "Public": "public RNA-seq run (SRA/ENA, another lab)", "BC-BXD": "whole genome, /lustre/isaac24/proj/UTHSC0007/BC-BXD-WGS_Dec_2023/BXD on ISAAC"}
out = [r for r in SEQ if r["tier"] == "strong" and not r["finding"].startswith(("old name", "unclear"))]
L += ["", "## 4. Rows of the HTML page that are not GN samples (no GN change)", "",
      f"The page mixes these {len(out)} rows with the GN rows in the same tables; only rows whose Source names a GN dataset (GNxxx) are GN samples.", "",
      "| sample | what it is | label on the sample | finding | markers | note |", "|---|---|---|---|---|---|"]
for r in sorted(out, key=lambda r: r["source"]):
    note = "fails only because of the wrong GN BXD194 column (section 1)" if r["label"] == "BXD194" else "label error at the sample's source"
    L.append(f"| {r['run'] if not r['source'].startswith('Our') or r['specimen'] == r['run'] else r['specimen'].split(',')[0]} | {WHAT[r['source'].split()[0]]} | {r['specimen'] or r['label']} | {r['finding']} | {r['markers']:,} | {note} |")
L += ["", "## How each row was decided", "",
      "- Strong cis-eQTL: probe sets whose cis peak has -logP >= 15 and whose genome-wide peak in GN lies on the same chromosome within 5 Mb.",
      "- At each such gene, strains are split into a B group and a D group by their sequenced genotype at the gene (k-mer calls from our short reads, v2, the strain itself left out); the gene votes only when the two group means are at least 3 pooled sd apart.",
      "- A sample's vote is B or D by the nearer group mean. Its votes are compared with every GN genotype column at the marker nearest each gene.",
      "- Relabel: the sample agrees with another strain's column within 10 percentage points of a typical sample of the dataset with its own label, and at least 50 more cis-eQTL agree with the fixed strain than with the current label.",
      "- No match: no column agrees within 10 percentage points of a typical sample of the dataset, and the sample agrees with its label at least 50 cis-eQTL below a typical sample.",
      "- Section 4 rows: reads called B or D at C57BL/6J vs DBA/2J SNPs (1 Mb windows for RNA-seq and BC-BXD genomes, GATK calls for the 10x libraries), compared with every GN column at the GN markers; the same rules with markers in place of cis-eQTL and a threshold of 1,000 markers.", "",
      "## Files", "",
      "- Appendix below: every vote behind every row above (dataset, sample, chr, Mb, gene, expression vote, GN genotype of the current label, GN genotype of the best-matching strain), as TSV.",
      f"- On ISAAC (`{OUT}`): `cis_eqtl/data/api` and `cis_eqtl/data/api_extra` hold the GN expression data as downloaded through the GN API; `geno.txt` is BXD_current_rev050423.txt."]
L += ["", "## Appendix: votes", "", "```tsv", "gn_id\tdataset\tsample\tchr\tmb\tgene\texpression_vote\tgn_current\tgn_best\tbest_strain"]
for r in rel + drop + keep194:
    p = r["p"]
    L += [f"{r['gn']}\t{p['d']}\t{p['s']}\t{v[0]}\t{v[1]}\t{v[2]}\t{v[3]}\t{v[4]}\t{v[5]}\t{p['best']}" for v in p["votes"]]
L += ["```"]
open(MD, "w").write("\n".join(L) + "\n")
print(f"relabel {len(rel)}, no match {len(drop)}, BXD194 kept {len(keep194)}; BXD194 = BXD87 at {same} of {len(both)}; wrote {MD}", file=sys.stderr)
