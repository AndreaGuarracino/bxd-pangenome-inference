#!/usr/bin/env python3
# Data of the page tab "Inversions" (user 2026-12-11): the chr3 and chr6 DBA/2J inversions, their genotype in each strain from the B/D segments and from the reads at the breakpoints,
# and the expression of the genes in and around them (inv_expr.py) with the founder SNPs inside the array probes (probe_snps.py).
# Rows kept: every probe set inside an inversion, and the probe sets with q < 0.05 in the 5 Mb flanks; genes: every gene with a probe set tested.
# Check: the breakpoint table has every strain once per inversion and its read call agrees with the segment call (inv = D or H) in every strain with both; counts printed.
# Usage: inv_page.py <inv_expr.tsv.gz> <probe_snps.tsv> <probe_seqs.fa.missing.tsv> <inv_bp_reads.tsv> <out.json>
import sys, csv, gzip, json, collections
ex, ps, mi, bp, out = sys.argv[1:6]
INV = [["chr3", 28849036, 31719001], ["chr6", 132799312, 132987566]]
rnaseq = lambda n: "rna-seq" in n.lower() or "rnaseq" in n.lower()
snp = {r["probe"]: f'{r["probes_with_snp"]}/{r["probes"]}' if int(r["probes_placed"]) else "not on mm10" for r in csv.DictReader(open(ps), delimiter="\t")}
snp.update({r["probe"]: "no sequence in GN" for r in csv.DictReader(open(mi), delimiter="\t")})
gen = collections.defaultdict(dict); conf = collections.Counter()
for r in csv.DictReader(open(bp), delimiter="\t"):
    c = r["inversion"].split("_")[0]
    if r["strain"] in gen[c]: sys.exit(f"FATAL: {r['strain']} twice at {c}")
    gen[c][r["strain"]] = [r["call_segments"], r["call_reads"], int(r["inverted_left"]) + int(r["inverted_right"]), int(r["normal_left"]) + int(r["normal_right"])]
    conf[c, r["call_segments"], r["call_reads"]] += 1
bad = {k: v for k, v in conf.items() if k[1] in "BDH" and k[2] != "." and (k[1] == "B") != (k[2] == "B")}
print("segment call x read call: " + ", ".join(f"{k[0]} {k[1]}>{k[2]} {v}" for k, v in sorted(conf.items())), file=sys.stderr)
if bad: sys.exit(f"FATAL: read and segment calls disagree: {bad}")
ds, dsi, genes, gi, rows = [], {}, [], {}, []
summ = collections.defaultdict(lambda: [0, 0, 0, 0])   # chrom region assay -> probe sets, q < 0.05, genes, genes with q < 0.05
gsets = collections.defaultdict(lambda: [set(), set()])
for r in csv.DictReader(gzip.open(ex, "rt"), delimiter="\t"):
    q, a = float(r["q_BH"]), "RNA-seq" if rnaseq(r["dataset_name"]) else "array"
    for k in ((r["chrom"], r["region"], a), (r["chrom"], r["region"], "all")):
        summ[k][0] += 1; summ[k][1] += q < 0.05; gsets[k][0].add(r["symbol"]); q < 0.05 and gsets[k][1].add(r["symbol"])
    g = (r["chrom"], r["symbol"])
    if g not in gi: gi[g] = len(genes); genes.append([r["chrom"], r["symbol"], r["region"], float(r["mb_mm10"]), 0, 0, 0, 0, 1.0, -1, 0, 0, 0])
    G = genes[gi[g]]; G[4] += 1; G[10] += a == "RNA-seq"
    if q < 0.05:
        G[5] += 1; G[6] += float(r["diff_D_minus_B"]) > 0; G[7] += float(r["diff_D_minus_B"]) < 0; G[11] += a == "RNA-seq"
        G[12] += a == "array" and snp.get(r["probe"], "0/").split("/")[0] not in ("0", "no sequence in GN", "not on mm10")
    if r["dataset"] not in dsi: dsi[r["dataset"]] = len(ds); ds.append(r["dataset_name"])
    if float(r["p"]) < G[8]: G[8], G[9] = float(r["p"]), dsi[r["dataset"]]
    if r["region"] == "inside" or q < 0.05:
        rows.append([gi[g], dsi[r["dataset"]], r["probe"], a, int(r["n_B"]), int(r["n_D"]), round(float(r["diff_D_minus_B"]), 3), float(f"{float(r['p']):.2e}"), float(f"{q:.2e}"),
                     snp.get(r["probe"]) if a == "array" else "", r["GN_peak_chr"], r["GN_peak_mb"]])
for k, v in gsets.items(): summ[k][2], summ[k][3] = len(v[0]), len(v[1])
chk = [r for r in rows if r[3] == "array" and r[8] < 0.05 and genes[r[0]][2] == "inside"]
print(f"datasets {len(ds)}, genes {len(genes)}, rows kept {len(rows)}; inside array probe sets with q < 0.05: {len(chk)}, SNP-checked {sum(r[9] is not None for r in chk)}", file=sys.stderr)
if any(r[9] is None for r in chk): sys.exit("FATAL: inside array probe sets with q < 0.05 lack the probe SNP check")
json.dump(dict(inv=INV, gen=gen, ds=ds, genes=genes, rows=rows, summ=[list(k) + v for k, v in sorted(summ.items())]), open(out, "w"), separators=(",", ":"))
print(f"wrote {out}", file=sys.stderr)
