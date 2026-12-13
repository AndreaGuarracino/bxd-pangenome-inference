#!/usr/bin/env python3
# Expression of the genes in and around the chr3 and chr6 DBA/2J inversions, in every GN expression dataset we hold (user 2026-12-11).
# Datasets: cis_eqtl/data/api and api_extra (<id>.expr.tsv: strain means per probe set; <id>.traits.json: probe Chr/Mb on mm10, Symbol, GN LRS and peak).
# Strain genotype at an inversion = our final call over it (calls/final, >= 95% of the inversion); H strains left out.
# Missing values: empty, NA, None, x (GN writes x); any other text stops the run.
# Per probe set from 5 Mb before to 5 Mb after each inversion: Welch t test of the strain means, D strains against B strains (>= 5 strains each).
# Probe sets whose strain means span less than 0.01 are left out (unexpressed genes in RNA-seq gave t of -5.9 with a difference of 0.00, 2026-12-11).
# Benjamini-Hochberg q over all probe sets tested. In these strains the inversion has the same genotype pattern as its flanks (Flavia 2026-12-11),
# so a difference here is a cis effect of the region, not of the inversion itself; probe sets with a D SNP in the probe can also read lower in D (array artifact).
# Check: strains matched to calls (FATAL if fewer than 50 across all datasets), and at least one flank probe set with p < 1e-6 (known strong cis eQTLs in the flanks: Klra/Klrb, Gnb4, Trpc3).
# Usage: inv_expr.py <repo> <out.tsv>
import sys, os, re, json, glob, collections, math
from scipy import stats
R, out = sys.argv[1:3]; FL = 5_000_000
INV = {"3": (28849036, 31719001), "6": (132799312, 132987566)}
short = lambda n: "BXD24_Cep290" if "Cep290" in n else re.sub(r"^BXD0*", "BXD", n.split("_")[0])
call = {c: {} for c in INV}
for f in glob.glob(f"{R}/calls/final/final.*.seg.tsv"):
    s = os.path.basename(f)[6:-8]; bp = {c: collections.Counter() for c in INV}
    for l in open(f):
        t = l.rstrip("\n").split("\t")
        if t[0] == "final" and t[1][3:] in INV:
            a, b = INV[t[1][3:]]; bp[t[1][3:]][t[4]] += max(0, min(int(t[3]), b) - max(int(t[2]), a))
    for c, (a, b) in INV.items():
        k, n = bp[c].most_common(1)[0]
        if n < 0.95 * (b - a): sys.exit(f"FATAL: {s} chr{c} has no call over 95% of the inversion")
        call[c][short(s)] = k
names = {}
for d in ("api", "api_extra"):
    for l in open(f"{R}/cis_eqtl/data/{d}/summary.tsv"):
        t = l.rstrip("\n").split("\t")
        if t[0] != "id": names[t[1]] = t[-1]
rows = []; matched = set(); nds = 0; flat = 0
for ef in sorted(glob.glob(f"{R}/cis_eqtl/data/api/*.expr.tsv") + glob.glob(f"{R}/cis_eqtl/data/api_extra/*.expr.tsv")):
    ds = os.path.basename(ef)[:-9]; tr = {t["Name"]: t for t in json.load(open(ef[:-9] + ".traits.json"))}
    with open(ef) as f:
        h = f.readline().rstrip("\n").split("\t"); cols = [(i, x) for i, x in enumerate(h) if x in call["3"]]
        if not cols: continue
        nds += 1; matched |= {x for _, x in cols}
        for l in f:
            t = l.rstrip("\n").split("\t"); m = tr.get(t[0])
            if not m or str(m.get("Chr")) not in INV or m.get("Mb") is None: continue
            c = str(m["Chr"]); p = float(m["Mb"]) * 1e6; a, b = INV[c]
            if not a - FL <= p <= b + FL: continue
            g = {"B": [], "D": []}
            for i, x in cols:
                if i < len(t) and t[i] not in ("", "NA", "None", "x") and call[c][x] in g: g[call[c][x]].append(float(t[i]))
            if min(len(g["B"]), len(g["D"])) < 5: continue
            if max(g["B"] + g["D"]) - min(g["B"] + g["D"]) < 0.01: flat += 1; continue   # no variation across strains (unexpressed genes in RNA-seq): t is meaningless
            tt = stats.ttest_ind(g["D"], g["B"], equal_var=False)
            if math.isnan(tt.pvalue): continue
            reg = "inside" if a <= p <= b else "left" if p < a else "right"
            rows.append([ds, names.get(ds, "."), t[0], m.get("Symbol") or ".", "chr" + c, m["Mb"], reg, len(g["B"]), len(g["D"]),
                         sum(g["D"]) / len(g["D"]) - sum(g["B"]) / len(g["B"]), tt.statistic, tt.pvalue, str(m.get("Peak Chr")), m.get("Peak Mb") or ".", m.get("LRS") or "."])
print(f"datasets with BXD strain columns {nds}, strains matched to calls {len(matched)}, probe sets tested {len(rows)}, left out with a range < 0.01 across strains {flat}", file=sys.stderr)
if len(matched) < 50: sys.exit(f"FATAL: only {len(matched)} strains matched to calls")
rows.sort(key=lambda r: r[11]); n = len(rows); q = [0.0] * n; prev = 1.0
for i in range(n - 1, -1, -1): prev = min(prev, rows[i][11] * n / (i + 1)); q[i] = prev
fl = [r for r in rows if r[6] != "inside" and r[11] < 1e-6]
if not fl: sys.exit("FATAL: no flank probe set with p < 1e-6: the test or the strain matching is wrong")
with open(out, "w") as o:
    o.write("dataset\tdataset_name\tprobe\tsymbol\tchrom\tmb_mm10\tregion\tn_B\tn_D\tdiff_D_minus_B\tt\tp\tq_BH\tGN_peak_chr\tGN_peak_mb\tGN_LRS\n")
    for r, qq in zip(rows, q): o.write("\t".join(map(str, r[:12] + [qq] + r[12:])) + "\n")
for c in INV:
    for reg in ("left", "inside", "right"):
        s = [(r, qq) for r, qq in zip(rows, q) if r[4] == "chr" + c and r[6] == reg]
        print(f"chr{c} {reg}: probe sets {len(s)}, q < 0.05 {sum(qq < 0.05 for _, qq in s)}, genes with q < 0.05 {len({r[3] for r, qq in s if qq < 0.05})}", file=sys.stderr)
