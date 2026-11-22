"""The page for collaborators: every wrong sample label and every GeneNetwork genotype change, one row per action.

Reads the identity tables (expression, ENA RNA-seq, BC-BXD, our BAMs), the GeneNetwork v2 change log and the anomalies.
Strength as in the main page: sites net for the found strain over the label (expression genes, read markers); expression
'no match': genes below the dataset's median sample. Tiers strong >= 50 genes / 1000 markers, medium >= 10 / 100.
Usage: fix_page.py <main_page_url> <out.html> <truth.txt>
"""
import bisect, csv, gzip, html, json, sys
from collections import Counter

URL, OUT, TRUTH = sys.argv[1:4]
C = "cis_eqtl/corr"
tsv = lambda p: list(csv.DictReader(gzip.open(p, "rt") if p.endswith(".gz") else open(p), delimiter="\t"))
GT, MT = (50, 10), (1000, 100)
tier = lambda v, t: "strong" if v >= t[0] else "medium" if v >= t[1] else "weak"

# expression samples in GeneNetwork datasets
J = json.load(gzip.open(f"{C}/expr_identify.json.gz", "rt"))
DS = {r["name"]: r for r in tsv(f"{C}/gn_dataset_info.tsv")}
expr = []
for p in J["pairs"]:
    m, n = J["median"][p["d"]], len(p["votes"])
    k = "unclear" if p["v"] == "UNCLEAR" else "label wrong" if p["ba"] >= m - 0.1 else "no match"
    st = round(n * ((m - p["own"]) if k == "no match" else (p["ba"] - p["own"])))
    d = DS[p["d"]]
    find = f"is {p['best']}" if k == "label wrong" else "matches no GeneNetwork strain" if k == "no match" else f"unclear, nearest {p['best']}"
    expr.append(dict(dataset=p["d"], gn=f"GN{d['id']}", tissue=d["tissue"].replace(" mRNA", ""), full=d["full_name"], sample=p["s"], finding=find, kind=k,
                     strength=st, tier="weak" if k == "unclear" else tier(st, GT), genes=n, own=p["own"], best=p["best"], best_agree=p["ba"], median=m))
# reads and DNA of other projects
def ids(src, idf, runf, owner):
    R = {r["run"]: r for r in tsv(runf)}
    ok = sorted(float(r["expected_agree"]) for r in tsv(idf) if r["verdict"] == "OK")
    med, out = ok[len(ok) // 2], []
    for r in tsv(idf):
        if r["verdict"] == "OK" or r["title_strain"] in ("C57BL/6J", "DBA/2J"):
            continue
        ba, sa, n, lab = float(r["best_agree"]), float(r["second_agree"]), int(r["markers"]), r["title_strain"]
        own = float(r["expected_agree"]) if r["expected_agree"] else None
        if r["verdict"] == "NOT_IN_GN" and lab.startswith("BXD") and ba < 0.97:
            continue                                  # new lines without a GeneNetwork column
        if own is not None:
            find = f"is {r['best']}" if r["verdict"] == "SWAP" and ba >= 0.95 else "matches no strain" if r["verdict"] == "SWAP" else f"unclear, nearest {r['best']}"
            st = round(n * ((med - own) if find == "matches no strain" else (ba - own)))   # no match: shortfall below a typical sample
        elif ba >= 0.97:
            st = None if ba - sa < 0.002 else round(n * (ba - sa))
            find = (f"old name of {r['best']}, not an error" if lab.startswith("BXD") else f"is {r['best']}" + (f" or {r['second']}" if st is None else ""))
        else:
            st, find = round(n * (med - ba)), "not a BXD"
        run = R.get(r["sample"], {})
        out.append(dict(source=src, owner=owner, project=run.get("project", ""), run=r["sample"], specimen=run.get("title", ""), label=lab, finding=find,
                        strength=st, tier="not measured" if st is None else "weak" if find.startswith("unclear") else tier(st, MT), markers=n,
                        own=own, best=r["best"], best_agree=ba))
    print(f"{src}: rows not OK {len(out)}, median OK sample {med:.4f}", file=sys.stderr)
    return out
seq = (ids("BC-BXD whole genomes (2023)", f"{C}/bcbxd_identify.tsv", f"{C}/bcbxd_runs.tsv", "David Ashbrook")
       + ids("Our 10x libraries (GATK)", f"{C}/gatk_bam_identify.tsv", f"{C}/gatk_runs_bam.tsv", "David Ashbrook")
       + ids("Public RNA-seq (ENA)", f"{C}/rna_identify.tsv", f"{C}/rna_runs.tsv", "the submitting labs"))
# GeneNetwork genotype file
L = tsv(f"{C}/v2_gn.log.tsv")
A = json.load(open("delivery/anomalies.json"))
dup = [p for p in A["gn_pairs"] if "BXD194" in p[:2]]
runs = {}
for x in L:
    if x["strain"] == "BXD194":
        continue
    k = (x["strain"], x["chr"], x["from"], x["to"], x["reason"])
    runs.setdefault(k, []).append((float(x["mb"]), x["marker"]))
geno = [dict(strain=q, chr=c, start_mb=min(m for m, _ in v), end_mb=max(m for m, _ in v), markers=len(v), first=v[0][1], change=f"{a} to {b}",
             evidence=why.split(",")[0], genes=", ".join(g.strip() for g in why.split(",")[1:] if g.strip())[:80]) for (q, c, a, b, why), v in runs.items()]
geno.sort(key=lambda r: (-r["markers"], r["strain"]))
n194 = sum(x["strain"] == "BXD194" for x in L)
# checks
if sum(r["markers"] for r in geno) + n194 != len(L):
    sys.exit("FATAL: genotype rows do not add up to the change log")
if len(expr) != len(J["pairs"]) or not dup:
    sys.exit(f"FATAL: expression rows {len(expr)} of {len(J['pairs'])}, BXD194 duplicate pair {dup}")
G194 = [r for r in tsv(f"{C}/gatk_bam_identify.tsv") if r["title_strain"] == "BXD194"]
if len(G194) != 1:
    sys.exit(f"FATAL: {len(G194)} BXD194 rows in gatk_bam_identify.tsv")
# BXD194 and BXD87: each DNA against each column
rows = [l.rstrip("\n").split("\t") for l in open(TRUTH) if not l.startswith(("#", "@"))]
def seg(q):
    d = {}
    for x in tsv(f"calls/gatk/gatk.{q}_RwwJ.seg.tsv"):
        if x["method"] == "gatk_w100k" and x["call"] in ("B", "D"):
            d.setdefault(x["chr"], []).append((int(x["start"]), int(x["end"]), x["call"]))
    return {c: ([a for a, _, _ in sorted(L)], sorted(L)) for c, L in d.items()}
def call(d, c, p):
    st, L = d.get(c, ((), ())); k = bisect.bisect_right(st, p) - 1
    return L[k][2] if k >= 0 and L[k][1] >= p else None
cross = []
for q in ("BXD194", "BXD87"):
    d = seg(q)
    for col in ("BXD194", "BXD87"):
        j = rows[0].index(col)
        v = [(call(d, "chr" + f[0], int(round(float(f[3]) * 1e6))), f[j]) for f in rows[1:]]
        v = [(a, b) for a, b in v if a and b in ("B", "D")]
        cross.append(dict(dna=q, col=col, n=len(v), agree=sum(a == b for a, b in v)))
print("BXD194/BXD87 DNA vs columns: " + "; ".join(f"{x['dna']} DNA vs {x['col']} {x['agree']}/{x['n']}" for x in cross), file=sys.stderr)
D = dict(url=URL, expr=expr, seq=seq, geno=geno, log=L, b194=dict(markers=n194, twin=dup[0][0], agree=dup[0][2], over=dup[0][3], own=float(G194[0]["expected_agree"]), dna=int(G194[0]["markers"]), cross=cross),
         tiers=dict(genes=GT, markers=MT), datasets=len({r["dataset"] for r in expr}),
         pairs=sum(1 for _ in tsv(f"{C}/expr_identify.tsv")), checked=len({r["dataset"] for r in tsv(f"{C}/expr_identify.tsv")}), kinds=Counter(r["kind"] for r in expr))
tpl = open("cis_eqtl/scripts/fix_page.html").read()
open(OUT, "w").write(tpl.replace("/*DATA*/null", json.dumps(D, separators=(",", ":"))))
print(f"expression rows {len(expr)} in {D['datasets']} datasets ({dict(D['kinds'])}); sequencing rows {len(seq)}; genotype runs {len(geno)} "
      f"({len(L) - n194} markers) + BXD194 ({n194}); wrote {OUT}", file=sys.stderr)
