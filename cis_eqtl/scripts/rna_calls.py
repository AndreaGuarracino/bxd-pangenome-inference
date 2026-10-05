"""B/D calls from RNA-seq reads at the founder SNPs (C57BL/6J 0/0 = B, DBA/2J 1/1 = D in the GATK calls).

Per run: reads with the B allele (REF) and with the D allele (the site's ALT) at each covered site, summed in WIN bp windows.
Call per window: B when D reads <= MAXF of B+D, D when >= 1-MAXF, H when between 0.3 and 0.7, else U; fewer than MIN reads U.
Runs of one strain are pooled into rna.<strain>.seg.tsv (equal neighbours merge); per-run windows go to <out_dir>/rna_windows.tsv.gz.
Check: C57BL/6J runs call B and DBA/2J runs call D in >= 0.95 of called windows, else FATAL.
Usage: rna_calls.py <rna_runs.tsv> <founder.vcf.gz> <counts_dir> <win_bp> <min_reads> <max_frac> <out_dir>
"""
import csv, gzip, os, sys
from collections import defaultdict
import builtins as _b, gzip as _gz
open = lambda p, m="r", **k: _gz.open(p, m if "b" in m else m.replace("r", "rt").replace("w", "wt"), **k) if str(p).endswith(".gz") else _b.open(p, m, **k)   # .gz read and written transparently
RUNS, VCF, CD, WIN, MIN, MAXF, OD = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5]), float(sys.argv[6]), sys.argv[7]
os.makedirs(OD, exist_ok=True)
alt = {}
with gzip.open(VCF, "rt") as f:
    for l in f:
        if l[0] != "#":
            c, p, _, r, a = l.split("\t", 5)[:5]
            alt[(c, int(p))] = a
print(f"founder sites {len(alt)}", file=sys.stderr)


def call(b, d):
    n = b + d
    return "U" if n < MIN else "B" if d <= MAXF * n else "D" if d >= (1 - MAXF) * n else "H" if 0.3 <= d / n <= 0.7 else "U"


runs = [r for r in csv.DictReader(open(RUNS), delimiter="\t") if os.path.exists(f"{CD}/{r['run']}.counts.tsv.gz")]
print(f"runs with counts {len(runs)}", file=sys.stderr)
pool = defaultdict(lambda: defaultdict(lambda: [0, 0]))             # strain -> (chr, window) -> B, D
wo = gzip.open(f"{OD}/rna_windows.tsv.gz", "wt")
wo.write("project\trun\tstrain\tchr\tstart\tend\tsites\tB_reads\tD_reads\tcall\n")
ctl = defaultdict(lambda: [0, 0])
for r in runs:
    W = defaultdict(lambda: [0, 0, 0])
    other = tot = 0
    with gzip.open(f"{CD}/{r['run']}.counts.tsv.gz", "rt") as f:
        for l in f:
            c, p, ref, alts, ad = l.rstrip("\n").split("\t")
            a = alt.get((c, int(p)))
            if a is None:
                continue
            al, n = alts.split(","), [int(x) for x in ad.split(",")]
            d = n[1 + al.index(a)] if a in al else 0
            w = W[(c, int(p) // WIN)]
            w[0] += 1
            w[1] += n[0]
            w[2] += d
            tot += sum(n)
            other += sum(n) - n[0] - d
    called = 0
    for (c, k), (s, b, d) in sorted(W.items()):
        v = call(b, d)
        called += v != "U"
        wo.write(f"{r['project']}\t{r['run']}\t{r['strain']}\t{c}\t{k * WIN}\t{(k + 1) * WIN}\t{s}\t{b}\t{d}\t{v}\n")
        P = pool[r["strain"]][(c, k)]
        P[0] += b
        P[1] += d
        if r["strain"] in ("C57BL/6J", "DBA/2J") and v in "BD":
            ctl[r["strain"]][0] += 1
            ctl[r["strain"]][1] += v == ("B" if r["strain"] == "C57BL/6J" else "D")
    print(f"{r['run']} {r['strain']:9s} windows {len(W)}, called {called}, reads at sites {tot}, other allele {other / max(tot, 1):.4f}", file=sys.stderr)
wo.close()
for s, L in pool.items():
    if s in ("C57BL/6J", "DBA/2J"):
        continue
    segs = []
    for (c, k), (b, d) in sorted(L.items()):
        v = call(b, d)
        if v == "U":
            continue
        if segs and segs[-1][0] == c and segs[-1][3] == v and segs[-1][2] == k * WIN:
            segs[-1][2] = (k + 1) * WIN
        else:
            segs.append([c, k * WIN, (k + 1) * WIN, v])
    with open(f"{OD}/rna.{s}.seg.tsv", "w") as o:
        o.write("method\tchr\tstart\tend\tcall\n")
        o.writelines(f"rna_w{WIN // 1000}k\t{c}\t{a}\t{b - 1}\t{v}\n" for c, a, b, v in segs)
for s, (n, ok) in ctl.items():
    print(f"control {s}: called windows {n}, expected founder {ok / max(n, 1):.4f}", file=sys.stderr)
    if ok < 0.95 * n:
        sys.exit(f"FATAL: control {s} calls its own founder in only {ok}/{n} windows")
print(f"strains written {sum(1 for s in pool if s not in ('C57BL/6J', 'DBA/2J'))}", file=sys.stderr)
