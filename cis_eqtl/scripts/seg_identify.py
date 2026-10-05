"""Which GeneNetwork strain is each sample? Its B/D segments against every strain at every marker.

Per sample (one <src>.<sample>.seg.tsv): agreement with each GeneNetwork column at markers where both call B or D;
best, second, and the expected strain (runs.tsv 'strain', or 'BXD<N>' from a title like 'T89-7220').
Verdict: OK when expected is within 0.002 of best (sister lines tie); SWAP when expected is >= 0.05 below best;
NOT_IN_GN when expected has no GeneNetwork column; else UNCLEAR. F1 columns are left out.
Usage: seg_identify.py <truth.geno> <seg_dir> <src> <runs.tsv> <out.tsv>
"""
import bisect, csv, glob, os, re, sys
from collections import defaultdict
import builtins as _b, gzip as _gz
open = lambda p, m="r", **k: _gz.open(p, m if "b" in m else m.replace("r", "rt").replace("w", "wt"), **k) if str(p).endswith(".gz") else _b.open(p, m, **k)   # .gz read and written transparently
G, SD, SRC, RUNS, OUT = sys.argv[1:6]
hdr, mk = None, []
for l in open(G):
    if l[0] in "#@" or not l.strip():
        continue
    f = l.rstrip("\n").split("\t")
    if hdr is None:
        hdr = f
    else:
        mk.append(("chr" + f[0], int(round(float(f[3]) * 1e6)), f))
cols = [(j, s) for j, s in enumerate(hdr[4:], 4) if s.startswith("BXD") and "x" not in s]   # F1 columns left out
exp = {}
for r in csv.DictReader(open(RUNS), delimiter="\t"):
    m = re.match(r"T(\d+[ab]?)-", r["title"])
    exp[r["run"]] = r["strain"] if not r["strain"].startswith("UTseq") else f"BXD{m.group(1)}" if m else r["title"].split("-")[0]
o = open(OUT, "w")
o.write("sample\ttitle_strain\tmarkers\tbest\tbest_agree\tsecond\tsecond_agree\texpected_agree\tverdict\n")
n = defaultdict(int)
for fn in sorted(glob.glob(f"{SD}/{SRC}.*.seg.tsv")):
    q = os.path.basename(fn)[len(SRC) + 1:-8]
    S = defaultdict(list)
    for r in csv.DictReader(open(fn), delimiter="\t"):
        S[r["chr"]].append((int(r["start"]), int(r["end"]), r["call"]))
    st_ = {c: [a for a, _, _ in L] for c, L in S.items()}
    calls = []
    for c, p, f in mk:
        k = bisect.bisect_right(st_.get(c, []), p) - 1
        v = S[c][k][2] if k >= 0 and S[c][k][1] >= p else "U"
        if v in "BD":
            calls.append((v, f))
    if len(calls) < 1000:
        print(f"{q}: only {len(calls)} markers called, skipped", file=sys.stderr)
        n["skipped"] += 1
        continue
    sc = []
    for j, s in cols:
        both = [(v, f[j]) for v, f in calls if f[j] in "BD"]
        if len(both) >= 1000:
            sc.append((sum(v == g for v, g in both) / len(both), s))
    sc.sort(reverse=True)
    e = exp.get(q, "?")
    ea = next((a for a, s in sc if s == e), None)
    v = "NOT_IN_GN" if ea is None else "OK" if sc[0][0] - ea <= 0.002 else "SWAP" if sc[0][0] - ea >= 0.05 else "UNCLEAR"
    n[v] += 1
    o.write(f"{q}\t{e}\t{len(calls)}\t{sc[0][1]}\t{sc[0][0]:.4f}\t{sc[1][1]}\t{sc[1][0]:.4f}\t{'' if ea is None else f'{ea:.4f}'}\t{v}\n")
o.close()
print(f"verdicts {dict(n)}", file=sys.stderr)
if not n["OK"]:
    sys.exit("FATAL: no sample identified")
