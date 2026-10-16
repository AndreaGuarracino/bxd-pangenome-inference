"""Which GeneNetwork strain is each expression sample? Its cis-eQTL B/D votes against every strain.

Per (strain, dataset) with >= 20 votes in the loci file: agreement with each GeneNetwork column at the nearest marker, over the votes where that column is B or D.
Verdict as in seg_identify.py: OK when the label is within 0.002 of best; SWAP when >= 0.05 below best; else UNCLEAR.
Usage: expr_identify.py <truth.geno> <loci.tsv.gz> <out.tsv> [<out.json>]
out.json: median own agreement per dataset, and the votes of every pair not OK with GeneNetwork of the label and of the best strain.
"""
import bisect, csv, json, sys
from collections import defaultdict
import builtins as _b, gzip as _gz
open = lambda p, m="r", **k: _gz.open(p, m if "b" in m else m.replace("r", "rt").replace("w", "wt"), **k) if str(p).endswith(".gz") else _b.open(p, m, **k)   # .gz read and written transparently

GENO, LOCI, OUT = sys.argv[1:4]
JS = sys.argv[4] if len(sys.argv) > 4 else None
rows = [l.rstrip("\n").split("\t") for l in open(GENO) if l[0] not in "#@"]
cols, M = rows[0][4:], defaultdict(list)
for r in rows[1:]:
    M[r[0]].append((float(r[3]), r[4:]))
pos = {c: [x[0] for x in M[c]] for c in M}
keep = [j for j, s in enumerate(cols) if "F1" not in s]


def near(c, p):
    k = bisect.bisect_left(pos[c], p)
    return M[c][min(range(max(0, k - 1), min(len(pos[c]), k + 1)), key=lambda i: abs(pos[c][i] - p))][1]


# Votes per strain and dataset
V = defaultdict(list)
for r in csv.DictReader(open(LOCI), delimiter="\t"):
    if r["strain"] in cols and r["chr"] in M:
        for e in r["evidence"].split(","):
            d, g, c = e.split(":")
            mb = float(g.split("@")[1])
            V[(r["strain"], d)].append((near(r["chr"], mb), c, r["chr"], mb, g.split("@")[0]))
out, js, n, ownd, allp = [], [], defaultdict(int), defaultdict(list), defaultdict(list)
for (s, d), L in sorted(V.items()):
    if len(L) < 20:
        continue
    ag = {j: sum(x[0][j] == x[1] for x in L) / max(1, sum(x[0][j] in "BD" for x in L)) for j in keep}   # over votes the strain calls B or D
    b1, b2 = sorted(ag, key=ag.get, reverse=True)[:2]
    own = ag[cols.index(s)]
    ownd[d].append(own)
    v = "OK" if ag[b1] - own <= 0.002 else "SWAP" if ag[b1] - own >= 0.05 else "UNCLEAR"
    n[v] += 1
    out.append([s, d, len(L), cols[b1], f"{ag[b1]:.4f}", cols[b2], f"{ag[b2]:.4f}", f"{own:.4f}", v])
    allp[s].append([d, round(own, 4), cols[b1], round(ag[b1], 4), v, "|".join(f"{x[2]}:{x[3]:.3f}:{x[1]}{x[0][cols.index(s)]}{x[0][b1]}{x[4]}" for x in sorted(L, key=lambda x: (x[2], x[3])))])   # chr:Mb:call, label, best, gene
    if v != "OK":
        js.append(dict(s=s, d=d, best=cols[b1], ba=round(ag[b1], 4), own=round(own, 4), v=v, votes=[[x[2], round(x[3], 3), x[4], x[1], x[0][cols.index(s)], x[0][b1]] for x in sorted(L, key=lambda x: (x[2], x[3]))]))
with open(OUT, "w") as f:
    f.write("strain\tdataset\tvotes\tbest\tbest_agree\tsecond\tsecond_agree\texpected_agree\tverdict\n")
    f.writelines("\t".join(map(str, o)) + "\n" for o in out)
tot = sum(n.values())
print(f"pairs strain x dataset with >= 20 votes: {tot}; " + ", ".join(f"{k} {v}" for k, v in sorted(n.items())))
if tot == 0 or n["OK"] < 0.9 * tot:
    sys.exit(f"FATAL: {n['OK']} of {tot} pairs match their own label, expected >= 90%")
if JS:
    med = {d: round(sorted(v)[len(v) // 2], 4) for d, v in ownd.items()}
    if any("|" in r["evidence"] for r in csv.DictReader(open(LOCI), delimiter="\t")):
        sys.exit("FATAL: a gene name holds |, the vote separator")
    sus = {j["s"] for j in js}   # every dataset of each suspect strain
    alls = {k: sorted(allp[k], key=lambda z: z[1]) for k in sorted(sus)}
    if any(sum(z[4] != "OK" for z in alls[k]) != sum(j["s"] == k for j in js) for k in alls):
        sys.exit("FATAL: per-strain view lost a pair that is not OK")
    json.dump(dict(median=med, pairs=js, all=alls), open(JS, "w"), separators=(",", ":"))
    print(f"wrote {JS}: {len(js)} pairs, {sum(len(j['votes']) for j in js)} votes; {len(alls)} suspect strains, {sum(map(len, alls.values()))} strain x dataset pairs")
for o in out:
    if o[-1] == "SWAP":
        print("\t".join(map(str, o)))
