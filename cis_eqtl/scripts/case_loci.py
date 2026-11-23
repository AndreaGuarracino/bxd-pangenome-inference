"""Expression of every strain at the genes where a mislabelled sample disagrees with its label, for the page's locus plot.

For each pair in expr_identify.json (suspect pairs, and every dataset of the suspect strains), the votes where GeneNetwork of the label disagrees with the expression call: probe set,
cis -logP and group separation from multi.py's votes file, and the dataset's expression of every BXD strain at that probe set.
Check: the call recomputed from the values (nearer of the B and D means of the other strains, groups from the votes file's
strains) must equal the stored call in >= 90% of the stored genes.
Usage: case_loci.py <expr_identify.json> <votes.tsv.gz> <gn_dataset_info.tsv> <main_dir> <extra_dir> <out.json>
"""
import csv, json, statistics as st, sys
from collections import defaultdict
import builtins as _b, gzip as _gz
open = lambda p, m="r", **k: _gz.open(p, m if "b" in m else m.replace("r", "rt").replace("w", "wt"), **k) if str(p).endswith(".gz") else _b.open(p, m, **k)   # .gz read and written transparently

LAB, VOTES, INFO, MAIN, EXTRA, OUT = sys.argv[1:7]
J = json.load(open(LAB))
info = {r["name"]: r for r in csv.DictReader(open(INFO), delimiter="\t")}
want = defaultdict(set)   # dataset -> (strain, gene, chr, mb)
def votes(t):   # chr:Mb:call, label, best, gene
    for z in t.split("|"):
        i = z.index(":"); j = z.index(":", i + 1); x = z[j + 1:]
        yield z[:i], float(z[i + 1:j]), x[3:], x[0], x[1], x[2]


P = [(p["s"], p["d"], p["votes"]) for p in J["pairs"]] + [(s, d, list(votes(t))) for s, L in J.get("all", {}).items() for d, _own, _best, _ba, _v, t, _bw in L]
for s, d, V in P:   # suspect pairs, and every dataset of the suspect strains
    for c, mb, g, call, gl, gb in V:
        if gl in "BD" and gl != call:
            want[d].add((s, g, c, mb))
# probe, -logP, separation and every strain's call per (dataset, gene, chr, mb)
hit, calls = {}, defaultdict(dict)
for r in csv.DictReader(open(VOTES), delimiter="\t"):
    k = (r["gene"], r["chr"], round(int(r["bp"]) / 1e6, 3))
    if r["dataset"] in want:
        calls[(r["dataset"],) + k][r["strain"]] = r["call"]
        if (r["strain"],) + k in want[r["dataset"]]:
            hit[(r["dataset"], r["strain"]) + k] = (r["probe"], round(float(r["logp"]), 2), round(float(r["sep_sd"]), 2))
out, n_all, n_hit, n_ok, n_chk = {}, 0, 0, 0, 0
for d, W in sorted(want.items()):
    path = f"{MAIN if info[d]['set'] == 'main' else EXTRA}/{d}.expr.tsv"
    rows = [l.rstrip("\n").split("\t") for l in open(path)]
    H = rows[0]
    cols = [i for i, h in enumerate(H) if h.startswith("BXD")]
    need = {hit[(d, s, g, c, mb)][0] for s, g, c, mb in W if (d, s, g, c, mb) in hit}
    E = {r[0]: [None if i >= len(r) or r[i] in ("", "x", "NA") else round(float(r[i]), 3) for i in cols] for r in rows[1:] if r[0] in need}
    strains = [H[i] for i in cols]
    genes = []
    for s, g, c, mb in sorted(W, key=lambda x: (x[0], x[2], x[3], x[1])):
        n_all += 1
        h = hit.get((d, s, g, c, mb))
        if not h or h[0] not in E:
            continue
        n_hit += 1
        v, cl = E[h[0]], calls[(d, g, c, mb)]
        # known answer: recompute this strain's call from the values
        i = strains.index(s) if s in strains else None
        grp = lambda x: [v[j] for j, t in enumerate(strains) if t != s and cl.get(t) == x and v[j] is not None]
        if i is not None and v[i] is not None and len(grp("B")) >= 3 and len(grp("D")) >= 3:
            n_chk += 1
            mB, mD = st.mean(grp("B")), st.mean(grp("D"))
            n_ok += ("B" if abs(v[i] - mB) < abs(v[i] - mD) else "D") == cl.get(s)
        genes.append([s, g, c, mb, h[0], h[1], h[2]])
    out[d] = dict(strains=strains, values={p: E[p] for p in sorted({x[4] for x in genes})}, genes=genes)
print(f"disagreeing votes {n_all}, with probe and values {n_hit}; datasets {len(out)}, probe sets {sum(len(o['values']) for o in out.values())}")
print(f"known answer: call recomputed from values equals the vote at {n_ok} of {n_chk}")
if n_hit < 0.9 * n_all:
    sys.exit(f"FATAL: only {n_hit} of {n_all} disagreeing votes found a probe set with values")
if n_chk == 0 or n_ok < 0.9 * n_chk:
    sys.exit(f"FATAL: recomputed calls match {n_ok} of {n_chk}, expected >= 90%")
json.dump(out, open(OUT, "w"), separators=(",", ":"))
