"""Correction proposals per genotype source, from candidates, DNA k-mers and the flip tests.

A candidate is a run of genes where one strain's spleen expression disagrees with the source genotype (tracts.py).
Evidence: DNA call over the run (kmer_dna.py), -logP change of the genes not used to choose it when the run is flipped,
in spleen (corrtest.py) and in amygdala (corrtest.py on the GN280 scan; another set of animals).
support: independent genes, sum of delta > 0 and more up than down (|delta| > 0.1).
The source genotype is read at the run itself (segments over start..end, or the GeneNetwork markers flanking it), not at the peak marker.
verdict:
  marker only      source at the run = DNA = expression; only the peak marker sits across a breakpoint: no genotype error
  correct source   DNA = expression != source at the run
  dataset differs  DNA = source != expression: the sequenced animal is right, these spleen animals differ
  expression only  no DNA for this strain; source genotype contradicted only by expression
  undecided        DNA mixed or without founder k-mers
Usage: proposals.py <cand_dir> <dna.tsv> <spl_test_dir> <amg_test_dir|-> <out.tsv> <source=geno:file|seg:dir:src:method>...
"""
import bisect, csv, glob, os, sys
from collections import defaultdict
import builtins as _b, gzip as _gz
open = lambda p, m="r", **k: _gz.open(p, m if "b" in m else m.replace("r", "rt").replace("w", "wt"), **k) if str(p).endswith(".gz") else _b.open(p, m, **k)   # .gz read and written transparently

CD, DNA, ST, AT, OUT = sys.argv[1:6]
SRC = [x.split("=", 1)[0] for x in sys.argv[6:]]
SPEC = dict(x.split("=", 1) for x in sys.argv[6:])


def load(spec):                                   # strain -> chr -> sorted (start, end, call)
    G = {}
    if spec.startswith("geno:"):
        hdr, rows = None, []
        for l in open(spec[5:]):
            if l[0] in "#@" or not l.strip():
                continue
            f = l.rstrip("\n").split("\t")
            if hdr is None:
                hdr = f
            else:
                rows.append(f)
        for j, q in enumerate(hdr[4:], 4):
            G[q] = {}
            for f in rows:
                if f[j] in ("B", "D", "H"):
                    p = int(round(float(f[3]) * 1e6))
                    G[q].setdefault(f[0], []).append((p, p, f[j]))
    else:
        _, d, src, meth = spec.split(":")
        for fn in glob.glob(f"{d}/{src}.*.seg.tsv"):
            q = os.path.basename(fn).split(".")[1]
            if "Cep290" in q:
                continue
            G[q.split("_")[0]] = {}
            for l in open(fn):
                m, c, a, b, v = l.rstrip("\n").split("\t")
                if m == meth:
                    G[q.split("_")[0]].setdefault(c[3:], []).append((int(a), int(b), v))
    for q in G:
        for c in G[q]:
            G[q][c].sort()
    return G


def at(G, q, c, a, b):
    """Calls over [a, b] bp: segments overlapping it, or for markers the nearest one each side and any inside."""
    L = G.get(q, {}).get(c, [])
    if not L:
        return "-"
    if all(x[0] == x[1] for x in L):              # markers
        st = [x[0] for x in L]
        i, j = bisect.bisect_left(st, a), bisect.bisect_right(st, b)
        calls = {x[2] for x in L[max(0, i - 1):min(len(L), j + 1)]}
    else:
        calls = {v for x, y, v in L if x <= b and y >= a}
    return "".join(sorted(calls)) or "U"


GEN = {s: load(SPEC[s]) for s in SRC}
print("strains per source: " + ", ".join(f"{s} {len(GEN[s])}" for s in SRC), file=sys.stderr)
dna = {r["id"]: r for r in csv.DictReader(open(DNA), delimiter="\t")}
seq = {r["strain"] for r in dna.values() if r["dna"] != "none"}       # strains with reads


def tests(pat):
    T, n = defaultdict(list), 0
    for f in sorted(glob.glob(pat)):
        for r in csv.DictReader(open(f), delimiter="\t"):
            n += 1
            if r["delta"]:
                T[r["cand"]].append((r["role"], float(r["delta"]), r["symbol"], float(r["before"])))
            else:
                T[r["cand"]] += []
    return T, n


def summ(L, role=None):
    x = [d for r, d, _, _ in L if role is None or r == role]
    up, dn = sum(d > 0.1 for d in x), sum(d < -0.1 for d in x)
    return len(x), up, dn, sum(x)


o = open(OUT, "w")
o.write("source\tstrain\tchr\tstart_mb\tend_mb\tgenes\tdisagree\tgenotype\texpression\tdna\tdna_B\tdna_D\t"
        "spl_used_n\tspl_used_sum\tspl_ind_n\tspl_ind_up\tspl_ind_down\tspl_ind_sum\tamg_n\tamg_up\tamg_down\tamg_sum\t"
        "support\tsource_at_run\tverdict\tdisagreeing_genes\n")
tot = defaultdict(lambda: defaultdict(int))
for s in SRC:
    cands = list(csv.DictReader(open(f"{CD}/cand_{s}.tsv"), delimiter="\t"))
    sp, ns = tests(f"{ST}/spl_{s}.*.tsv")
    am, na = tests(f"{AT}/amg_{s}.*.tsv") if AT != "-" else ({}, 0)
    miss = [c for c in cands if f"{c['strain']}:{c['chr']}:{c['start_mb']}" not in sp]
    if miss:
        sys.exit(f"FATAL: {s}: {len(miss)} of {len(cands)} candidates without a spleen test, first {miss[0]['strain']} chr{miss[0]['chr']} {miss[0]['start_mb']}")
    print(f"{s}: candidates {len(cands)}, spleen test rows {ns}, amygdala test rows {na}", file=sys.stderr)
    for c in cands:
        cid = f"{c['strain']}:{c['chr']}:{c['start_mb']}"
        d = dna.get(f"{c['strain']}:{c['chr']}:{c['start_mb']}:{c['end_mb']}")
        if d is None:
            sys.exit(f"FATAL: no DNA row for {cid}")
        call = d["dna"]
        un, _, _, us = summ(sp[cid], "used")
        inn, iu, idn, isum = summ(sp[cid], "independent")
        an, au, ad, asum = summ(am.get(cid, [])) if AT != "-" else (0, 0, 0, 0.0)
        sup = "yes" if inn and isum > 0 and iu > idn else "no" if inn else "no genes"
        if AT != "-" and an:
            sup += ", amygdala " + ("yes" if asum > 0 and au > ad else "no")
        sg = at(GEN[s], c["strain"], c["chr"], int(float(c["start_mb"]) * 1e6), int(float(c["end_mb"]) * 1e6))
        v = ("marker only" if sg == call == c["expression"] else
             "correct source" if call == c["expression"] and call != c["genotype"] else
             "dataset differs" if call == c["genotype"] else
             "expression only" if c["strain"] not in seq else "undecided")
        tot[s][v] += 1
        o.write(f"{s}\t{c['strain']}\t{c['chr']}\t{c['start_mb']}\t{c['end_mb']}\t{c['genes']}\t{c['disagree']}\t{c['genotype']}\t{c['expression']}\t"
                f"{call}\t{d['B_frac']}\t{d['D_frac']}\t{un}\t{us:.3f}\t{inn}\t{iu}\t{idn}\t{isum:.3f}\t{an}\t{au}\t{ad}\t{asum:.3f}\t{sup}\t{sg}\t{v}\t{c['disagreeing_genes']}\n")
o.close()
for s in SRC:
    print(f"{s}: " + ", ".join(f"{k} {v}" for k, v in sorted(tot[s].items())), file=sys.stderr)
