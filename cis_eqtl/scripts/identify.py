"""Which strain does each expression sample come from? Genotype it from cis-eQTLs, genome-wide.

At every probe set with a cis-eQTL, call each sample B or D by the nearer of the B and
D strain means at the peak marker (the sample left out), then compare its calls with
its own genotype and with every other strain's.
Genotypes: geno:<file.geno> (GeneNetwork) or bimbam:<scan_dir> (geno.txt + samples.txt
of a scan, so the DNA calls the scan used).
Usage: identify.py <expr.txt> <genotypes> <best.tsv> <logp,...> <min_diff,...> <out.tsv>
"""
import statistics as st, sys
import builtins as _b, gzip as _gz
open = lambda p, m="r", **k: _gz.open(p, m if "b" in m else m.replace("r", "rt").replace("w", "wt"), **k) if str(p).endswith(".gz") else _b.open(p, m, **k)   # .gz read and written transparently

EXPR, GSRC, BEST, PS, DS, OUT = sys.argv[1:7]
PS = [float(x) for x in PS.split(",")]
DS = [float(x) for x in DS.split(",")]

# genotypes as {marker: {strain: "B"|"D"}}
G = {}
if GSRC.startswith("geno:"):
    gh = None
    for l in open(GSRC[5:]):
        if l[0] in "#@":
            continue
        f = l.rstrip("\n").split("\t")
        if gh is None:
            gh = f
        else:
            G[f[1]] = {s: v for s, v in zip(gh[4:], f[4:]) if v in ("B", "D")}
else:
    d = GSRC.split(":", 1)[1]
    S = [l.strip() for l in open(f"{d}/samples.txt")]
    for l in open(f"{d}/geno.txt"):
        f = l.rstrip("\n").split(",")
        G[f[0]] = {s: {"0": "B", "2": "D"}[v] for s, v in zip(S, f[3:]) if v in ("0", "2")}
strains = sorted({s for m in G.values() for s in m})
best = {}
for l in open(BEST):
    p, v, m, _ = l.rstrip("\n").split("\t")
    best[p] = (float(v), m)
eh, E = None, {}
for l in open(EXPR):
    if l.startswith("ProbeSet"):
        eh = l.rstrip("\n").split("\t")
    elif eh:
        f = l.rstrip("\n").split("\t")
        if len(f) == len(eh):
            E[f[0]] = {s: float(x) for s, x in zip(eh, f) if s.startswith("BXD") and x not in ("", "x")}
samples = [s for s in eh[14:] if s.startswith("BXD")]
print(f"genotypes {GSRC}: markers {len(G)}, strains {len(strains)}; expression samples {len(samples)}; probe sets scanned {len(best)}")

out = open(OUT, "w")
out.write("min_logp\tmin_diff\tsample\tcalled\tcalled_B\tcalled_D\town_compared\town_agree\town_frac\tbest_other\tbest_other_frac\n")
for P in PS:
    pool = {p: m for p, (v, m) in best.items() if v >= P and p in E and m in G}
    for DF in DS:
        print(f"\n-logP >= {P:g}, |mean B - mean D| >= {DF:g}: probe sets {len(pool)}")
        res = []
        for q in samples:
            calls, drop = {}, dict(no_value=0, few=0, small=0)
            for p, m in pool.items():
                if q not in E[p]:
                    drop["no_value"] += 1
                    continue
                b = [E[p][s] for s, g in G[m].items() if s != q and g == "B" and s in E[p]]
                d = [E[p][s] for s, g in G[m].items() if s != q and g == "D" and s in E[p]]
                if len(b) < 5 or len(d) < 5:
                    drop["few"] += 1
                    continue
                mb, md = st.mean(b), st.mean(d)
                if abs(mb - md) < DF:
                    drop["small"] += 1
                    continue
                calls[p] = "B" if abs(E[p][q] - mb) < abs(E[p][q] - md) else "D"
            sc = []
            for s in strains:
                k = ok = 0
                for p, v in calls.items():
                    g = G[pool[p]].get(s)
                    if g:
                        k += 1
                        ok += g == v
                if k:
                    sc.append((ok / k, s, ok, k))
            own = next((x for x in sc if x[1] == q), None)
            oth = max((x for x in sc if x[1] != q), default=(0, "-", 0, 0))
            nb = sum(v == "B" for v in calls.values())
            out.write(f"{P:g}\t{DF:g}\t{q}\t{len(calls)}\t{nb}\t{len(calls) - nb}\t"
                      f"{own[3] if own else 0}\t{own[2] if own else 0}\t{own[0] if own else 'NA'}\t{oth[1]}\t{oth[0]:.4f}\n")
            res.append((own[0] if own else None, q, len(calls), drop, oth))
        scored = sorted((r for r in res if r[0] is not None), key=lambda r: r[0])
        if not scored:
            sys.exit(f"FATAL: no sample has its own genotype in {GSRC}")
        print(f"  samples with own genotype {len(scored)} of {len(res)}; calls per sample {min(r[2] for r in scored)}-{max(r[2] for r in scored)}")
        print("  lowest: " + ", ".join(f"{q} {a:.3f} (best other {o[1]} {o[0]:.3f})" for a, q, n, dr, o in scored[:5]))
        print(f"  median {st.median(r[0] for r in scored):.3f}; highest {scored[-1][1]} {scored[-1][0]:.3f}")
out.close()
