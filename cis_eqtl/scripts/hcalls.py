"""GeneNetwork H calls at strong cis genes: where spleen expression sits, and what our sources say.

position: 0 = B group mean, 1 = D group mean (B and D strains of the GeneNetwork genotype at the peak).
proposal: B or D when expression sits on that side (< 0.25 or > 0.75) and no sequenced source disagrees; keep H when between.
Usage: hcalls.py <explore.json> <min_logp> <min_diff> <out.tsv>
"""
import json, statistics as st, sys
import builtins as _b, gzip as _gz
open = lambda p, m="r", **k: _gz.open(p, m if "b" in m else m.replace("r", "rt").replace("w", "wt"), **k) if str(p).endswith(".gz") else _b.open(p, m, **k)   # .gz read and written transparently
J, P, DF, OUT = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), sys.argv[4]
C = json.load(open(J))
S, gi = C["samples"], C["sources"].index("GeneNetwork")
ours = [i for i in range(len(C["sources"])) if i != gi]
o = open(OUT, "w")
o.write("strain\tchr\tgene_mb\tgene\tprobe\tlogp\tposition\tours\tproposal\n")
n, pr = 0, {}
for p in C["probes"]:
    lp, g = p["lp"][gi], p["g"][gi]
    if lp is None or lp < P or not g:
        continue
    b = [e for e, x in zip(p["e"], g) if x == "B" and e is not None]
    d = [e for e, x in zip(p["e"], g) if x == "D" and e is not None]
    if len(b) < 5 or len(d) < 5 or abs(st.mean(b) - st.mean(d)) < DF:
        continue
    for i, h in enumerate(g):
        if h != "H" or p["e"][i] is None:
            continue
        r = (p["e"][i] - st.mean(b)) / (st.mean(d) - st.mean(b))
        us = "".join(p["g"][s][i] if p["g"][s] else "-" for s in ours)
        side = "B" if r < 0.25 else "D" if r > 0.75 else "H"
        calls = {x for x in us if x in "BD"}
        prop = "keep H" if side == "H" else side if calls <= {side} else "conflict"
        pr[prop] = pr.get(prop, 0) + 1
        n += 1
        o.write(f"{S[i]}\t{p['chr']}\t{p['mb']}\t{p['sym']}\t{p['id']}\t{lp:.2f}\t{r:.3f}\t{us}\t{prop}\n")
o.close()
if n == 0:
    sys.exit("FATAL: no H call at a cis gene")
print(f"GeneNetwork H calls at cis genes -logP >= {P:g}, gap >= {DF:g}: {n}; " + ", ".join(f"{k} {v}" for k, v in sorted(pr.items())))
