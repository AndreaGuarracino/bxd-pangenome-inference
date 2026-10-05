"""Arm 3 without guessing: node-presence HMM, segments only over evidence.

Runs panQTL_paper 1_genotype.py's HMM unchanged, then keeps smooth_seg's
rule: a run spans the first to last node the strain actually carries with
that call; between two different calls the position stays unknown.
Usage: arm3_seg.py <1_genotype.py> <bimbam.gz> <nodes.tsv> <samples.tsv> <out_dir> <e> <r> <min_block>
"""
import importlib, os, sys
from collections import defaultdict
import numpy as np, pandas as pd
import builtins as _b, gzip as _gz
open = lambda p, m="r", **k: _gz.open(p, m if "b" in m else m.replace("r", "rt").replace("w", "wt"), **k) if str(p).endswith(".gz") else _b.open(p, m, **k)   # .gz read and written transparently

sys.path.insert(0, os.path.dirname(os.path.abspath(sys.argv[1])))
G = importlib.import_module(os.path.basename(sys.argv[1])[:-3])   # numba cache needs a real import
MAT, NODES, SAMP, OUT = sys.argv[2:6]
E, R, MB = float(sys.argv[6]), float(sys.argv[7]), int(sys.argv[8])
lab = f"e{E}_r{sys.argv[7]}_mb{MB}"
os.makedirs(OUT, exist_ok=True)

samples = [l.split("\t")[0].strip() for l in open(SAMP) if l.strip()]
nd = pd.read_csv(NODES, sep="\t", dtype={"chr": str})
nd = nd[nd.type.isin(G.BSIDE + G.DSIDE) & nd.pos.notna()]
nd = nd[nd.chr.isin([str(i) for i in range(1, 20)] + ["X"])]
print(f"{lab}: founder nodes {len(nd)}", file=sys.stderr, flush=True)
pres = G.read_presence(MAT, set(nd.node_id.tolist()))
segs = defaultdict(list)
for c, g in nd[nd.node_id.isin(pres)].groupby("chr"):
    g = g.sort_values("pos")
    pos = g.pos.to_numpy().astype(np.int64)
    isD = g.type.isin(G.DSIDE).to_numpy()
    P = np.array([pres[r] for r in g.node_id.to_numpy()], bool)
    obs = np.full(P.shape, 3, np.int8)
    obs[(~isD)[:, None] & P] = 0
    obs[isD[:, None] & P] = 1
    st = G.viterbi(obs, R, E)
    for j, s in enumerate(samples):
        col = G.dissolve(st[:, j], pos, MB)
        idx = np.flatnonzero(obs[:, j] != 3)
        cut = np.flatnonzero(np.diff(col[idx]) != 0) + 1
        for a, b in zip(np.r_[0, cut], np.r_[cut, len(idx)]):
            segs[s].append((f"chr{c}", pos[idx[a]], pos[idx[b - 1]], "D" if col[idx[a]] else "B"))
    print(f"  chr{c}: {len(g)} nodes", file=sys.stderr, flush=True)
# a position two calls share is unknown
clean = {}
for s, L in segs.items():
    out = []
    for c, a, b, v in sorted(L, key=lambda x: (x[0], x[1])):
        if out and out[-1][0] == c and a <= out[-1][2]:
            pc, pa, pb, pv = out.pop()
            if pa <= a - 1:
                out.append((pc, pa, a - 1, pv))
            a = pb + 1
        if a <= b:
            out.append((c, a, b, v))
    for x, y in zip(out, out[1:]):
        if x[0] == y[0] and y[1] <= x[2]:
            sys.exit(f"FATAL: overlap left in {s} {x} {y}")
    if not out:
        sys.exit(f"FATAL: no segments for {s}")
    clean[s] = out
if len(clean) != len(samples):
    sys.exit(f"FATAL: {len(clean)} strains with segments, {len(samples)} samples")
for s, L in clean.items():
    with open(f"{OUT}/nodecov.{s}.seg.tsv", "w") as o:
        o.write("method\tchr\tstart\tend\tcall\n")
        o.writelines(f"{lab}\t{c}\t{a}\t{b}\t{v}\n" for c, a, b, v in L)
print(f"wrote {len(clean)} strains", file=sys.stderr)
