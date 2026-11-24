"""Smoothing variants beyond smooth_seg.py: a parameter grid per arm, and one HMM over the evidence of several arms.

bl    <tag> <coords> <out.json.gz> <scores>...           short-run sets per strain for maxlen 4, 8, 16 (all strains)
grid  <tag> <coords> <bl.json.gz> <out_dir> <scores>...   n_eff 10/15/20/30 x blacklist 2/3/5/off x maxlen 4/8/16 x rate x0.5/1/2
one   <tag> <coords> <bl.json.gz> <out_dir> <n> <b> <s> <r> <fnH|off> [dlocal=off] <scores>...   one variant; with fnH a third state H (both
                                                         founders' k-mers seen, each missed at rate fnH), label n<n>_b<b>_s<s>_r<r>_h; off = the grid
                                                         variant; dlocal=off drops D k-mers the reference sample carries here (label _nl)
hfit  <tag> <coords> <gatk_dir> [dlocal=off] <scores>...  fnH: share of diagnostic k-mers missed in subchains where GATK calls H
joint <out_dir> <strains,> <label=tag:coords:score_dir:bl.json.gz>...
                                                         per strain, subchains of every arm on one mm10 axis per contig, emissions
                                                         weighted 1 or 1/arms; n_eff 10/20 x blacklist 3/off, rate x1
Lists can be replaced with GRID_MAXLEN, GRID_NEFF, GRID_BLMIN, GRID_RATEF (comma lists, 'off' for no blacklist).
Method names: n<neff>_b<min strains or off>_s<maxlen>_r<rate factor>, joint: j<arms>_n<neff>_b<bl>_w<weight>.
Checks: no overlapping segments; grid n20_b3_s8_r1 must equal smooth_seg.py hmm_scaled_neff20_bl (compared after the run).
"""
import gzip, json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from smooth_seg import load, shortsets, emis, trans, viterbi, viterbi3, segments, epoch_rate, RATES as R

env = lambda k, d, f: tuple(None if x == "off" else f(x) for x in os.environ[k].split(",")) if k in os.environ else d   # GRID_* overrides
MAXLEN, NEFF, BLMIN, RATEF = env("GRID_MAXLEN", (4, 8, 16), int), env("GRID_NEFF", (10, 15, 20, 30), int), env("GRID_BLMIN", (2, 3, 5, None), int), env("GRID_RATEF", (0.5, 1, 2), float)


def blmask(d, nm, bl, b, s):
    if b is None:
        return np.zeros(len(d["key"]), dtype=bool)
    own, cnt = bl[str(s)]["own"].get(nm, set()), bl[str(s)]["cnt"]
    return np.array([cnt.get(k, 0) - (k in own) >= b for k in d["key"]])


def readbl(p):
    J = json.load(gzip.open(p, "rt"))
    out = {}
    for s, per in J.items():
        cnt = {}
        for ks in per.values():
            for k in ks:
                cnt[k] = cnt.get(k, 0) + 1
        out[s] = dict(own={nm: set(ks) for nm, ks in per.items()}, cnt=cnt)
    return out


def write(f, lab, contig, sg):
    for x, y in zip(sg, sg[1:]):
        if y[0] <= x[1]:
            sys.exit(f"FATAL: {lab} {contig}: overlapping segments {x} {y}")
    f.writelines(f"{lab}\t{contig}\t{a}\t{b}\t{c}\n" for a, b, c in sg)


mode = sys.argv[1]
if mode == "bl":
    tag, coords, out = sys.argv[2:5]
    data = load(tag, coords, sys.argv[5:])
    J = {str(s): {nm: sorted(v) for nm, v in shortsets(data, s)[0].items()} for s in MAXLEN}
    json.dump(J, gzip.open(out, "wt"))
    print(f"wrote {out}: " + ", ".join(f"maxlen {s} {sum(map(len, J[str(s)].values()))} short-run keys" for s in MAXLEN), flush=True)
elif mode == "grid":
    tag, coords, blp, out = sys.argv[2:6]
    os.makedirs(out, exist_ok=True)
    data, bl = load(tag, coords, sys.argv[6:]), readbl(blp)
    for nm, per in data.items():
        rate = epoch_rate(nm)
        f = open(f"{out}/{tag}.{nm}.seg.tsv", "w")
        f.write("method\tchr\tstart\tend\tcall\n")
        for ch, d in per.items():
            E = emis(d, R["fn"], R["fp_0"], R["rho_fn"], R["rho_fp_0"], R["fp_1"], R["rho_fp_1"], strat=True)
            mid = (d["st"] + d["en"]) / 2.0
            masks = {(b, s): blmask(d, nm, bl, b, s) for b in BLMIN for s in (MAXLEN if b else (8,))}
            for n in NEFF:
                for (b, s), m in masks.items():
                    keep = (d["ne"] >= n) & ~m
                    for r in RATEF:
                        v = np.zeros(len(keep), dtype=np.int8)
                        if keep.sum() >= 2:
                            st, sw = trans(mid[keep], rate * r)
                            v[keep] = viterbi(E[keep], st, sw)
                        lab = f"n{n}_b{b or 'off'}_s{s}_r{r}"
                        sg = segments(d, v, keep)
                        write(f, lab, d["contig"], sg)
        f.close()
        print(f"  {nm}: done", flush=True)
elif mode == "one":
    tag, coords, blp, out, n, b, s, r, fh = sys.argv[2:11]
    n, b, s, r, fh = int(n), None if b == "off" else int(b), int(s), float(r), None if fh == "off" else float(fh)
    os.makedirs(out, exist_ok=True)
    dl = "dlocal=off" not in sys.argv[11:]
    data, bl = load(tag, coords, [x for x in sys.argv[11:] if x != "dlocal=off"], both=fh is not None, dlocal=dl), readbl(blp)
    lab = f"n{n}_b{b or 'off'}_s{s}_r{r}" + ("_h" if fh is not None else "") + ("" if dl else "_nl")
    for nm, per in data.items():
        f = open(f"{out}/{tag}.{nm}.seg.tsv", "w")
        f.write("method\tchr\tstart\tend\tcall\n")
        nh = 0
        for ch, d in per.items():
            E = emis(d, R["fn"], R["fp_0"], R["rho_fn"], R["rho_fp_0"], R["fp_1"], R["rho_fp_1"], strat=True, fnH=fh)
            keep = (d["ne"] >= n) & ~blmask(d, nm, bl, b, s)
            v = np.zeros(len(keep), dtype=np.int8)
            if keep.sum() >= 2:
                st, sw = trans(((d["st"] + d["en"]) / 2.0)[keep], epoch_rate(nm) * r)
                v[keep] = (viterbi if fh is None else viterbi3)(E[keep], st, sw)
            if fh is not None:
                keep &= d["unb"] | (v == 2)   # a subchain with both founders' k-mers counts only as H, never extends B or D
            nh += int(((v == 2) & keep).sum())
            write(f, lab, d["contig"], segments(d, v, keep))
        f.close()
        print(f"  {nm}: {lab}, subchains called H {nh}", flush=True)
elif mode == "hfit":
    import bisect, glob
    tag, coords, gd = sys.argv[2:5]
    data = load(tag, coords, [x for x in sys.argv[5:] if x != "dlocal=off"], both=True, dlocal="dlocal=off" not in sys.argv[5:])
    seen = np.zeros(4)
    for nm, per in data.items():
        G, gf = {}, f"{gd}/gatk.{nm}.seg.tsv"
        if not os.path.exists(gf):
            print(f"  {nm}: no GATK calls, skipped", flush=True); continue
        for l in list(open(gf))[1:]:
            m, c, a, b_, v = l.rstrip("\n").split("\t")
            G.setdefault(c, []).append((int(a), int(b_), v))
        for ch, d in per.items():
            L = sorted(G.get(d["contig"], [])); st = [x[0] for x in L]
            for i, p in enumerate((d["st"] + d["en"]) // 2):
                k = bisect.bisect_right(st, p) - 1
                if k >= 0 and L[k][1] >= p and L[k][2] == "H":
                    t = d["c0"][i] + d["c1"][i]
                    seen += t
    if seen[0] + seen[1] < 1000:
        sys.exit(f"FATAL: only {seen[0] + seen[1]:.0f} B-diagnostic k-mers in GATK H subchains")
    fb, fd = seen[1] / (seen[0] + seen[1]), seen[3] / (seen[2] + seen[3])
    print(f"GATK H subchains: B-diagnostic missed {fb:.4f}, D-diagnostic missed {fd:.4f}; fnH {(fb + fd) / 2:.4f}", flush=True)
elif mode == "joint":
    out, strains = sys.argv[2], sys.argv[3].split(",")
    arms = [(a.split("=")[0], *a.split("=")[1].split(":")) for a in sys.argv[4:]]
    os.makedirs(out, exist_ok=True)
    A = [(lab, load(tag, coords, [f"{sd}/scores.{tag}.{nm}.tsv" for nm in strains]), readbl(blp)) for lab, tag, coords, sd, blp in arms]
    J = "+".join(lab for lab, *_ in arms)
    for nm in strains:
        rate = epoch_rate(nm)
        f = open(f"{out}/joint.{nm}.seg.tsv", "w")
        f.write("method\tchr\tstart\tend\tcall\n")
        for n in (10, 20):
            for b in (3, None):
                for w in (1.0, 1.0 / len(arms)):
                    pts = {}
                    for lab, data, bl in A:
                        for ch, d in data[nm].items():
                            keep = (d["ne"] >= n) & ~blmask(d, nm, bl, b, 8)
                            E = emis(d, R["fn"], R["fp_0"], R["rho_fn"], R["rho_fp_0"], R["fp_1"], R["rho_fp_1"], strat=True) * w
                            for i in np.flatnonzero(keep):
                                pts.setdefault(d["contig"], []).append((d["st"][i], d["en"][i], E[i]))
                    lab = f"j{len(arms)}_n{n}_b{b or 'off'}_w{w:.2f}"
                    for contig, P in pts.items():
                        P.sort(key=lambda x: x[0])
                        st_, en_ = np.array([p[0] for p in P]), np.array([p[1] for p in P])
                        E = np.array([p[2] for p in P])
                        s1, s2 = trans((st_ + en_) / 2.0, rate)
                        v = viterbi(E, s1, s2)
                        sg = []
                        for a, e, c in zip(st_, en_, v):
                            c = "B" if c == 1 else "D"
                            if sg and sg[-1][2] == c:
                                sg[-1][1] = max(sg[-1][1], e)
                            else:
                                a = max(a, sg[-1][1] + 1) if sg else a
                                sg.append([a, max(a, e), c])
                        write(f, lab, contig, sg)
        f.close()
        print(f"  {nm}: {J} done", flush=True)
else:
    sys.exit(f"FATAL: mode {mode}")
