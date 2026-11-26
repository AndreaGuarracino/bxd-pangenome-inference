"""Smooth per-subchain founder evidence into B/D segments, one file per strain.

Every method writes segments (chr, start, end, call) in mm10 coordinates, so
one scorer judges all methods and all arms on the same SNPs. No method may
drop positions from the denominator: masked subchains just do not vote, and
a gap between two different calls stays unknown.

Usage: smooth_seg.py <tag> <coords.tsv> <out_dir> [blfrom=<strains.txt>] <scores.tsv>...
  blfrom=: the recurrence blacklist counts the short runs of these strains only (inbred lines; user 2026-11-26: the
  heterozygous BXD221-227 animals have short runs from their H regions, which are no artefact); default every strain.
"""
import csv, os, re, sys
from collections import Counter
import numpy as np
from scipy.special import gammaln
import builtins as _b, gzip as _gz
open = lambda p, m="r", **k: _gz.open(p, m if "b" in m else m.replace("r", "rt").replace("w", "wt"), **k) if str(p).endswith(".gz") else _b.open(p, m, **k)   # .gz read and written transparently

# rates from GeneNetwork breakpoints: uses the truth
R_F2, R_AI = 1.747e-8, 3.493e-8
AI = ((43, 102), (160, 186))
# fitted on founder controls, not on BXD strains
RATES = dict(fn=0.037542178, rho_fn=0.14877011, fp_0=0.0068590326,
             rho_fp_0=0.029586329, fp_1=0.98369609, rho_fp_1=0.058825713)


def strain_num(s):
    m = re.match(r"BXD(\d+)", s)
    return int(m.group(1)) if m else None


def epoch_rate(s):
    n = strain_num(s)
    return R_AI if n and any(lo <= n <= hi for lo, hi in AI) else R_F2


def bb(k, n, m, r):
    c = 1.0 / r - 1.0
    a, b = m * c, (1 - m) * c
    return (gammaln(n+1) - gammaln(k+1) - gammaln(n-k+1) + gammaln(k+a)
            + gammaln(n-k+b) - gammaln(n+a+b) + gammaln(a+b) - gammaln(a) - gammaln(b))


def viterbi(logE, stay, sw):
    n = len(logE)
    d = np.log([.5, .5]) + logE[0]
    bk = np.zeros((n, 2), dtype=np.int8)
    for i in range(1, n):
        c0 = d + (stay[i-1], sw[i-1])
        c1 = d + (sw[i-1], stay[i-1])
        bk[i] = (np.argmax(c0), np.argmax(c1))
        d = np.array([c0[bk[i, 0]], c1[bk[i, 1]]]) + logE[i]
    p = np.zeros(n, dtype=np.int8)
    p[-1] = np.argmax(d)
    for i in range(n-1, 0, -1):
        p[i-1] = bk[i, p[i]]
    return 1 - p            # state 0 is B; return 1 = B


def viterbi3(logE, stay, sw):
    """three states B, D, H; a change goes to either other state with half the switch probability; returns 1 = B, 0 = D, 2 = H"""
    n = len(logE)
    off = 1 - np.eye(3)
    T = lambda i: np.eye(3) * stay[i] + off * (sw[i] - np.log(2))
    d = np.log(np.full(3, 1 / 3)) + logE[0]
    bk = np.zeros((n, 3), dtype=np.int8)
    for i in range(1, n):
        c = d[:, None] + T(i - 1)
        bk[i] = np.argmax(c, axis=0)
        d = c[bk[i], np.arange(3)] + logE[i]
    p = np.zeros(n, dtype=np.int8)
    p[-1] = np.argmax(d)
    for i in range(n - 1, 0, -1):
        p[i - 1] = bk[i, p[i]]
    return np.array([1, 0, 2], dtype=np.int8)[p]


def trans(mid, rate):
    if rate is None:
        pr = np.full(max(len(mid)-1, 0), 1e-3)
    else:
        pr = 0.5 * (1 - np.exp(-2 * rate * np.abs(np.diff(mid))))
    pr = np.clip(pr, 1e-12, 0.5 - 1e-12)
    return np.log1p(-pr), np.log(pr)


def median(calls, w):
    h = w // 2
    cs = np.concatenate([[0], np.cumsum(calls)])
    n = len(calls)
    lo = np.maximum(0, np.arange(n) - h)
    hi = np.minimum(n, np.arange(n) + h + 1)
    return ((cs[hi] - cs[lo]) / (hi - lo) > 0.5).astype(np.int8)


def short_runs(call, maxlen=8):
    out, i, n = set(), 0, len(call)
    while i < n:
        j = i
        while j + 1 < n and call[j+1] == call[i]:
            j += 1
        if j - i + 1 <= maxlen and i > 0 and j + 1 < n:
            out.update(range(i, j + 1))
        i = j + 1
    return out


def load(TAG, COORDS, FILES, both=False, dlocal=True):
    """informative subchains per strain and chain, sorted by mm10 start; both: also keep subchains where both founders' k-mers are seen;
    dlocal=False: drop the D k-mers that the reference sample (the other B assembly) carries in this subchain"""
    coords = {}
    for r in csv.DictReader(open(COORDS), delimiter="\t"):
        if r.get("mm10_start") and r.get("mm10_end"):
            coords[(r["chain"], int(r["subchain"]))] = (
                r["mm10_contig"], int(r["mm10_start"]), int(r["mm10_end"]))
    print(f"{TAG}: subchains with mm10 interval {len(coords)}", flush=True)

    # load every strain, split per chain, sorted by mm10 start
    data = {}
    for path in FILES:
        if not os.path.basename(path).startswith(f"scores.{TAG}."):
            sys.exit(f"FATAL: {path} is not a scores.{TAG}.<strain>.tsv file")
        name = os.path.basename(path)[len(f"scores.{TAG}."):-len(".tsv")]
        raw = np.genfromtxt(path, names=True, dtype=None, encoding="utf-8",
                            delimiter="\t", comments=None)
        raw.dtype.names = tuple(x.lstrip("#") for x in raw.dtype.names)
        g = lambda f, e, p: sum(raw[f"n{f}_{e}_{m}_para{p}"].astype(float)
                                for m in ("local", "elsewhere", "novel") if dlocal or f == "B" or m != "local")
        c0 = np.column_stack([g("B", "obs", 0), g("B", "missing", 0), g("D", "obs", 0), g("D", "missing", 0)])
        c1 = np.column_stack([g("B", "obs", 1), g("B", "missing", 1), g("D", "obs", 1), g("D", "missing", 1)])
        t = c0 + c1
        kB, kD = t[:, 0] + t[:, 3], t[:, 2] + t[:, 1]
        ne = kB + kD
        keys = list(zip(raw["chain"].astype(str), raw["subchain"].astype(int)))
        has = np.array([k in coords for k in keys])
        seenB = t[:, 0] / np.maximum(t[:, 0] + t[:, 1], 1); seenD = t[:, 2] / np.maximum(t[:, 2] + t[:, 3], 1)
        inf = has & (ne >= 10) & ((np.abs(kB - kD) >= ne / 3.0) | (both & (seenB >= 0.5) & (seenD >= 0.5)))
        chains = {}
        for i in np.flatnonzero(inf):
            chains.setdefault(keys[i][0], []).append(i)
        per = {}
        for ch, idx in chains.items():
            idx = np.array(idx)
            st = np.array([coords[keys[i]][1] for i in idx])
            o = np.argsort(st, kind="stable")
            idx = idx[o]
            per[ch] = dict(contig=coords[keys[idx[0]]][0],
                           st=st[o], en=np.array([coords[keys[i]][2] for i in idx]),
                           key=np.array([f"{keys[i][0]}_{keys[i][1]}" for i in idx]),
                           c0=c0[idx], c1=c1[idx], kB=kB[idx], kD=kD[idx], ne=ne[idx],
                           unb=(np.abs(kB - kD) >= ne / 3.0)[idx])   # informative for B or D; the others enter only as H evidence
        if has.sum() < 0.9 * len(raw) or inf.sum() == 0:
            sys.exit(f"FATAL: {name}: {has.sum()} of {len(raw)} subchains have coords, {inf.sum()} informative")
        data[name] = per
        print(f"  {name}: subchains {len(raw)}  with coords {has.sum()}  informative {inf.sum()}", flush=True)
    print(f"loaded {len(data)} strains", flush=True)
    return data


def shortsets(data, maxlen=8):
    """recurrence blacklist, truth-free: short runs per strain and their counts"""
    per_short, cnt = {}, Counter()
    for nm, per in data.items():
        s = set()
        for ch, d in per.items():
            call = (d["kB"] > d["kD"]).astype(np.int8)
            s.update(d["key"][i] for i in short_runs(call, maxlen))
        per_short[nm] = s
        cnt.update(s)
    return per_short, cnt


def emis(d, fn, fp0, rfn, rf0, fp1, rf1, strat, fnH=None):
    """log emissions of B, D (and H when fnH is given: both founders' diagnostic k-mers seen, each missed at rate fnH)"""
    out = np.zeros((len(d["kB"]), 2 if fnH is None else 3))
    sets = [(d["c0"], fp0, rf0)] + ([(d["c1"], fp1, rf1)] if strat else [])
    for cc, fp, rf in sets:
        bo, bm, do, dm = cc.T
        out[:, 0] += bb(bo, bo+bm, 1-fn, rfn) + bb(do, do+dm, fp, rf)
        out[:, 1] += bb(bo, bo+bm, fp, rf) + bb(do, do+dm, 1-fn, rfn)
        if fnH is not None:
            out[:, 2] += bb(bo, bo+bm, 1-fnH, rfn) + bb(do, do+dm, 1-fnH, rfn)
    return out


def segments(d, call, keep):
    """merge consecutive kept calls into (start, end, call) runs"""
    idx = np.flatnonzero(keep)
    segs = []
    for i in idx:
        c = "B" if call[i] == 1 else "D" if call[i] == 0 else "H"
        if segs and segs[-1][2] == c:
            segs[-1][1] = max(segs[-1][1], d["en"][i])
        else:
            segs.append([d["st"][i], d["en"][i], c])
    return segs


if __name__ == "__main__":
    TAG, COORDS, OUT = sys.argv[1:4]
    BF = [l.strip() for l in open(sys.argv[4][7:]) if l.strip()] if sys.argv[4].startswith("blfrom=") else None
    os.makedirs(OUT, exist_ok=True)
    data = load(TAG, COORDS, sys.argv[5 if BF else 4:])
    if BF and (set(BF) - set(data) or len(set(BF)) != len(BF)):
        sys.exit(f"FATAL: blfrom strains missing from the scores or repeated: {sorted(set(BF) - set(data))}")
    per_short, cnt = shortsets({nm: data[nm] for nm in (BF or data)})
    print(f"blacklist from {len(per_short)} of {len(data)} strains; subchains in short runs of >= 3 of them: {sum(1 for v in cnt.values() if v >= 3)}", flush=True)
    R = RATES
    for nm, per in data.items():
        rate = epoch_rate(nm)
        out = open(f"{OUT}/{TAG}.{nm}.seg.tsv", "w")
        out.write("method\tchr\tstart\tend\tcall\n")
        for ch, d in per.items():
            n = len(d["kB"])
            allk = np.ones(n, dtype=bool)
            rc = (d["kB"] > d["kD"]).astype(np.int8)
            mid = (d["st"] + d["en"]) / 2.0
            E_fix = emis(d, 0.03, 0.03, 0.2, 0.2, 0.03, 0.2, strat=False)
            E_mea = emis(d, R["fn"], R["fp_0"], R["rho_fn"], R["rho_fp_0"], R["fp_1"], R["rho_fp_1"], strat=True)
            bl = np.array([cnt[k] - (k in per_short.get(nm, ())) >= 3 for k in d["key"]])
            m20 = d["ne"] >= 20
            V = {"raw": (rc, allk), "median5": (median(rc, 5), allk), "median11": (median(rc, 11), allk)}
            s, w = trans(mid, None)
            V["hmm_fixed"] = (viterbi(E_fix, s, w), allk)
            V["hmm_measured"] = (viterbi(E_mea, s, w), allk)
            for lab, r in (("hmm_scaled", rate), ("hmm_scaled_x0.5", rate / 2), ("hmm_scaled_x2", rate * 2)):
                s, w = trans(mid, r)
                V[lab] = (viterbi(E_mea, s, w), allk)
            for lab, mk in (("hmm_scaled_neff20", m20), ("hmm_scaled_neff20_bl", m20 & ~bl)):
                v = np.zeros(n, dtype=np.int8)
                if mk.sum() >= 2:
                    s, w = trans(mid[mk], rate)
                    v[mk] = viterbi(E_mea[mk], s, w)
                V[lab] = (v, mk)
            for lab, (call, keep) in V.items():
                sg = segments(d, call, keep)
                for x, y in zip(sg, sg[1:]):
                    if y[0] <= x[1]:
                        sys.exit(f"FATAL: {nm} {ch} {lab}: overlapping segments {x} {y}")
                for a, b, c in sg:
                    out.write(f"{lab}\t{d['contig']}\t{a}\t{b}\t{c}\n")
        out.close()
    print("done", flush=True)
