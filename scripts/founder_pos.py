#!/usr/bin/env python3
# founder_pos.py place <assembly.fa.gz> <sample.txt> <assembly-to-mm10.paf> <out.pos.tsv>
#   finds each sampled k-mer in the assembly (single copy) and moves its position to mm10 along the primary alignment (MAPQ >= 5, >= 10 kb) that covers it
# founder_pos.py analyze <fpos dir> <calls/final dir> <strains.list> <out prefix> [R]
#   with R > 0 (user 2026-12-12: is a B assembly better than Keane on single autosomes?): R replicates resample the 152 strains and each assembly's own k-mers
#   with replacement, per mm10 chromosome; <out>.boot.tsv gives each assembly's error with a 95% interval and the share of replicates with an error below / above
#   the reference assembly of its parent (B: Keane; D: our curated DBA/2J; user 2026-12-12: B and D chosen chromosome by chromosome)
#   (replicate 0 without resampling must reproduce the main table's error, FATAL otherwise).
#   per union k-mer: strains with the k-mer's parent genotype at its mm10 spot that carry it, and strains with the other parent's genotype that carry it;
#   supported = carried by >= 50% of >= 10 same-parent strains and <= 10% of >= 10 other-parent strains (sequence of the BXD founder);
#   unsupported = carried by <= 10% of >= 10 same-parent strains (not in the founder: assembly error or sequence of today's stock only).
#   Per assembly, per mm10 chromosome and 10 Mb bin: its own sampled k-mers supported / unsupported (error rate), and the share of all supported union
#   k-mers of that bin it holds anywhere (completeness).
import sys, gzip, time, collections, statistics as st
import numpy as np
K = 21; LUT = np.full(256, 255, np.uint8)
for i, c in enumerate(b"ACGT"): LUT[c] = i; LUT[c + 32] = i
log = lambda *a: print(time.strftime("%F %T"), *a, file=sys.stderr, flush=True)
def enc(ks): return np.array(sorted(int("".join("0123"["ACGT".index(c)] for c in k), 4) for k in ks), dtype=np.uint64)
def dec(x): return "".join("ACGT"[(int(x) >> (2 * (K - 1 - j))) & 3] for j in range(K))
def fasta(f):
    name, seq = None, []
    for l in gzip.open(f, "rt"):
        if l[0] == ">":
            if name: yield name, "".join(seq)
            name, seq = l[1:].split()[0], []
        else: seq.append(l.strip())
    if name: yield name, "".join(seq)
def place(fa, samp, paf, out):
    S = enc(l.split()[0] for l in open(samp)); log("sample", len(S))
    al = collections.defaultdict(list)
    for l in open(paf):
        t = l.rstrip("\n").split("\t")
        if "tp:A:P" in t[12:] and int(t[11]) >= 5 and int(t[3]) - int(t[2]) >= 10000: al[t[0]].append((int(t[2]), int(t[3]), t[4], t[5], int(t[7]), int(t[8])))
    log("primary alignments kept", sum(len(v) for v in al.values()), "contigs", len(al))
    seen = np.zeros(len(S), bool); n_un = 0
    with open(out, "w") as o:
        for name, seq in fasta(fa):
            b = LUT[np.frombuffer(seq.encode(), np.uint8)]; L = len(b) - K + 1
            if L <= 0: continue
            bad = np.concatenate([[0], np.cumsum(b == 255)]); ok = (bad[K:] - bad[:-K]) == 0
            b = np.where(b == 255, 0, b).astype(np.uint64); f = np.zeros(L, np.uint64); r = np.zeros(L, np.uint64)
            for j in range(K):
                f = (f << np.uint64(2)) | b[j:j + L]; r |= (np.uint64(3) - b[j:j + L]) << np.uint64(2 * j)
            c = np.minimum(f, r); idx = np.nonzero(ok & ((c >> np.uint64(36)) == np.uint64(6)))[0]
            h = idx[np.isin(c[idx], S)]
            if not len(h): continue
            hi = np.searchsorted(S, c[h])
            if seen[hi].any() or len(np.unique(hi)) != len(hi): sys.exit(f"FATAL: a sampled k-mer occurs twice ({name}), single-copy filter broken")
            seen[hi] = True
            bl = sorted(al.get(name, [])); bs = np.array([x[0] for x in bl], np.int64)
            j = np.searchsorted(bs, h, "right") - 1 if bl else np.full(len(h), -1)
            for q, k, i in zip(h.tolist(), c[h].tolist(), j.tolist()):
                if i < 0 or q >= bl[i][1]: o.write(f"{dec(k)}\t{name}\t{q}\t.\t.\n"); n_un += 1; continue
                qs, qe, sd, tn, ts, te = bl[i]   # overlapping primaries: the one starting last before q
                o.write(f"{dec(k)}\t{name}\t{q}\t{tn}\t{ts + (q - qs) if sd == '+' else te - (q - qs) - K}\n")
            log(name, len(seq), "hits", len(h))
    if not seen.all(): sys.exit(f"FATAL: {int((~seen).sum())} sampled k-mers not found in the assembly")
    log("placed", len(S) - n_un, "unplaced (no primary alignment)", n_un)
def analyze(d, calls, lst, pre, R="0"):
    R = int(R); ck = lambda c: (int(c[3:]) if c[3:].isdigit() else 100, c)
    asm = [l.rstrip("\n").split("\t") for l in open(f"{d}/assemblies.tsv")]
    strains = [l.split("\t")[0] for l in open(lst)]
    if len(strains) != 152 or len(asm) != 22: sys.exit("FATAL: want 152 strains and 22 assemblies")
    seg = collections.defaultdict(lambda: collections.defaultdict(list))   # strain -> chrom -> (start, end, call)
    for s in strains:
        for l in open(f"{calls}/final.{s}.seg.tsv"):
            t = l.rstrip("\n").split("\t")
            if t[0] == "final": seg[s][t[1]].append((int(t[2]), int(t[3]), t[4]))
    BIN = 10_000_000; rows = []; bo = []
    for par, oth in (("B", "D"), ("D", "B")):
        U = [l.strip() for l in open(f"{d}/u_{par}.txt")]; ui = {k: i for i, k in enumerate(U)}; log(par, "union", len(U))
        own = {n: [l.split()[0] for l in open(f"{d}/asm/{n}.sample.txt")] for n, p, f in asm if p == par}
        place_ = collections.defaultdict(list)
        for n in own:
            for l in open(f"{d}/asm/{n}.pos.tsv"):
                k, _, _, c, p = l.rstrip("\n").split("\t")
                if c != ".": place_[k].append((c.split("#")[-1], int(p)))
        pos = {}; n_conf = 0
        for k, v in place_.items():
            cs = collections.Counter(c for c, _ in v); c, m = cs.most_common(1)[0]
            if m < len(v): n_conf += 1; continue
            pos[k] = (c, int(st.median(p for _, p in v)))
        log(par, "placed", len(pos), "placed on different chromosomes by different assemblies (dropped)", n_conf, "unplaced", len(U) - len(place_))
        car = np.zeros((len(U), len(strains)), bool)
        for j, s in enumerate(strains):
            for l in open(f"{d}/out/{s}.{par}.txt"):
                i = ui.get(l.strip())
                if i is None: sys.exit(f"FATAL: {s} carries a k-mer outside union {par}")
                car[i, j] = True
        code = {par: 1, oth: 2}; sup = {}; cls = collections.Counter()
        byc = collections.defaultdict(list); keep = {}
        for k, (c, p) in pos.items(): byc[c].append(k)
        for c, ks in byc.items():   # genotype of every strain at every k-mer spot of chromosome c: 1 same parent, 2 other parent, 0 H / no call
            P = np.array([pos[k][1] for k in ks], np.int64); G = np.zeros((len(ks), len(strains)), np.uint8)
            for j, s in enumerate(strains):
                sg = sorted(seg[s].get(c, []))
                if not sg: continue
                a = np.array([x[0] for x in sg]); b = np.array([x[1] for x in sg]); g = np.array([code.get(x[2], 0) for x in sg], np.uint8)
                i = np.searchsorted(a, P, "right") - 1; v = (i >= 0) & (P < b[np.maximum(i, 0)]); G[v, j] = g[i[v]]
            C = car[[ui[k] for k in ks]]
            if R: keep[c] = (ks, C, G)
            nP = (G == 1).sum(1); nO = (G == 2).sum(1)
            fP = (C & (G == 1)).sum(1) / np.maximum(nP, 1); fO = (C & (G == 2)).sum(1) / np.maximum(nO, 1)
            for k, a1, a2, x1, x2 in zip(ks, nP.tolist(), nO.tolist(), fP.tolist(), fO.tolist()):
                if a1 < 10: cls["fewer than 10 same-parent strains"] += 1; continue
                v = "sup" if x1 >= 0.5 and a2 >= 10 and x2 <= 0.1 else "uns" if x1 <= 0.1 else "amb"; sup[k] = v; cls[v] += 1
        log(par, "classes", dict(cls))
        held = {n: {l.split()[0] for l in open(f"{d}/asm/{n}.has_u.txt")} for n in own}
        for n in own:
            if set(own[n]) - set(U): sys.exit(f"FATAL: {n} sample k-mers missing from union {par}")
            acc = collections.defaultdict(collections.Counter)
            for k in own[n]:
                if k in sup: c, p = pos[k]; acc[c, "all"][sup[k]] += 1; acc[c, p // BIN][sup[k]] += 1
            for k, v in sup.items():
                if v == "sup": c, p = pos[k]; h = k in held[n]
                else: continue
                for key in ((c, "all"), (c, p // BIN)): acc[key]["u_sup"] += 1; acc[key]["u_held"] += h
            for (c, b), x in acc.items():
                rows.append((par, n, c, b, x["sup"], x["uns"], x["amb"], x["uns"] / max(1, x["sup"] + x["uns"]), x["u_sup"], x["u_held"] / max(1, x["u_sup"])))
        if R:
            ref = {"B": "Keane", "D": "DBA_2J.HiFiONTHiC.hifiasm024.OurHiFi.ul35kb__DBA_2J.HiFiONTHiC.hifiasm024.OurHiFi.ul35kb.hic.p_ctg.curated"}[par]
            def cls_(C, G):
                nP = (G == 1).sum(1); nO = (G == 2).sum(1); fP = (C & (G == 1)).sum(1) / np.maximum(nP, 1); fO = (C & (G == 2)).sum(1) / np.maximum(nO, 1)
                v = np.where((fP >= 0.5) & (nO >= 10) & (fO <= 0.1), 1, np.where(fP <= 0.1, 2, 3)); v[nP < 10] = 0; return v
            err = lambda v, o: (v[o] == 2).sum() / max(1, ((v[o] == 1) | (v[o] == 2)).sum())
            main = {(r[1], r[2]): r[7] for r in rows if r[0] == par and r[3] == "all"}; rng = np.random.default_rng(1)
            for c, (ks, C, G) in sorted(keep.items(), key=lambda x: ck(x[0])):
                ki = {k: i for i, k in enumerate(ks)}; idx = {n: np.array([ki[k] for k in own[n] if k in ki], np.int64) for n in own}; v0 = cls_(C, G)
                for n in own:
                    if (n, c) in main and abs(err(v0, idx[n]) - main[n, c]) > 1e-12: sys.exit(f"FATAL: replicate 0 error {err(v0, idx[n])} != table {main[n, c]} for {n} {c}")
                E = {n: np.full(R, np.nan) for n in own}
                for r in range(R):
                    j = rng.integers(0, C.shape[1], C.shape[1]); v = cls_(C[:, j], G[:, j])
                    for n in own:
                        if len(idx[n]): E[n][r] = err(v, idx[n][rng.integers(0, len(idx[n]), len(idx[n]))])
                for n in own:
                    if (n, c) not in main: continue
                    bo.append((par, c, n, main[n, c], np.nanpercentile(E[n], 2.5), np.nanpercentile(E[n], 97.5), np.mean(E[n] < E[ref]), np.mean(E[n] > E[ref])))
                log("boot", par, c, R, "replicates")
    if R:
        with open(f"{pre}.boot.tsv", "w") as o:
            o.write("parent\tchrom\tassembly\terror\terror_lo95\terror_hi95\tshare_below_ref\tshare_above_ref\n")
            for x in bo: o.write(f"{x[0]}\t{x[1]}\t{x[2]}\t{x[3]:.5f}\t{x[4]:.5f}\t{x[5]:.5f}\t{x[6]:.3f}\t{x[7]:.3f}\n")
        log("wrote", f"{pre}.boot.tsv", len(bo), "rows")
    with open(f"{pre}.tsv", "w") as o:
        o.write("parent\tassembly\tchrom\tbin10Mb\tsupported\tunsupported\tambiguous\terror_rate\tunion_supported\tcompleteness\n")
        for r in sorted(rows, key=lambda r: (r[0], ck(r[2]), -1 if r[3] == "all" else r[3], r[1])):
            o.write("\t".join(map(str, r[:7])) + f"\t{r[7]:.4f}\t{r[8]}\t{r[9]:.4f}\n")
    log("wrote", f"{pre}.tsv", len(rows), "rows")
if __name__ == "__main__":
    {"place": place, "analyze": analyze}[sys.argv[1]](*sys.argv[2:])
