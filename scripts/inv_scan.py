#!/usr/bin/env python3
# Inversions against mm10 in every founder assembly, from whole-genome PAFs (minimap2 or wfmash) of each assembly against mm10.
# Per contig and mm10 chromosome: alignments >= MINAL in contig order (minimap2: primary with MAPQ >= 5, plus its inversion alignments tp:A:I; wfmash PAFs have no tp tag);
# the strand with most aligned bp is the contig's orientation (+ for every contig once inv_orient.sh turned them forward).
# A run of consecutive opposite-strand alignments with mm10 span >= MINSPAN is an inversion candidate when the contig has orientation-strand alignments on both sides:
#   default: on the same chromosome within 2 Mb of the run;
#   "flank" (user 2026-12-11): on each side a chain of orientation-strand alignments next to the run on the contig (gaps on mm10 <= max(inversion length, 10 kb))
#   reaches past the breakpoint on mm10 by >= 2 kb, or >= 1 kb when the chain aligns with identity >= 99% (user 2026-12-11: a flank of one inversion length
#   dropped the long inversions, a couple of kb is enough, 1 kb where the alignment is good).
# Pieces of a run > 10 kb on mm10 from both run neighbours are left out (our DBA/2J chr9: a 4 kb piece at 124.003 Mb inside the 124.25-124.48 Mb run stretched it to 474 kb).
# A run whose alignments cover < 50% of its mm10 span is dropped (user ok 2026-12-11; check that no Ferraj inversion is lost; Keane chr10 57.44-58.23 Mb: two 6-13 kb pieces at 85% identity, repeat copies 792 kb apart).
# Candidates of different assemblies that overlap by >= 50% of each (reciprocal) are one event.
# Known answer: every row of <dir>/known.tsv (assembly, chrom, start, end) must come out as a candidate covering >= 50% of the known span.
# Several aligners: every <assembly>.<aligner>.paf (aligner mm2, mm2small or wfm) is scanned on its own and the candidates are pooled (column aligners).
# Event start/end: the minimap2 candidate (mm2, mm2small or a no-CIGAR PAF) with the median start, wfmash's only when no minimap2 candidate (user 2026-12-11: wfmash ends are less exact).
# Usage: inv_scan.py <dir with <assembly>.paf or <assembly>.<aligner>.paf, assemblies.tsv, known.tsv> <out.tsv> [min inversion span, default 50000] [min alignment length, default 10000] [flank]
import sys, collections, os
d, out = sys.argv[1:3]; MINSPAN = int(sys.argv[3]) if len(sys.argv) > 3 else 50_000; MINAL = int(sys.argv[4]) if len(sys.argv) > 4 else 10_000
FLANK = len(sys.argv) > 5 and sys.argv[5] == "flank"
print(f"dir {d}, min inversion {MINSPAN} bp, min alignment {MINAL} bp, flank rule {FLANK}", file=sys.stderr)
asm = [l.rstrip("\n").split("\t") for l in open(f"{d}/assemblies.tsv")]
known = [l.rstrip("\n").split("\t") for l in open(f"{d}/known.tsv")]

def reach(v, k, step, ori, a, b, L):  # from alignment k walk the contig by step; how far past the breakpoint the chain of ori alignments reaches on mm10, and its identity
    G = max(L, 10_000); after = (step == 1) == (ori == "+"); edge = cur = b if after else a; m = bl = 0
    while 0 <= k < len(v) and v[k][2] == ori:
        ts, te = v[k][3], v[k][4]
        if a <= ts and te <= b: k += step; continue   # a copy of part of the inverted region in mm10 orientation (Keane chr9 124.27-124.28 Mb): skipped
        if after and ts <= cur + G and te > cur: cur = te
        elif not after and te >= cur - G and ts < cur: cur = ts
        else: break
        m += v[k][5]; bl += v[k][6]; k += step
    return abs(cur - edge), m / bl if bl else 0
flank_ok = lambda r: r[0] >= 2000 or (r[0] >= 1000 and r[1] >= 0.99)

cand = []; drop = collections.Counter()
for n, par, f in asm:
  pafs = [x for x in [f"{d}/{n}.paf"] + [f"{d}/{n}.{t}.paf" for t in ("mm2", "mm2small", "wfm")] if os.path.exists(x)]   # fixed names: a glob would match other assemblies (".p_ctg" vs ".p_ctg.curated")
  if not pafs: sys.exit(f"FATAL: no PAF for {n} in {d}")
  for paf in pafs:
    tool = os.path.basename(paf)[len(n) + 1:-4] or "paf"; al = collections.defaultdict(list)
    for l in open(paf):
        t = l.rstrip("\n").split("\t"); tp = next((x[5] for x in t[12:] if x.startswith("tp:A:")), "P")
        if int(t[3]) - int(t[2]) < MINAL or tp not in "PI" or (tp == "P" and int(t[11]) < 5): continue
        al[t[0], t[5].split("#")[-1]].append((int(t[2]), int(t[3]), t[4], int(t[7]), int(t[8]), int(t[9]), int(t[10])))
    k0 = len(cand)
    for (ctg, chrom), v in al.items():
        v.sort(); bp = collections.Counter()
        for qs, qe, sd, ts, te, _, _ in v: bp[sd] += te - ts
        ori = bp.most_common(1)[0][0]; i = 0
        while i < len(v):
            if v[i][2] == ori: i += 1; continue
            j = i
            while j + 1 < len(v) and v[j + 1][2] != ori: j += 1
            r = v[i:j + 1]; s, i = i, j + 1   # a piece > 10 kb on mm10 from both run neighbours is a stray repeat copy: left out of span and coverage
            gap = lambda x, y: max(x[3], y[3]) - min(x[4], y[4])
            r = [x for k, x in enumerate(r) if len(r) == 1 or min(gap(x, r[k + d]) for d in (-1, 1) if 0 <= k + d < len(r)) <= 10_000]
            if not r: drop["opposite-strand pieces far apart on mm10 (repeat copies)"] += 1; continue
            a, b = min(x[3] for x in r), max(x[4] for x in r); L = b - a
            if L < MINSPAN: drop["inversion shorter than min span"] += 1; continue
            iv = sorted((x[3], x[4]) for x in r); cov = e0 = 0
            for x0, x1 in iv: cov += max(0, x1 - max(x0, e0)); e0 = max(e0, x1)
            if cov < 0.5 * L: drop["opposite-strand alignments cover < 50% of their mm10 span"] += 1; continue
            if FLANK:
                if not (flank_ok(reach(v, s - 1, -1, ori, a, b, L)) and flank_ok(reach(v, j + 1, 1, ori, a, b, L))): drop["flank < 2 kb (or < 1 kb at identity >= 99%) on one side"] += 1; continue
            else:
                near = lambda x: x[2] == ori and min(abs(x[4] - a), abs(x[3] - b)) < 2_000_000
                if not (any(near(x) for x in v[:s]) and any(near(x) for x in v[j + 1:])): drop["no flank within 2 Mb on one side"] += 1; continue
            cand.append((n, par, chrom, a, b, ctg, tool))
    print(f"{n}\t{par}\t{tool}\tcontig-chromosome pairs {len(al)}\tinversion candidates {len(cand) - k0}", file=sys.stderr)
print(f"opposite-strand runs dropped: {dict(drop)}", file=sys.stderr)
for n, chrom, a, b in known:
    a, b = int(a), int(b)
    if not any(c[0] == n and c[2] == chrom and min(b, c[4]) - max(a, c[3]) >= 0.5 * (b - a) for c in cand):
        sys.exit(f"FATAL: known {chrom} {a:,}-{b:,} inversion not found in {n}")
print(f"known answers found: {len(known)}/{len(known)}", file=sys.stderr)
ev = []  # events: candidates overlapping by >= 50% of both merged
for c in sorted(cand, key=lambda c: (c[2], c[3])):
    for e in ev:
        if e["chrom"] == c[2] and min(e["end"], c[4]) - max(e["start"], c[3]) >= 0.5 * max(e["end"] - e["start"], c[4] - c[3]):
            e["start"] = min(e["start"], c[3]); e["end"] = max(e["end"], c[4]); e["hits"].append(c); break
    else: ev.append({"chrom": c[2], "start": c[3], "end": c[4], "hits": [c]})
NB = [n for n, p, f in asm if p == "B"]; ND = [n for n, p, f in asm if p == "D"]
WHOLE_D = [n for n in ND if "hap" not in n and "haplotype" not in n]
ck = lambda c: (int(c[3:]) if c[3:].isdigit() else 100, c)
with open(out, "w") as o:
    o.write("chrom\tstart\tend\tspan_bp\tB_assemblies\tD_whole_assemblies\tD_haplotype_assemblies\tB_names\tD_whole_names\taligners\n")
    for e in sorted(ev, key=lambda e: (ck(e["chrom"]), e["start"])):
        hb = sorted({c[0] for c in e["hits"] if c[1] == "B"}); hd = sorted({c[0] for c in e["hits"] if c[0] in WHOLE_D}); hh = {c[0] for c in e["hits"] if c[1] == "D"} - set(hd)
        mh = [c for c in e["hits"] if c[6] != "wfm"]; mh.sort(key=lambda c: c[3]); a0, b0 = (mh[len(mh) // 2][3], mh[len(mh) // 2][4]) if mh else (e["start"], e["end"])   # user 2026-12-11: minimap2 ends, wfmash ends are less exact
        o.write(f"{e['chrom']}\t{a0}\t{b0}\t{b0 - a0}\t{len(hb)}/{len(NB)}\t{len(hd)}/{len(WHOLE_D)}\t{len(hh)}/{len(ND) - len(WHOLE_D)}\t{','.join(hb) or '.'}\t{','.join(x.split('__')[-1] for x in hd) or '.'}\t{','.join(sorted({c[6] for c in e['hits']}))}\n")
print(f"candidates {len(cand)}, events {len(ev)}; whole D assemblies {len(WHOLE_D)}: {WHOLE_D}", file=sys.stderr)
