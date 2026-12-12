"""Per strain, the k-mer "markers" (graph subchains) inside the chr3 and chr6 DBA/2J inversions, or crossing their edges, and how they vote.
A subchain votes as in smooth_seg.py load(): kB = B k-mers seen + D k-mers missing, kD = D seen + B missing, informative if kB + kD >= 10;
B or D if |kB - kD| >= (kB + kD) / 3, else "both" (k-mers of both founders, H evidence).
Usage: inv_markers.py <coords.tsv> <out.tsv> <method> <scores.tsv>...   (scores.<tag>.<strain>.tsv)
Also writes <out>.sub.tsv: one row per strain and subchain in the segment or its flanks (chr3 1 Mb, chr6 0.3 Mb), for the figure."""
import csv, sys, os, time, collections
COORDS, OUT, METHOD, FILES = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4:]
SEG = {"chr3": (28849036, 31719001), "chr6": (132799312, 132987566)}
FL = {"chr3": 1_000_000, "chr6": 300_000}
print(time.strftime("%F %T"), "start", METHOD, COORDS, len(FILES), "files", flush=True)
POS = {}
inside = {}  # (chain, subchain) -> (chr, "inside" or "edge"): mm10 interval inside a segment, or overlapping it and crossing an edge
for r in csv.DictReader(open(COORDS), delimiter="\t"):
    c = r["mm10_contig"]
    if c in SEG and r["mm10_start"] and int(r["mm10_start"]) < SEG[c][1] + FL[c] and int(r["mm10_end"]) > SEG[c][0] - FL[c]:
        st, en = int(r["mm10_start"]), int(r["mm10_end"])
        inside[(r["chain"], int(r["subchain"]))] = (c, "inside" if SEG[c][0] <= st and en <= SEG[c][1] else "edge" if st < SEG[c][1] and en > SEG[c][0] else "flank")
        POS[(r["chain"], int(r["subchain"]))] = (st, en)
        if inside[(r["chain"], int(r["subchain"]))][1] == "edge": print("edge subchain", r["chain"], r["subchain"], c, r["mm10_start"], r["mm10_end"], flush=True)
n = collections.Counter(inside.values())
print("subchains overlapping:", dict(n), flush=True)
if any(n[c, "inside"] + n[c, "edge"] == 0 or n[c, "flank"] == 0 for c in SEG): sys.exit(f"FATAL: no subchain overlaps a segment: {dict(n)}")
with open(OUT, "w") as o, open(OUT[:-4] + ".sub.tsv", "w") as q:
    q.write("method\tstrain\tchr\tstart\tend\tclass\tkB\tkD\tvote\n")
    o.write("method\tstrain\tchr\tclass\tsubchains\tinformative\tB\tD\tboth\n")
    for f in FILES:
        s = os.path.basename(f).split(".", 2)[2][:-4]; cnt = {k: [0, 0, 0, 0, 0] for k in n}; hdr = None; seen = 0
        for l in open(f):
            t = l.rstrip("\n").split("\t")
            if l.startswith("#SUBCHAIN_SCORE"): hdr = {k: i for i, k in enumerate(t)}; continue
            if hdr is None: sys.exit(f"FATAL: {f} has no header before the data")
            key = (t[hdr["chain"]], int(t[hdr["subchain"]])); c = inside.get(key)  # (chr, class)
            if c is None: continue
            seen += 1
            v = lambda f_, e: sum(float(t[hdr[f"n{f_}_{e}_{m}_para{p}"]]) for m in ("local", "elsewhere", "novel") for p in (0, 1))
            kB, kD = v("B", "obs") + v("D", "missing"), v("D", "obs") + v("B", "missing")
            x = cnt[c]; x[0] += 1
            vote = "."
            if kB + kD >= 10:
                x[1] += 1
                if abs(kB - kD) >= (kB + kD) / 3: x[2 if kB > kD else 3] += 1; vote = "B" if kB > kD else "D"
                else: x[4] += 1; vote = "H"
            q.write(f"{METHOD}\t{s}\t{c[0]}\t{POS[key][0]}\t{POS[key][1]}\t{c[1]}\t{kB:g}\t{kD:g}\t{vote}\n")
        if seen != len(inside): sys.exit(f"FATAL: {s}: {seen} of {len(inside)} inside subchains in the scores")
        for k in sorted(n): o.write(f"{METHOD}\t{s}\t{k[0]}\t{k[1]}\t" + "\t".join(map(str, cnt[k])) + "\n")
        print(s, dict(cnt), flush=True)
print(time.strftime("%F %T"), "end", len(FILES), "strains", flush=True)
