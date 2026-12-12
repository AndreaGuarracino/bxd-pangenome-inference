# For each DBA/2J assembly: is the chr3 / chr6 segment inverted relative to its flanks?
# PAFs from `minimap2 -x asm5 q.fa <assembly>`: target = mm10 region (chr3:28.35-32.25, chr6:132.60-133.20 Mb), query = assembly contigs.
# Anchors: the alignment with most matches (MAPQ >= 20, >= 5 kb) starting in the left flank, and ending in the right flank; both must be on the same contig and strand.
# Segment: alignments of that contig, inside the query interval between the anchors; union of mm10 bp of their CIGAR runs per strand (same as anchors / opposite).
import sys, glob, os, collections, re
OFF = {"chr3:28350000-32250000": 28349999, "chr6:132600000-133200000": 132599999}
SEG = {"chr3": (28849036, 31719001), "chr6": (132799312, 132987566)}
fs = sorted(glob.glob(f"{sys.argv[1]}/*.paf"))
if len(fs) != 17: sys.exit(f"FATAL: {len(fs)} PAFs, expected 17")
def pieces(t):  # matched runs (target start, end) of one PAF line, split at indels >= 1 kb (as notes/fig/fig_dot_dba.py)
    cg = next(x[5:] for x in t[12:] if x.startswith("cg:Z:")).strip(); tp, a, out = int(t[7]), None, []
    for n, op in re.findall(r"(\d+)([MIDX=])", cg):
        n = int(n)
        if op in "MX=": a = tp if a is None else a; tp += n
        else:
            if n >= 1000 and a is not None: out.append((a, tp)); a = None
            if op == "D": tp += n
    if a is not None: out.append((a, tp))
    return out
def union(iv):
    n = 0; e = -1
    for a, b in sorted(iv):
        if b > e: n += b - max(a, e); e = b
    return n
print("assembly\tchr\tcontig\tleft_anchor_kb\tright_anchor_kb\tsame_bp\topposite_bp\tsegment_bp\tinverted")
for f in fs:
    al = collections.defaultdict(list)
    for l in open(f):
        t = l.split("\t")
        if int(t[11]) < 20 or int(t[10]) < 5000: continue
        c = t[5].split(":")[0]; o = OFF[t[5]]
        al[c].append(dict(ts=int(t[7]) + o, te=int(t[8]) + o, st=t[4], q=t[0], qs=int(t[2]), qe=int(t[3]), m=int(t[9]), runs=[(x + o, y + o) for x, y in pieces(t)]))
    name = os.path.basename(f)[:-4].replace(".fa.gz", "").replace(".fasta.gz", "")
    for c, (s0, s1) in SEG.items():
        L = [x for x in al[c] if x["ts"] < s0 - 10000]; R = [x for x in al[c] if x["te"] > s1 + 10000]  # anchors start (end) at least 10 kb into the left (right) flank
        if not L or not R: print(f"{name}\t{c}\t.\t.\t.\t.\t.\t{s1 - s0}\tno_anchor"); continue
        la, ra = max(L, key=lambda x: x["m"]), max(R, key=lambda x: x["m"])
        if la["q"] != ra["q"] or la["st"] != ra["st"]:
            print(f"{name}\t{c}\t{la['q']}|{ra['q']}\t{la['m'] // 1000}\t{ra['m'] // 1000}\t.\t.\t{s1 - s0}\tanchors_differ"); continue
        q0, q1 = min(la["qs"], ra["qs"]), max(la["qe"], ra["qe"])
        seg = [x for x in al[c] if x["q"] == la["q"] and x["qe"] > q0 and x["qs"] < q1 and x["te"] > s0 and x["ts"] < s1]
        same = union([(max(a, s0), min(b, s1)) for x in seg if x["st"] == la["st"] for a, b in x["runs"] if b > s0 and a < s1])  # CIGAR runs, not the chain span
        opp = union([(max(a, s0), min(b, s1)) for x in seg if x["st"] != la["st"] for a, b in x["runs"] if b > s0 and a < s1])
        v = "yes" if opp >= 0.5 * (s1 - s0) and same < 0.05 * (s1 - s0) else "no" if same >= 0.5 * (s1 - s0) and opp < 0.05 * (s1 - s0) else "unclear"  # the rest of the segment: inverted repeats at the edges, MAPQ < 20
        print(f"{name}\t{c}\t{la['q']}\t{la['m'] // 1000}\t{ra['m'] // 1000}\t{same}\t{opp}\t{s1 - s0}\t{v}")
