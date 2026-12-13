#!/usr/bin/env python3
# Check every lifted marker with its own sequence (user 2026-12-12: "controlla tutto di tutto" on the GN mm10 -> GRCm39 liftover).
# For each marker the 1,001 bp of mm10 around it (500 each side, clipped at chromosome ends) were mapped to all of GRCm39 (minimap2 -c --eqx -x asm5 -N 100 -p 0.5 --secondary=yes).
# The marker base is walked through each hit's CIGAR. flank = exact_unique (one hit covering the whole flank with 0 differences), exact_multi (two or more such hits),
#   best_unique (no exact hit; the hit with the most matching bases beats the next by >= 5), best_tied, none (no hit covers the marker base).
# Each method (ours = our chain, ucsc = UCSC mm10ToMm39 chain) is then: agree (same position as the flank answer), differ, lost (method gave no position), or untestable (flank exact_multi, best_tied or none).
# Known answer: planted hits on + and - with an indel must give hand-computed positions, and the class rules must give the expected classes.
# Usage: flank_check.py <flank.paf> <flank offsets: id chrom flank_start(1-based) marker_pos> <ours gn_mm39.tsv> <ucsc.lifted.bed> <out.tsv>
import sys, re, collections
def walk(t, off):  # marker base at 0-based offset off of the flank; returns 1-based target position or None
    qs, qe, sd, ts, cg = int(t[2]), int(t[3]), t[4], int(t[7]), next(x[5:] for x in t[12:] if x.startswith("cg:Z:"))
    if not qs <= off < qe: return None
    q = qs if sd == "+" else qe; p = ts
    for n, op in re.findall(r"(\d+)([=XID])", cg):
        n = int(n); d = (off - q) if sd == "+" else (q - 1 - off)
        if op in "=X":
            if 0 <= d < n: return p + d + 1
            q = q + n if sd == "+" else q - n; p += n
        elif op == "I":
            if 0 <= d < n: return None
            q = q + n if sd == "+" else q - n
        else: p += n
    sys.exit(f"FATAL: CIGAR walk did not reach offset {off}")
def classify(hits, off, ql):  # hits: PAF rows of one flank
    ex = [(t[5], walk(t, off)) for t in hits if int(t[2]) == 0 and int(t[3]) == ql and "NM:i:0" in t[12:] and walk(t, off)]
    if len(ex) == 1: return "exact_unique", ex[0], 0
    if len(ex) > 1: return "exact_multi", None, len(ex)
    sc = sorted(((int(t[9]), t[5], walk(t, off)) for t in hits if walk(t, off)), reverse=True)
    if not sc: return "none", None, 0
    if len(sc) == 1 or sc[0][0] - sc[1][0] >= 5: return "best_unique", (sc[0][1], sc[0][2]), ql - sc[0][0]
    return "best_tied", None, ql - sc[0][0]
# known answer
A = ["f\t21\t0\t21\t+\tT\t100\t10\t31\t21\t21\t60\tNM:i:0\tcg:Z:21=", "f\t21\t0\t21\t-\tT\t100\t50\t72\t21\t22\t60\tNM:i:1\tcg:Z:10=1D11="]
B = [x.split("\t") for x in A]
want = [(walk(B[0], 10), 21), (walk(B[1], 10), 62), (walk(B[1], 0), 72), (walk(B[1], 20), 51)]
if any(a != b for a, b in want): sys.exit(f"FATAL: walk known answer failed {want}")
c = [classify([B[0]], 10, 21)[0], classify(B, 10, 21)[0], classify([B[1]], 10, 21)[0], classify([B[0], B[0]], 10, 21)[0]]
if c != ["exact_unique", "exact_unique", "best_unique", "exact_multi"]: sys.exit(f"FATAL: class known answer failed {c}")
print(f"known answer passed: positions {want}, classes {c}", file=sys.stderr)
paf, offs, ours, ucsc, out = sys.argv[1:6]
H = collections.defaultdict(list)
for l in open(paf): t = l.rstrip("\n").split("\t"); H[t[0]].append(t)
O = {t[0]: t for t in (l.rstrip("\n").split("\t") for l in open(offs))}
R = {t[0]: t for t in (l.rstrip("\n").split("\t") for l in open(ours)) if t[0] != "id"}
U = {t[3]: (t[0], int(t[2])) for t in (l.rstrip("\n").split("\t") for l in open(ucsc))}
if set(O) != set(R): sys.exit(f"FATAL: {len(O)} flanks vs {len(R)} lifted markers")
n = collections.Counter()
with open(out, "w") as o:
    o.write("id\tmm10_chrom\tmm10_pos\tflank\tflank_chrom\tflank_pos\tflank_diffs_or_copies\tours_chrom\tours_pos\tours\tucsc_chrom\tucsc_pos\tucsc\n")
    for i, (_, c, fs, mp) in O.items():
        fs, mp = int(fs), int(mp); ql = int(H[i][0][1]) if H[i] else 0
        cl, pos, k = classify(H[i], mp - fs, ql) if H[i] else ("none", None, 0)
        oc, op = (R[i][4], int(R[i][5])) if R[i][3] == "ok" else (".", None)
        uc, up = U.get(i, (".", None))
        v = lambda ch, p: "lost" if p is None else "untestable" if pos is None else "agree" if (ch, p) == pos else "differ"
        vo, vu = v(oc, op), v(uc, up); n[cl, vo, vu] += 1
        o.write(f"{i}\t{c}\t{mp}\t{cl}\t{pos[0] if pos else '.'}\t{pos[1] if pos else '.'}\t{k}\t{oc}\t{op or '.'}\t{vo}\t{uc}\t{up or '.'}\t{vu}\n")
for (cl, vo, vu), k in sorted(n.items()): print(f"flank {cl}\tours {vo}\tucsc {vu}\t{k}")
if sum(n.values()) != len(O): sys.exit("FATAL: count mismatch")
