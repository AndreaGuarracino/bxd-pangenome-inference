"""PHI output as B/D segments: which graph haplotype each window of the PHI sequence copies.

Walk sequences are rebuilt from the GFA (S lines and W walks). The PHI sequence is aligned to each walk with minimap2 (asm5, cs tag).
Per WIN bp of the PHI sequence: mismatches plus indel bases against each walk, over the bases aligned; the walk with the fewest
wins (mm10 and mhaESC are B, DBA2J is D); ties between B and D, or windows aligned to none, are U. Positions on mm10 come from
the alignment to the mm10 walk. Writes a segment file (method chr start end call) and counts B-to-B walk changes apart.
Usage: phi_bd.py <graph.gfa> <phi.fa> <chrom> <win_bp> <minimap2> <threads> <out.seg.tsv>
"""
import collections, os, re, subprocess, sys

GFA, PHI, CHR, WIN, MM2, T, OUT = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), sys.argv[5], sys.argv[6], sys.argv[7]
PAR = {"mm10": "B", "mhaESC": "B", "DBA2J": "D"}
S, W, OFF = {}, [], 0
for l in open(GFA):
    if l[0] == "S":
        _, i, s = l.split("\t")[:3]; S[i] = s.strip()
    elif l[0] == "W":
        x = l.rstrip("\n").split("\t"); W.append((x[1], f"{x[1]}#{x[3]}#{x[4]}", x[6]))
        if x[1] == "mm10":
            OFF = int(x[4])                              # mm10 walk start: block coordinates to chromosome ones
rc = lambda s: s.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]
tmp = OUT + ".tmp"; os.makedirs(tmp, exist_ok=True)
fas = []
for samp, name, w in W:
    seq = "".join(S[n] if o == ">" else rc(S[n]) for o, n in re.findall(r"([<>])([^<>]+)", w))
    if len(seq) < 100000:
        print(f"{name}: {len(seq)} bp, left out (< 100 kb)", file=sys.stderr); continue
    p = f"{tmp}/{name.replace('#', '_')}.fa"; open(p, "w").write(f">{name}\n{seq}\n"); fas.append((samp, name, p))
    print(f"{name}: {len(seq)} bp", file=sys.stderr)
q = open(PHI).read().split("\n", 1)[1].replace("\n", "")
NW = len(q) // WIN + 1
mis = {}; ref = {}                                  # per walk: per window [aligned, diff]; mm10 position per window
for samp, name, p in fas:
    paf = subprocess.run([MM2, "-cx", "asm5", "--cs", "-t", T, p, PHI], capture_output=True, text=True, check=True).stdout
    A = [[0, 0] for _ in range(NW)]
    for l in paf.splitlines():
        f = l.split("\t")
        if f[11] == "0":
            continue                                # only MAPQ > 0
        qs, strand, ts = int(f[2]), f[4], int(f[7])
        cs = next(x[5:] for x in f[12:] if x.startswith("cs:Z:"))
        qp, tp = (qs, ts)
        for op, v in re.findall(r"([:*+\-])([0-9]+|[a-z]+)", cs):
            if op == ":":
                for i in range(int(v)):
                    A[(qp + i) // WIN][0] += 1
                    if samp == "mm10" and (qp + i) % WIN == WIN // 2:
                        ref[(qp + i) // WIN] = OFF + tp + i if strand == "+" else None
                qp += int(v); tp += int(v)
            elif op == "*":
                A[qp // WIN][0] += 1; A[qp // WIN][1] += 1; qp += 1; tp += 1
            elif op == "+":                         # insertion in the query
                A[qp // WIN][1] += len(v); qp += len(v)
            else:                                   # deletion from the query
                A[qp // WIN][1] += len(v); tp += len(v)
    mis[name] = A
    print(f"{name}: query bases aligned {sum(a for a, _ in A)}, differences {sum(d for _, d in A)}", file=sys.stderr)
# label each window
lab, bb, n = [], 0, collections.Counter()
for k in range(NW):
    c = [(mis[nm][k][1], nm) for _, nm, _ in fas if mis[nm][k][0] >= WIN // 2]
    if not c:
        lab.append("U"); n["U unaligned"] += 1; continue
    best = min(d for d, _ in c); top = {PAR[nm.split("#")[0]] for d, nm in c if d == best}
    lab.append(top.pop() if len(top) == 1 else "U"); n[lab[-1]] += 1
win_of = [min((d, nm) for d, nm in [(mis[nm][k][1], nm) for _, nm, _ in fas if mis[nm][k][0] >= WIN // 2])[1] if lab[k] == "B" else None for k in range(NW)]
prevB = None
for k in range(NW):
    if win_of[k]:
        s = win_of[k].split("#")[0]
        bb += prevB is not None and s != prevB; prevB = s
# segments on mm10: windows sorted by mm10 position
P = [(ref[k], lab[k]) for k in range(NW) if ref.get(k) is not None and lab[k] != "U"]
back = sum(1 for x, y in zip(P, P[1:]) if y[0] <= x[0])
seg = []
for p, v in sorted(P):
    if seg and seg[-1][2] == v:
        seg[-1][1] = p
    else:
        seg.append([p, p, v])
print(f"windows placed on mm10 {len(P)}, placed before the window preceding them {back}", file=sys.stderr)
if any(b[0] <= a[1] for a, b in zip(seg, seg[1:])):
    sys.exit("FATAL: overlapping segments")
with open(OUT, "w") as o:
    o.write("method\tchr\tstart\tend\tcall\n")
    o.writelines(f"phi\t{CHR}\t{a}\t{b}\t{c}\n" for a, b, c in seg)
sw = sum(1 for x, y in zip(seg, seg[1:]) if x[2] != y[2])
print(f"windows {NW}: " + ", ".join(f"{k} {v}" for k, v in sorted(n.items())) + f"; segments {len(seg)}, B/D changes {sw}, mm10/mhaESC changes inside B {bb}", file=sys.stderr)
al = NW - n["U unaligned"]   # U windows where B and D have the same sequence are expected; unaligned ones are not
if n["B"] + n["D"] < 0.1 * al or n["U unaligned"] > 0.5 * NW:
    sys.exit(f"FATAL: {n['B'] + n['D']} of {al} aligned windows called, {n['U unaligned']} of {NW} unaligned")
