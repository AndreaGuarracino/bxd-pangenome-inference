"""Project GeneNetwork SNPs from mm10 to another sample's frame through the graph.

A SNP lifts when the mm10 node holding it is walked exactly once by the target
sample; its position inside the node carries over, flipped on reverse. SNPs
landing on a different chromosome are dropped and counted.

Writes two truth files with identical SNP sets: one in the target frame, one
in mm10, so arms on either reference are scored on the same SNPs. Checks each
lift on sequence: the mm10 20+20 bp flanks must sit at the lifted position.
Usage: lift_truth.py <graph.gfa[.gz]> <truth.txt> <target_sample> <out_target> <out_mm10> <mm10.fa> <target.fa>
"""
import gzip, re, subprocess, sys
from collections import Counter
from collections import defaultdict
import numpy as np
import builtins as _b, gzip as _gz
open = lambda p, m="r", **k: _gz.open(p, m if "b" in m else m.replace("r", "rt").replace("w", "wt"), **k) if str(p).endswith(".gz") else _b.open(p, m, **k)   # .gz read and written transparently

GFA, TRUTH, TGT, OUT_T, OUT_M, FA_M, FA_T = sys.argv[1:8]
op = gzip.open if GFA.endswith(".gz") else open


def norm(c):
    """chr1, Chr01, 1 -> 1"""
    return re.sub(r"^[Cc]hr0*", "", c)


head, hdr, rows = [], None, []
for line in open(TRUTH):
    if line.startswith(("#", "@")):
        head.append(line); continue
    f = line.rstrip("\n").split("\t")
    if hdr is None:
        hdr = f; continue
    rows.append(f)
snps = defaultdict(list)
for i, f in enumerate(rows):
    snps[f[0]].append((int(round(float(f[3]) * 1e6)) - 1, i))   # 0-based
for c in snps:
    snps[c].sort()
print(f"truth SNPs {len(rows)}", file=sys.stderr)

# pass 1: node lengths
maxid, lens = 0, {}
with op(GFA, "rt") as fh:
    for line in fh:
        if line[0] == "S":
            f = line.split("\t", 3)
            lens[int(f[1])] = len(f[2].rstrip("\n"))   # no tags: newline stays in f[2]
L = np.zeros(max(lens) + 1, dtype=np.int32)
for k, v in lens.items():
    L[k] = v
del lens
print(f"nodes {len(L) - 1}", file=sys.stderr)


def steps(walk):
    for m in re.finditer(r"([<>])(\d+)", walk):
        yield int(m.group(2)), m.group(1)


# pass 2: SNP -> (node, offset from node start in walk direction, orientation)
hit = {}
tvisits, tpos = defaultdict(int), {}
with op(GFA, "rt") as fh:
    for line in fh:
        if line[0] != "W":
            continue
        f = line.rstrip("\n").split("\t")
        samp, contig, start = f[1], f[3], int(f[4])
        if samp == "mm10":
            pts = snps.get(norm(contig), [])
            if not pts:
                continue
            ps = [p for p, _ in pts]
            k = int(np.searchsorted(ps, start))
            pos = start
            for n, o in steps(f[6]):
                l = int(L[n])
                while k < len(ps) and ps[k] < pos + l:
                    if ps[k] >= pos:
                        hit[pts[k][1]] = (n, ps[k] - pos, o)
                    k += 1
                pos += l
                if k >= len(ps):
                    break
print(f"SNPs on an mm10 walk {len(hit)}", file=sys.stderr)
want = {v[0] for v in hit.values()}

# pass 3: target sample positions of those nodes
with op(GFA, "rt") as fh:
    for line in fh:
        if line[0] != "W":
            continue
        f = line.rstrip("\n").split("\t")
        if f[1] != TGT:
            continue
        pos = int(f[4])
        for n, o in steps(f[6]):
            if n in want:
                tvisits[n] += 1
                tpos[n] = (f[3], pos, o)
            pos += int(L[n])
        # node lengths must add up to the walk
        if pos != int(f[5]):
            sys.exit(f"FATAL: walk {f[1]} {f[3]}:{f[4]}-{f[5]} sums to {pos}")

lifted = {}
drop = defaultdict(int)
for i, (n, off, o) in hit.items():
    if tvisits.get(n, 0) != 1:
        drop["target visits != 1"] += 1; continue
    c, p0, ot = tpos[n]
    if norm(c) != rows[i][0]:
        drop["other chromosome"] += 1; continue
    lo = int(L[n])
    # offset counted along the mm10 walk; convert to forward-strand node offset
    fo = off if o == ">" else lo - 1 - off
    lifted[i] = p0 + (fo if ot == ">" else lo - 1 - fo)
drop["not on an mm10 walk"] = len(rows) - len(hit)
print(f"lifted {len(lifted)} of {len(rows)}  dropped {dict(drop)}", file=sys.stderr)
if len(lifted) < 0.9 * len(rows):
    sys.exit(f"FATAL: only {len(lifted)} of {len(rows)} SNPs lifted to {TGT}")



def fetch(fa, regs):
    """samtools faidx sequences, one per region"""
    out = subprocess.run(["samtools", "faidx", fa] + regs, capture_output=True, text=True, check=True).stdout
    seqs = []
    for l in out.split("\n"):
        if l.startswith(">"):
            seqs.append("")
        elif seqs:
            seqs[-1] += l.strip().upper()
    if len(seqs) != len(regs):
        sys.exit(f"FATAL: {len(seqs)} sequences for {len(regs)} regions from {fa}")
    return seqs


# flank check: exact, shifted up to 200 bp, or not found
rc = lambda x: x[::-1].translate(str.maketrans("ACGTN", "TGCAN"))
tname = {norm(c): c for c, _, _ in tpos.values()}
ks = sorted(lifted)
cls = Counter()
for i in range(0, len(ks), 2000):
    b = ks[i:i + 2000]
    sm = fetch(FA_M, [f"mm10#1#chr{rows[k][0]}:{int(round(float(rows[k][3]) * 1e6)) - 20}-{int(round(float(rows[k][3]) * 1e6)) + 20}" for k in b])
    st = fetch(FA_T, [f"{TGT}#1#{tname[rows[k][0]]}:{lifted[k] + 1 - 220}-{lifted[k] + 1 + 220}" for k in b])
    for t, w in zip(sm, st):
        best = None
        for q in (w, rc(w)):
            j = q.find(t[:20])
            while j >= 0:
                if q[j + 21:j + 41] == t[21:]:
                    best = min(best if best is not None else 999, abs(j + 20 - 220))
                j = q.find(t[:20], j + 1)
        cls["exact" if best == 0 else "within 200 bp" if best is not None else "not found"] += 1
print(f"flanks at the lifted position: {dict(cls)}", file=sys.stderr)
if cls["exact"] < 0.9 * len(lifted):
    sys.exit(f"FATAL: only {cls['exact']} of {len(lifted)} lifts have their flanks in place")

for path, conv in ((OUT_T, True), (OUT_M, False)):
    with open(path, "w") as o:
        o.writelines(head)
        o.write("\t".join(hdr) + "\n")
        for i, f in enumerate(rows):
            if i not in lifted:
                continue
            g = list(f)
            if conv:
                g[3] = f"{(lifted[i] + 1) / 1e6:.6f}"   # back to 1-based
            o.write("\t".join(g) + "\n")
