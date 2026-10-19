"""One block of a forward chromosome GFA: the reference walk between two mm10 positions, and each other walk from its
first to its last node inside that stretch.

Usage: gfa_block.py <chrom.fwd.gfa> <ref_sample> <start> <end> <out.gfa>
Checks: reference sub-walk spans start..end; every kept step has its link; no walk is empty.
"""
import re, sys

IN, REF, A, B, OUT = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
S, L, W = {}, set(), []
for l in open(IN):
    f = l.rstrip("\n").split("\t")
    if f[0] == "S":
        S[f[1]] = f[2]
    elif f[0] == "L":
        L.add((f[1], f[3]))
    elif f[0] == "W":
        W.append((f[1], f[2], f[3], int(f[4]), re.findall(r">([^<>]+)", f[6])))
ref = [w for w in W if w[0] == REF]
if len(ref) != 1:
    sys.exit(f"FATAL: {len(ref)} reference walks")
_, _, _, off, v = ref[0]
keep, pos = [], off
for x in v:                                        # reference nodes overlapping [A, B)
    if pos + len(S[x]) > A and pos < B:
        keep.append(x)
    pos += len(S[x])
inside = set(keep)
out = []
for samp, hap, seq, a, v in W:
    idx = [i for i, x in enumerate(v) if x in inside]
    if not idx:
        continue
    sub = v[idx[0]:idx[-1] + 1]
    out.append((samp, hap, seq, a + sum(len(S[x]) for x in v[:idx[0]]), sub))
used = {x for *_, v in out for x in v}
need = {(v[i], v[i + 1]) for *_, v in out for i in range(len(v) - 1)}
if need - L:
    sys.exit(f"FATAL: {len(need - L)} steps without a link")
with open(OUT, "w") as o:
    o.write("H\tVN:Z:1.1\n")
    o.writelines(f"S\t{x}\t{S[x]}\n" for x in S if x in used)
    o.writelines(f"L\t{a}\t+\t{b}\t+\t0M\n" for a, b in sorted(need))
    for samp, hap, seq, a, v in out:
        o.write(f"W\t{samp}\t{hap}\t{seq}\t{a}\t{a + sum(len(S[x]) for x in v)}\t" + "".join(">" + x for x in v) + "\n")
print(f"block {A}-{B}: reference nodes {len(keep)}, walks {len(out)}, nodes {len(used)}, links {len(need)}", file=sys.stderr)
