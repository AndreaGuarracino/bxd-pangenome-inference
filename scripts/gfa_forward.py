"""Make every walk of a GFA run forward, as PHI requires.

Nodes are oriented so the reference walk is all forward (sequence reverse-complemented where it ran backwards); each other walk
is reversed when most of its oriented nodes run backwards, and its new nodes take its direction. Pieces still backwards
(inversions against the reference) are cut out: the walk splits into forward pieces. Nodes and links no walk uses are dropped.
Checks: every kept walk forward; every consecutive node pair of a walk has its link; reference walk unsplit.
Usage: gfa_forward.py <in.gfa> <ref_sample> <out.gfa>
"""
import re, sys
from collections import Counter

IN, REF, OUT = sys.argv[1:4]
S, L, W = {}, [], []
for l in open(IN):
    f = l.rstrip("\n").split("\t")
    if f[0] == "S":
        S[f[1]] = f[2]
    elif f[0] == "L":
        L.append((f[1], f[2], f[3], f[4]))
    elif f[0] == "W":
        W.append([f[1], f[2], f[3], int(f[4]), int(f[5]), [(o == "<", n) for o, n in re.findall(r"([<>])([^<>]+)", f[6])]])
W.sort(key=lambda w: w[0] != REF)                          # reference first
flip, n = {}, Counter()
rev = lambda v: [(not o, x) for o, x in reversed(v)]
for w in W:
    known = [(o != flip[x]) for o, x in w[5] if x in flip]  # True: runs backwards against the orientation so far
    if w[0] != REF and known and 2 * sum(known) > len(known):
        w[5] = rev(w[5]); n["walks reversed"] += 1
    for o, x in w[5]:
        flip.setdefault(x, o)
n["nodes flipped"] = sum(flip.values())
rc = lambda s: s.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]
# split walks into forward pieces
P = []
for samp, hap, seq, a, b, v in W:
    v = [(o != flip[x], x) for o, x in v]
    pieces, cur = [], []
    for o, x in v:
        if o:
            n["backward vertices"] += 1; n["backward bp"] += len(S[x])
            if cur:
                pieces.append(cur); cur = []
        else:
            cur.append(x)
    if cur:
        pieces.append(cur)
    if samp == REF and len(pieces) != 1:
        sys.exit(f"FATAL: reference walk split into {len(pieces)} pieces")
    off = a
    for k, p in enumerate(pieces):
        ln = sum(len(S[x]) for x in p)
        P.append((samp, hap, seq if len(pieces) == 1 else f"{seq}_{k}", off, off + ln, p)); off += ln
    n["pieces"] += len(pieces)
used = {x for *_, p in P for x in p}
need = {(p[i], p[i + 1]) for *_, p in P for i in range(len(p) - 1)}
have = set()
for a, oa, b, ob in L:
    fa, fb = (oa == "-") != flip.get(a, False), (ob == "-") != flip.get(b, False)
    if not fa and not fb:
        have.add((a, b))
    elif fa and fb:
        have.add((b, a))
miss = need - have
if miss:
    sys.exit(f"FATAL: {len(miss)} consecutive walk steps without a link, e.g. {sorted(miss)[:3]}")
with open(OUT, "w") as o:
    o.write("H\tVN:Z:1.1\n")
    for x in S:
        if x in used:
            o.write(f"S\t{x}\t{rc(S[x]) if flip[x] else S[x]}\n")
    for a, b in sorted(need):
        o.write(f"L\t{a}\t+\t{b}\t+\t0M\n")
    for samp, hap, seq, a, b, p in P:
        o.write(f"W\t{samp}\t{hap}\t{seq}\t{a}\t{b}\t" + "".join(">" + x for x in p) + "\n")
print(f"walks {len(W)} -> pieces {n['pieces']}; walks reversed {n['walks reversed']}; nodes flipped {n['nodes flipped']} of {len(flip)}; "
      f"backward vertices cut {n['backward vertices']} ({n['backward bp']} bp); nodes kept {len(used)} of {len(S)}; links {len(need)} of {len(L)}", file=sys.stderr)
