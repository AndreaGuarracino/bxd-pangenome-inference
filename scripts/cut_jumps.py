"""Cut founder paths where they jump >1 Mb along mm10, rebuild edges from paths.

A founder whose pericentromeric start aligns to a distal mm10 duplicate walks
there, then jumps back to the chromosome start. That one walk closes a loop
over the whole interval, and vg haplotypes makes it a single subchain.

Each jump is removed with the unanchored steps inside it; the path splits in
two, both kept, with PanSN ranges recomputed. Edges are rewritten from path
adjacencies, so the loop-closing links disappear and nothing else changes.

Usage: cut_jumps.py <in.gfa> <out.gfa> [min_jump_bp]
"""
import sys
import builtins as _b, gzip as _gz
open = lambda p, m="r", **k: _gz.open(p, m if "b" in m else m.replace("r", "rt").replace("w", "wt"), **k) if str(p).endswith(".gz") else _b.open(p, m, **k)   # .gz read and written transparently

GIN, GOUT = sys.argv[1:3]
MINJ = int(sys.argv[3]) if len(sys.argv) > 3 else 1_000_000
FLIP = {"+": "-", "-": "+"}

header, S, paths = [], {}, {}
for line in open(GIN):
    t = line[0]
    if t == "H":
        header.append(line)
    elif t == "S":
        f = line.rstrip("\n").split("\t")
        S[int(f[1])] = line
    elif t == "P":
        f = line.rstrip("\n").split("\t")
        paths[f[1]] = [(int(x[:-1]), x[-1]) for x in f[2].split(",")]
L = {n: len(l.split("\t", 3)[2].rstrip("\n")) for n, l in S.items()}   # no tags: newline stays

# anchors: nodes the main mm10 path visits exactly once
# node lengths must add up to each PanSN range
for n, st in paths.items():
    if ":" in n:
        a, b = map(int, n.rsplit(":", 1)[1].split("-"))
        if sum(L[x] for x, _ in st) != b - a:
            sys.exit(f"FATAL: {n} node lengths sum to {sum(L[x] for x, _ in st)}, range is {b - a}")
mm = sorted((n for n in paths if n.startswith("mm10")), key=lambda n: -len(paths[n]))
visits = {}
for n in mm:
    for x, _ in paths[n]:
        visits[x] = visits.get(x, 0) + 1
pos, p = {}, int(mm[0].split(":")[1].split("-")[0]) if ":" in mm[0] else 0
for n, _ in paths[mm[0]]:
    if visits[n] == 1:
        pos[n] = p
    p += L[n]
print(f"main {mm[0]}  other mm10 paths {len(mm) - 1}  unique anchors {len(pos)}", file=sys.stderr)


def rename(name, a, b):
    """PanSN range for the step slice starting a bp in, b bp long"""
    base, rng = name.rsplit(":", 1)
    s0 = int(rng.split("-")[0])
    return f"{base}:{s0 + a}-{s0 + a + b}"


out_paths = {}
cuts = 0
for name, st in paths.items():
    if name.startswith("mm10"):
        out_paths[name] = st
        continue
    anch = [i for i, (n, _) in enumerate(st) if n in pos]
    breaks = [(anch[k], anch[k+1]) for k in range(len(anch) - 1)
              if abs(pos[st[anch[k+1]][0]] - pos[st[anch[k]][0]]) > MINJ]
    if not breaks:
        out_paths[name] = st
        continue
    offs = [0]
    for n, _ in st:
        offs.append(offs[-1] + L[n])
    lo = 0
    for a, b in breaks:
        cuts += 1
        print(f"cut {name}: mm10 {pos[st[a][0]]} -> {pos[st[b][0]]}, drop {b - a - 1} steps "
              f"({offs[b] - offs[a+1]} bp)", file=sys.stderr)
        out_paths[rename(name, offs[lo], offs[a+1] - offs[lo])] = st[lo:a+1]
        lo = b
    out_paths[rename(name, offs[lo], offs[-1] - offs[lo])] = st[lo:]

edges, used = set(), set()
for st in out_paths.values():
    used.update(n for n, _ in st)
    for (a, oa), (b, ob) in zip(st, st[1:]):
        e = (a, oa, b, ob)
        r = (b, FLIP[ob], a, FLIP[oa])
        if r not in edges:
            edges.add(e)

with open(GOUT, "w") as o:
    o.writelines(header)
    for n in sorted(used):
        o.write(S[n])
    for a, oa, b, ob in sorted(edges):
        o.write(f"L\t{a}\t{oa}\t{b}\t{ob}\t0M\n")
    for name, st in out_paths.items():
        o.write(f"P\t{name}\t{','.join(f'{n}{x}' for n, x in st)}\t*\n")
if len(out_paths) < len(paths) or any(not st for st in out_paths.values()) or len(used) > len(S):
    sys.exit("FATAL: cut produced an empty path or lost paths")
print(f"cuts {cuts}  paths {len(paths)} -> {len(out_paths)}  nodes {len(S)} -> {len(used)}  "
      f"edges -> {len(edges)}", file=sys.stderr)
