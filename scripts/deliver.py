"""Deliverables for one arm and method: .geno, per-strain table, figure.

Usage: deliver.py <source> <method> <seg_dir> <concordance.tsv from score_seg> <out_dir> <prefix>
"""
import glob, os, re, sys
from collections import defaultdict
import matplotlib
import builtins as _b, gzip as _gz
open = lambda p, m="r", **k: _gz.open(p, m if "b" in m else m.replace("r", "rt").replace("w", "wt"), **k) if str(p).endswith(".gz") else _b.open(p, m, **k)   # .gz read and written transparently
matplotlib.use("Agg")
import matplotlib.pyplot as plt

SRC, M, SEG, PER, OUT, PRE = sys.argv[1:7]
GENOME = 2_633_776_672          # mm10 chr1-19 + X
os.makedirs(OUT, exist_ok=True)


def name(d):
    """GeneNetwork column name, congenic kept whole"""
    return d if "Cep290" in d else d.split("_")[0]


def ckey(c):
    t = c[3:]
    return (0, int(t)) if t.isdigit() else (1, t)


seg = defaultdict(lambda: defaultdict(list))
for f in sorted(glob.glob(f"{SEG}/{SRC}.*.seg.tsv")):
    s = os.path.basename(f).split(".")[1]
    for line in open(f):
        m, c, a, b, v = line.rstrip("\n").split("\t")
        if m == M and c[3:] in {str(i) for i in range(1, 20)} | {"X"}:
            seg[s][c].append((int(a), int(b), v))
strains = sorted(seg, key=lambda s: (int(re.match(r"BXD(\d+)", s).group(1)), s))
nseg = len(glob.glob(f"{SEG}/{SRC}.*.seg.tsv"))
if not strains or len(strains) != nseg:
    sys.exit(f"FATAL: {len(strains)} strains with {M} segments, {nseg} {SRC} files in {SEG}")
print(f"{SRC} {M}: {len(strains)} strains", file=sys.stderr)

# 1. geno: cut every chromosome at every segment edge, merge equal rows
rows = 0
with open(f"{OUT}/{PRE}.geno", "w") as o:
    o.write(f"@name:{PRE}\n@type:riset\n@mat:B\n@pat:D\n@het:H\n@unk:U\n")
    o.write("Chr\tLocus\tcM\tMb\t" + "\t".join(name(s) for s in strains) + "\n")
    for c in sorted({c for s in strains for c in seg[s]}, key=ckey):
        cuts = sorted({x for s in strains for a, b, _ in seg[s][c] for x in (a, b + 1)})
        idx = {s: sorted(seg[s][c]) for s in strains}
        ptr = dict.fromkeys(strains, 0)
        prev = None
        for lo, hi in zip(cuts, cuts[1:]):
            vec = []
            for s in strains:
                L = idx[s]
                while ptr[s] < len(L) and L[ptr[s]][1] < lo:
                    ptr[s] += 1
                k = ptr[s]
                vec.append(L[k][2] if k < len(L) and L[k][0] <= lo else "U")
            if prev and prev[2] == vec:
                prev[1] = hi - 1
                continue
            if prev and set(prev[2]) != {"U"}:
                o.write(f"{c[3:]}\t{c[3:]}_{prev[0]}_{prev[1]}\t0\t{prev[0]/1e6:.6f}\t" + "\t".join(prev[2]) + "\n"); rows += 1
            prev = [lo, hi - 1, vec]
        if prev and set(prev[2]) != {"U"}:
            o.write(f"{c[3:]}\t{c[3:]}_{prev[0]}_{prev[1]}\t0\t{prev[0]/1e6:.6f}\t" + "\t".join(prev[2]) + "\n"); rows += 1
print(f"geno rows {rows}", file=sys.stderr)
# re-read the .geno: every cell B/D/U, loci ordered per chromosome
last = {}
for line in open(f"{OUT}/{PRE}.geno"):
    f = line.rstrip("\n").split("\t")
    if line.startswith("@") or f[0] == "Chr":
        continue
    _, a, b = f[1].rsplit("_", 2)
    if len(f) != 4 + len(strains) or set(f[4:]) - set("BDU") or int(a) > int(b) or int(a) <= last.get(f[0], -1):
        sys.exit(f"FATAL: bad .geno row {f[1]}")
    last[f[0]] = int(b)
if not rows:
    sys.exit("FATAL: empty .geno")

# 2. per-strain table
sc = {}
for line in open(PER):
    f = line.rstrip("\n").split("\t")
    if f[0] == SRC and f[1] == M:
        sc[f[2]] = f
tab = []
with open(f"{OUT}/{PRE}.strains.tsv", "w") as o:
    o.write("strain\tgroup\tconcordance\tgenotyped_snps\tbreakpoints\tgenome_called\n")
    for s in strains:
        bp = sum(b - a + 1 for c in seg[s] for a, b, _ in seg[s][c])
        brk = sum(1 for c in seg[s] for x, y in zip(sorted(seg[s][c]), sorted(seg[s][c])[1:]) if x[2] != y[2])
        if s in sc:
            _, _, _, g, pairs, called, correct = sc[s][:7]
            con, snp = int(correct) / int(called), int(called) / int(pairs)
            tab.append((s, g, con, brk))
            o.write(f"{name(s)}\t{g}\t{con:.4f}\t{snp:.4f}\t{brk}\t{bp/GENOME:.4f}\n")
        else:
            o.write(f"{name(s)}\tNA\tNA\tNA\t{brk}\t{bp/GENOME:.4f}\n")
print(f"table strains scored {len(tab)} of {len(strains)}", file=sys.stderr)
if len(tab) < len(strains) - 1:
    sys.exit(f"FATAL: only {len(tab)} of {len(strains)} strains have scores in {PER}")

# 3. figure: one dot per strain
fig, ax = plt.subplots(figsize=(8, 5), dpi=200)
ink, mute = "#2b2b2a", "#6b6a64"
lo = 0.97                  # same axis for every arm
for g, col, lab, exp in (("F2", "#2a78d6", "F2-derived", 46), ("AI", "#eb6834", "advanced intercross", 92)):
    pts = [(c, b) for _, gg, c, b in tab if gg == g and c >= lo]
    ax.scatter([p[0] for p in pts], [p[1] for p in pts], s=28, color=col, edgecolor="#fcfcfb",
               linewidth=1, label=f"{lab} (n={len(pts)})", zorder=3)
    ax.axhline(exp, color=col, lw=1, ls="--", zorder=1)
off = [f"{name(s)} {c:.4f}" for s, _, c, _ in tab if c < lo]
top = sorted((t for t in tab if t[2] >= lo), key=lambda t: -t[3])[:5]
for s, g, c, b in top:
    ax.annotate(name(s), (c, b), xytext=(-4, 3), textcoords="offset points", fontsize=7, color=mute, ha="right")
ax.set_xlim(lo, 1.0005)
if off:
    ax.text(0.99, 0.02, f"off scale (concordance < {lo}): " + ", ".join(off), transform=ax.transAxes,
            ha="right", fontsize=7.5, color=mute)
ax.set_xlabel("concordance with GeneNetwork genotypes", color=ink)
ax.set_ylabel("breakpoints per strain", color=ink)
ax.set_title("BXD founder mosaics from the pangenome, one dot per strain\n"
             "dashed lines: median breakpoints in GeneNetwork (46 F2-derived, 92 advanced intercross)",
             fontsize=9.5, color=ink, loc="left")
for sp in ("top", "right"):
    ax.spines[sp].set_visible(False)
for sp in ("left", "bottom"):
    ax.spines[sp].set_color("#c9c8c1")
ax.tick_params(colors=mute, labelsize=8)
ax.grid(color="#ecebe6", lw=0.6, zorder=0)
ax.legend(frameon=False, fontsize=8, loc="upper left")
fig.patch.set_facecolor("#fcfcfb"); ax.set_facecolor("#fcfcfb")
fig.tight_layout()
fig.savefig(f"{OUT}/{PRE}.strains.png")
print(f"wrote {OUT}/{PRE}.geno, .strains.tsv, .strains.png", file=sys.stderr)
