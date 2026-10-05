"""The BXD65b result: spleen sample identity, and BXD65b reads at the Rb1 insertion.

Usage: fig_bxd65b.py <expr.txt> <truth.geno> <best.tsv> <traits.json> <out_dir>
"""
import json, os, statistics as st, sys
import matplotlib
import builtins as _b, gzip as _gz
open = lambda p, m="r", **k: _gz.open(p, m if "b" in m else m.replace("r", "rt").replace("w", "wt"), **k) if str(p).endswith(".gz") else _b.open(p, m, **k)   # .gz read and written transparently
matplotlib.use("Agg")
import matplotlib.pyplot as plt

EXPR, GENO, BEST, TRAITS, OUT = sys.argv[1:6]
os.makedirs(OUT, exist_ok=True)
B, D, X, GREY, INK, MUTE, BG = "#2166ac", "#b2182b", "#e08214", "#b9b8b1", "#2b2b2a", "#6b6a64", "#fcfcfb"
plt.rcParams.update({"font.size": 10, "axes.edgecolor": "#c9c8c1", "axes.labelcolor": INK,
                     "xtick.color": MUTE, "ytick.color": MUTE, "figure.facecolor": BG, "axes.facecolor": BG})

T = {t["Name"]: t for t in json.load(open(TRAITS))}
best = {l.split("\t")[0]: (float(l.split("\t")[1]), l.split("\t")[2]) for l in open(BEST)}
gh, G = None, {}
for l in open(GENO):
    if l[0] in "#@":
        continue
    f = l.rstrip("\n").split("\t")
    if gh is None:
        gh = f
    else:
        G[f[1]] = dict(zip(gh, f))
eh, E = None, {}
for l in open(EXPR):
    if l.startswith("ProbeSet"):
        eh = l.rstrip("\n").split("\t")
    elif eh:
        f = l.rstrip("\n").split("\t")
        if len(f) == len(eh):
            E[f[0]] = dict(zip(eh, f))
bxd = [s for s in eh[14:] if s.startswith("BXD") and s in gh]
val = lambda p, s: float(E[p][s]) if E[p].get(s) not in ("", "x", None) else None

# figure 2: agreement of every spleen sample with its own genotype, plus the reads
strong = {p: m for p, (v, m) in best.items() if v >= 15}
def agree(q):
    ok = n = 0
    for p, m in strong.items():
        x = val(p, q)
        if x is None:
            continue
        b = [val(p, s) for s in bxd if s != q and G[m][s] == "B" and val(p, s) is not None]
        d = [val(p, s) for s in bxd if s != q and G[m][s] == "D" and val(p, s) is not None]
        if len(b) < 5 or len(d) < 5 or abs(st.mean(b) - st.mean(d)) < 1 or G[m][q] not in ("B", "D"):
            continue
        n += 1
        ok += ("B" if abs(x - st.mean(b)) < abs(x - st.mean(d)) else "D") == G[m][q]
    return ok / n, n
samples = [s for s in bxd if any(G[m].get(s) in ("B", "D") for m in list(strong.values())[:1])]
A = sorted((agree(s)[0], s) for s in samples)
if len(A) < 70:
    sys.exit(f"FATAL: only {len(A)} samples scored")
fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 4.4), dpi=200, gridspec_kw={"width_ratios": [1.15, 1]})
ys = [i for i in range(len(A))]
a1.scatter([a for a, s in A if s not in ("BXD65b", "BXD93")], [i for i, (a, s) in enumerate(A) if s not in ("BXD65b", "BXD93")], s=14, color=GREY, zorder=2)
i65 = [i for i, (a, s) in enumerate(A) if s == "BXD65b"][0]
a1.scatter([A[i65][0]], [i65], s=70, marker="D", color=X, edgecolor=INK, zorder=3)
a1.annotate(f"BXD65b {A[i65][0]:.2f}\n(male 0.52, female 0.53)", (A[i65][0], i65), xytext=(10, 40), textcoords="offset points", fontsize=9, color=INK,
            arrowprops=dict(arrowstyle="-", color=MUTE, lw=0.8))
a1.axvline(0.5, color=MUTE, lw=1, ls="--", zorder=1)
a1.text(0.505, len(A) - 3, "random", fontsize=8, color=MUTE)
a1.set_xlim(0.45, 1.01)
a1.set_yticks([])
a1.set_xlabel("expression agrees with own genotype (fraction of strong cis-eQTL genes)")
others = [a for a, s in A if s not in ("BXD65b", "BXD93")]
i93 = [i for i, (a, s) in enumerate(A) if s == "BXD93"][0]
a1.scatter([A[i93][0]], [i93], s=70, marker="^", color="#5e3c99", edgecolor=INK, zorder=3)
a1.annotate(f"BXD93 {A[i93][0]:.2f}\n(not sequenced)", (A[i93][0], i93), xytext=(0, 70), textcoords="offset points", fontsize=9, color=INK, ha="center",
            arrowprops=dict(arrowstyle="-", color=MUTE, lw=0.8))
a1.set_title(f"A. {len(A)} spleen samples (others {min(others):.2f}-{max(others):.2f})", fontsize=10.5, color=INK, loc="center")
for a, s in A[3:4]:
    a1.annotate(s, (a, [j for j, x in enumerate(A) if x[1] == s][0]), xytext=(-4, 9), textcoords="offset points", fontsize=8, color=MUTE, ha="right" if s == "BXD36" else "left")
# reads at the LTR insertion between Rcbtb2 and Rb1 (chr14), from readcount.sh, unique 31-mers only
reads = [("BXD20\n(B)", 38, 19, 0), ("BXD56\n(B)", 33, 13, 0), ("BXD40\n(D)", 0, 0, 22), ("BXD67\n(D)", 0, 0, 33),
         ("BXD65", 35, 10, 0), ("BXD65a", 19, 24, 0), ("BXD65b", 28, 24, 0)]
xs = range(len(reads))
a2.bar([x - 0.2 for x in xs], [r[1] + r[2] for r in reads], width=0.38, color=B, label="B allele (insertion)", zorder=2)
a2.bar([x + 0.2 for x in xs], [r[3] for r in reads], width=0.38, color=D, label="D allele (no insertion)", zorder=2)
a2.set_xticks(list(xs), [r[0] for r in reads], fontsize=8.5)
a2.get_xticklabels()[-1].set_color(X); a2.get_xticklabels()[-1].set_fontweight("bold")
a2.set_ylabel("reads")
a2.legend(frameon=False, fontsize=8.5, loc="upper center", bbox_to_anchor=(0.5, -0.16), ncol=2)
a2.set_title("B. BXD65b DNA near Rb1: B allele", fontsize=10.5, color=INK, loc="center")
for ax in (a1, a2):
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
fig.suptitle("The BXD65b spleen samples are not BXD65b; BXD93 is suspect", x=0.5, ha="center", fontsize=11.5, color=INK)
fig.tight_layout(rect=(0, 0.02, 1, 0.93))
fig.savefig(f"{OUT}/bxd65b_result.png")
print(f"wrote {OUT}/bxd65b_result.png; samples scored {len(A)}; lowest: " + ", ".join(f"{s} {a:.3f}" for a, s in A[:6]))
