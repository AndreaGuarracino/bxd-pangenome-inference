"""One strain along one region: genotype per source, and the genotype its expression suggests at each cis-eQTL gene.

Usage: fig_region.py <expr.txt> <truth.geno> <traits.json> <best_dir> <seg_root> <strain> <chrom> <start_mb> <end_mb> <min_logp> <min_diff> <out.png>
"""
import glob, json, os, statistics as st, sys
import matplotlib
import builtins as _b, gzip as _gz
open = lambda p, m="r", **k: _gz.open(p, m if "b" in m else m.replace("r", "rt").replace("w", "wt"), **k) if str(p).endswith(".gz") else _b.open(p, m, **k)   # .gz read and written transparently
matplotlib.use("Agg")
import matplotlib.pyplot as plt

EXPR, GENO, TRAITS, BD, SEG, Q, CHR, A, Z, MINP, MIND, OUT = sys.argv[1:13]
A, Z, MINP, MIND = float(A), float(Z), float(MINP), float(MIND)
B, D, U, X, INK, MUTE, BG = "#2166ac", "#b2182b", "#d9d8d2", "#e08214", "#2b2b2a", "#6b6a64", "#fcfcfb"
plt.rcParams.update({"font.size": 10, "axes.edgecolor": "#c9c8c1", "xtick.color": MUTE, "ytick.color": INK,
                     "figure.facecolor": BG, "axes.facecolor": BG})
SRC = [("k-mer MC", "calls/kmer_mhaesc", "mcdef", "hmm_scaled_neff20_bl"), ("k-mer PGGB", "calls/kmer_mhaesc", "pggbcut", "hmm_scaled_neff20_bl"),
       ("node coverage", "calls/nodecov_v1", "nodecov", "e0.0375_r1e-5_mb200000"),
       ("MC patched by PGGB", "calls/kmer_mhaesc_patched", "patched", "mcdef_patched"), ("PGGB patched by MC", "calls/kmer_mhaesc_patched", "patched", "pggbcut_patched")]

T = {t["Name"]: t for t in json.load(open(TRAITS))}
gh, G, M = None, {}, []
for l in open(GENO):
    if l[0] in "#@":
        continue
    f = l.rstrip("\n").split("\t")
    if gh is None:
        gh = f
        continue
    G[f[1]] = dict(zip(gh, f))
    if f[0] == CHR and A <= float(f[3]) <= Z:
        M.append((float(f[3]), f[gh.index(Q)]))
if not M:
    sys.exit(f"FATAL: no GeneNetwork markers for chr{CHR} {A}-{Z}")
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
best = {l.split("\t")[0]: (float(l.split("\t")[1]), l.split("\t")[2]) for l in open(f"{BD}/spl_mcdef.tsv")}

# genotype the expression suggests, at each cis gene in the region
calls = []
for p, (v, m) in best.items():
    t = T.get(p)
    if v < MINP or not t or str(t["Chr"]) != CHR or not A <= t["Mb"] <= Z or val(p, Q) is None:
        continue
    b = [val(p, s) for s in bxd if s != Q and G[m][s] == "B" and val(p, s) is not None]
    d = [val(p, s) for s in bxd if s != Q and G[m][s] == "D" and val(p, s) is not None]
    if len(b) < 5 or len(d) < 5 or abs(st.mean(b) - st.mean(d)) < MIND:
        continue
    x = val(p, Q)
    calls.append((t["Mb"], t["Symbol"], "B" if abs(x - st.mean(b)) < abs(x - st.mean(d)) else "D", G[m][Q], v))
print(f"cis genes in chr{CHR} {A}-{Z} Mb with -logP >= {MINP}: {len(calls)}; disagree with GeneNetwork: {sum(c[2] != c[3] for c in calls)}")

rows = [("GeneNetwork", None)] + [(s[0], s) for s in SRC] + [("expression\n(cis genes)", "expr")]
fig, ax = plt.subplots(figsize=(16, 6), dpi=150)
for y, (lab, spec) in enumerate(rows[::-1]):
    if spec is None:
        for mb, g in M:
            ax.plot([mb, mb], [y - 0.3, y + 0.3], color={"B": B, "D": D}.get(g, U), lw=1.2)
    elif spec == "expr":
        for mb, sym, g, gn, v in calls:
            ax.scatter([mb], [y], s=55, color={"B": B, "D": D}[g], edgecolor=INK if g != gn else BG, linewidth=1.2, zorder=3)
        # shade the longest run of genes whose expression disagrees with GeneNetwork
        # span from the first to the last gene whose expression disagrees
        dis = sorted(c for c in calls if c[2] != c[3])
        if len(dis) >= 3:
            a0, a1 = dis[0][0], dis[-1][0]
            inside = [c for c in calls if a0 <= c[0] <= a1]
            ax.axvspan(a0, a1, color={"B": B, "D": D}[dis[0][2]], alpha=0.08, zorder=0)
            ax.annotate(f"{a0:.1f}-{a1:.1f} Mb: expression disagrees in {len(dis)} of {len(inside)} genes",
                        ((a0 + a1) / 2, y), xytext=(0, -20), textcoords="offset points", ha="center", fontsize=10, color=INK)
            print(f"{a0:.2f}-{a1:.2f} Mb: disagree {len(dis)} of {len(inside)}; agree inside: " +
                  ", ".join(f"{c[1]} {c[0]:.2f}" for c in inside if c[2] == c[3]))
    else:
        _, d, src, meth = spec
        f = [x for x in glob.glob(f"{SEG}/{d}/{src}.{Q}*.seg.tsv") if os.path.basename(x).split(".")[1].split("_")[0] == Q and "Cep290" not in x]
        if len(f) != 1:
            sys.exit(f"FATAL: {len(f)} segment files for {Q} in {d}")
        ax.add_patch(plt.Rectangle((A, y - 0.3), Z - A, 0.6, color=U, zorder=1))
        for l in open(f[0]):
            m, c, a, b, v = l.rstrip("\n").split("\t")
            if m == meth and c == "chr" + CHR and int(b) / 1e6 >= A and int(a) / 1e6 <= Z:
                ax.add_patch(plt.Rectangle((max(A, int(a) / 1e6), y - 0.3), min(Z, int(b) / 1e6) - max(A, int(a) / 1e6), 0.6,
                                           color={"B": B, "D": D}[v], zorder=2))
ax.set_yticks(range(len(rows)), [r[0] for r in rows[::-1]])
ax.set_xlim(A, Z)
ax.set_ylim(-1.3, len(rows) - 0.4)
ax.set_xlabel(f"chr{CHR} (Mb, mm10)", color=INK)
for sp in ("top", "right", "left"):
    ax.spines[sp].set_visible(False)
ax.tick_params(axis="y", length=0)
ax.set_title(f"{Q}, chr{CHR} {A:.0f}-{Z:.0f} Mb: genotype per source vs genotype suggested by expression (cis -logP >= {MINP:g})\nblue B, red D, grey no call; outlined dot = expression disagrees",
             fontsize=11, color=INK, loc="center")
fig.tight_layout()
fig.savefig(OUT)
print(f"wrote {OUT}")
