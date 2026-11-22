"""One row per gene, one column per genotype source: expression by genotype at each source's peak.

Usage: fig_sources.py <expr.txt> <truth.geno> <traits.json> <best_dir> <seg_root> <strains.txt> <out.png> <probe:strain>...
"""
import glob, json, os, statistics as st, sys
from collections import defaultdict
import matplotlib
import builtins as _b, gzip as _gz
open = lambda p, m="r", **k: _gz.open(p, m if "b" in m else m.replace("r", "rt").replace("w", "wt"), **k) if str(p).endswith(".gz") else _b.open(p, m, **k)   # .gz read and written transparently
matplotlib.use("Agg")
import matplotlib.pyplot as plt

EXPR, GENO, TRAITS, BD, SEG, STR, OUT = sys.argv[1:8]
CASES = [x.split(":") for x in sys.argv[8:]]
B, D, U, X, INK, MUTE, BG = "#2166ac", "#b2182b", "#b9b8b1", "#e08214", "#2b2b2a", "#6b6a64", "#fcfcfb"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": "#c9c8c1", "xtick.color": MUTE, "ytick.color": MUTE,
                     "figure.facecolor": BG, "axes.facecolor": BG})
SRC = [("GeneNetwork", "gn74", None), ("k-mer MC", "mcdef", ("calls/kmer_mhaesc", "mcdef", "hmm_scaled_neff20_bl")),
       ("k-mer PGGB", "pggbcut", ("calls/kmer_mhaesc", "pggbcut", "hmm_scaled_neff20_bl")),
       ("node coverage", "nodecov", ("calls/nodecov_v1", "nodecov", "e0.0375_r1e-5_mb200000")),
       ("MC patched\nby PGGB", "mcpatch", ("calls/kmer_mhaesc_patched", "patched", "mcdef_patched")),
       ("PGGB patched\nby MC", "pggbpatch", ("calls/kmer_mhaesc_patched", "patched", "pggbcut_patched"))]

T = {t["Name"]: t for t in json.load(open(TRAITS))}
base = [l.strip() for l in open(STR)]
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
probes = {c[0] for c in CASES}
for l in open(EXPR):
    if l.startswith("ProbeSet"):
        eh = l.rstrip("\n").split("\t")
    elif eh and l.split("\t", 1)[0] in probes:
        E[l.split("\t", 1)[0]] = dict(zip(eh, l.rstrip("\n").split("\t")))
best = {k: {l.split("\t")[0]: (float(l.split("\t")[1]), l.split("\t")[2]) for l in open(f"{BD}/spl_{k}.tsv")} for _, k, _ in SRC}
segs = {}


def seg_call(spec, strain, chrom, pos):
    d, src, meth = spec
    key = (d, src, meth, strain)
    if key not in segs:
        f = [x for x in glob.glob(f"{SEG}/{d}/{src}.{strain}*.seg.tsv")
             if os.path.basename(x).split(".")[1].split("_")[0] == strain and "Cep290" not in x]
        if len(f) > 1:
            sys.exit(f"FATAL: {len(f)} segment files for {strain} in {d}")
        L = defaultdict(list)
        segs[key] = L
        if not f:          # strain not sequenced
            return "NS"
        for l in open(f[0]):
            m, c, a, b, v = l.rstrip("\n").split("\t")
            if m == meth:
                L[c].append((int(a), int(b), v))
    for a, b, v in segs[key].get(chrom, []):
        if a <= pos <= b:
            return v
    return "U"


fig, axs = plt.subplots(len(CASES), len(SRC), figsize=(16, 9), dpi=150, sharey="row")
for r, (p, hi) in enumerate(CASES):
    t = T[p]
    for c, (lab, key, spec) in enumerate(SRC):
        ax = axs[r][c]
        if p not in best[key]:
            ax.text(0.5, 0.5, "not testable", ha="center", transform=ax.transAxes, color=MUTE)
            ax.set_xticks([])
            continue
        v, m = best[key][p]
        pos = int(round(float(G[m]["Mb"]) * 1e6))
        for i, s in enumerate(base + ([hi] if hi not in base else [])):   # the -logP strains, plus this row's case
            x = E[p].get(s)
            if x in ("", "x", None):
                continue
            g = G[m].get(s) if spec is None else seg_call(spec, s, "chr" + str(t["Chr"]), pos)
            if g == "NS":          # no sample in this source: not drawn, said in the panel
                if s == hi:
                    ax.text(0.97, 0.97, f"{hi}:\nnot sequenced", transform=ax.transAxes, ha="right", va="top",
                            fontsize=9, color=X, fontweight="bold")
                continue
            g = g if g in ("B", "D") else "U"
            k = {"B": 0, "D": 1, "U": 2}[g]
            jit = ((i * 7919) % 11 - 5) / 5 * 0.16
            if s == hi:
                ax.scatter([k], [float(x)], s=70, marker="D", color=X, edgecolor=INK, linewidth=1.1, zorder=5)
                ax.annotate(s, (k, float(x)), xytext=(9, -3), textcoords="offset points", fontsize=8, color=INK)
            else:
                ax.scatter([k + jit], [float(x)], s=12, color={"B": B, "D": D, "U": U}[g], alpha=0.6, linewidth=0, zorder=2)
        ax.set_xticks([0, 1, 2], ["B", "D", "?"])
        ax.set_xlim(-0.5, 2.6)
        ax.set_title((f"{lab}\n" if r == 0 else "") + f"-logP {v:.2f}", fontsize=10, color=INK, loc="center")
        if c == 0:
            ax.set_ylabel(f"{t['Symbol']}, chr{t['Chr']}\n({hi})", color=INK, fontsize=10.5)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
fig.suptitle("Each genotype source at the same genes, 74 sequenced strains (? = genotype missing)", x=0.5, ha="center", fontsize=11, color=INK)
fig.tight_layout(rect=(0, 0, 1, 0.93))
fig.savefig(OUT)
print(f"wrote {OUT}")
