#!/usr/bin/env python3
# GN markers on GRCm39 (user 2026-12-12): one row per GN marker with the GRCm39 position its own mm10 sequence gives.
# check: flank1k_exact / flank1k_best (1,001 bp mm10 flank, one exact or one clearly best hit), flank40k_exact / flank40k_best (the 17 whose 1,001 bp flank has 2-4 exact copies, retested with +-20 kb), mm10_N (marker on mm10 N, no position).
# ucsc: whether the UCSC mm10ToMm39 chain gives the same position (agree, differ, lost, untestable). base: same or differs between mm10 and GRCm39 at the marker (base_diff.tsv).
# Checks: every marker of the GN file once; our chain never differs from the flank answer; position count and classes printed.
# Usage: gn_grcm39_table.py <gn_mm10_pos.tsv> <flank_check.tsv> <m20000.tsv> <base_diff.tsv> <out.tsv>
import sys, collections
def build(pos, fc, m20, bd, out):
    rd = lambda f: {t[0]: t for t in (l.rstrip("\n").split("\t") for l in open(f)) if t[0] != "id"}
    F, M, B = rd(fc), rd(m20), set(rd(bd))
    order = [l.split("\t")[0] for l in open(pos)]
    if len(order) != len(set(order)) or set(order) != set(F): sys.exit("FATAL: GN markers and flank table differ")
    name = {"exact_unique": "exact", "best_unique": "best"}; n = collections.Counter()
    with open(out, "w") as o:
        o.write("marker\tmm10_chrom\tmm10_pos\tgrcm39_chrom\tgrcm39_pos\tcheck\tucsc\tbase\n")
        for i in order:
            f = F[i]
            if f[3] == "exact_multi": f = M[i]; cl = "flank40k_" + name[f[3]]
            elif f[3] == "none": cl = "mm10_N"
            else: cl = "flank1k_" + name[f[3]]
            if cl != "mm10_N" and f[9] == "differ": sys.exit(f"FATAL: our chain differs from the flank answer at {i}")
            p = (f[4], f[5]) if cl != "mm10_N" else (".", ".")
            b = "." if cl == "mm10_N" else "differs" if i in B else "same"
            o.write(f"{i}\t{f[1]}\t{f[2]}\t{p[0]}\t{p[1]}\t{cl}\t{f[12]}\t{b}\n"); n[cl, f[12], b] += 1
    for k, v in sorted(n.items()): print(*k, v, sep="\t")
    print("markers", sum(n.values()))
# Mode annotate (user 2026-12-12: one file for Rob): adds cM and the issue columns to the table, one row per GN marker.
#   issue: N_GAP (check mm10_N), DBA_BASE (base differs: GRCm39 has the DBA/2J base), UNCERTAIN (GN mm10 position not on a founder SNP, fixed/gn_marker_positions.tsv), else ".".
#   nearest_BD_snp_bp for UNCERTAIN; assembly bases (asm_base.tsv) for DBA_BASE. base_reads.tsv (BC-BXD parental read counts) is checked to cover exactly the DBA_BASE markers
#   with every C57BL/6J read count on the mm10 base above the GRCm39 one and every DBA/2J the reverse, but its counts are not written (user 2026-12-12: fewer columns).
# Usage: gn_grcm39_table.py annotate <table.tsv.gz> <gn_marker_positions.tsv> <GN genotype file .gz> <base_reads.tsv> <asm_base.tsv> <out.tsv>
def annotate(tab, posf, geno, br, ab, out):
    import gzip
    T = [l.rstrip("\n").split("\t") for l in gzip.open(tab, "rt")]
    P = {t[0]: t for t in (l.rstrip("\n").split("\t") for l in open(posf)) if t[0] != "marker"}
    cM = {t[1]: t[2] for t in (l.split("\t", 3) for l in gzip.open(geno, "rt") if not l.startswith(("#", "@", "Chr\t")))}
    R = collections.defaultdict(lambda: [0, 0, 0, 0])
    for t in (l.rstrip("\n").split("\t") for l in open(br)):
        if t[0] != "id": k = 0 if t[3] == "B6" else 2; R[t[0]][k] += int(t[5]); R[t[0]][k + 1] += int(t[6])
    A = [l.rstrip("\n").split("\t") for l in open(ab)]; asm = ["Keane", "mhaESC", "C57BL_6NJ", "DBA_2J_v3.pansn"]
    col = {a: dict(zip(A[0][1:], next(r for r in A if r[0] == a)[1:])) for a in asm}
    if set(R) != {t[0] for t in T[1:] if t[7] == "differs"}: sys.exit("FATAL: read counts and DBA_BASE markers differ")
    if any(not (r[0] > r[1] and r[3] > r[2]) for r in R.values()): sys.exit("FATAL: a DBA_BASE marker where the parental reads do not split B = mm10 base, D = GRCm39 base")
    n = collections.Counter()
    with open(out, "w") as o:
        o.write("marker\tchr\tcM\tmm10_pos\tgrcm39_chr\tgrcm39_pos\tcheck\tucsc\tissue\tnearest_BD_snp_bp\tKeane\tmhaESC\tC57BL_6NJ\tDBA_2J_v3\n")
        for t in T[1:]:
            m = t[0]; iss = "N_GAP" if t[5] == "mm10_N" else "DBA_BASE" if t[7] == "differs" else "UNCERTAIN" if P[m][6] == "uncertain" else "."
            d = P[m][5].lstrip("-") if iss == "UNCERTAIN" else "."
            ex = [col[a][m] for a in asm] if iss == "DBA_BASE" else ["."] * 4
            o.write("\t".join([m, t[1], cM[m], t[2], t[3], t[4], t[5], t[6], iss, d] + ex) + "\n"); n[iss] += 1
    print(dict(n), sum(n.values()))
    if sum(n.values()) != len(cM) or n["N_GAP"] != 2 or n["DBA_BASE"] != 21: sys.exit("FATAL: counts")
if __name__ == "__main__":
    annotate(*sys.argv[2:8]) if sys.argv[1] == "annotate" else build(*sys.argv[1:6])
