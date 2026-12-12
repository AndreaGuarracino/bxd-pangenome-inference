# Which B and D assemblies match the BXD founders: the 152-strain k-mer test of spec.sh.
# S_n = k-mers private to assembly n (not in the other assemblies of its parent, not in the other parent's reads); S_frac(s, n) = S_n k-mers in strain s's reads
# / S_n k-mers in the parent's reads. If n's private sequence was in the BXD founder, S_frac follows the strain's share of that parent's genome.
# Sequencing depth also moves S_frac, so the tests use ratios of two sets in the same strain:
#   autosomes: slope of log(S_frac(n) / S_frac(DBA_ours)) against log(B / (1 - B)), B = strain's chr1-19 B share in our final calls (founder-like: high slope);
#   chrX: S_frac(n) / S_frac(DBA_ours) in strains with an all-B chrX over strains with an all-D chrX (founder-like: >> 1);
#   chrY: share of the Y-only k-mers (in no female) each male carries, B-chrY against D-chrY males (fixed/chry.tsv).
# Usage: spec_summary.py <spec out dir: <strain>.tsv, parents.tsv, <strain>.S.<n>.txt> <strains.list> <calls/final dir> <fixed/chry.tsv> [<spec kchr dir>]
import sys, os, csv, math, statistics as st
out, lst, calls_dir, chry = sys.argv[1:5]
S = [l.split("\t")[0] for l in open(lst)]
if len(S) != 152: sys.exit(f"FATAL: {len(S)} strains in the list")
par = {(r[0], r[1]): int(r[2]) for r in (l.rstrip("\n").split("\t") for l in open(f"{out}/parents.tsv"))}
res = {}
for s in S:
    rows = [l.rstrip("\n").split("\t") for l in open(f"{out}/{s}.tsv")]
    if len(rows) != 28: sys.exit(f"FATAL: {s}.tsv has {len(rows)} rows")
    res[s] = {(r[1], r[2]): int(r[3]) for r in rows}
def frac(s, chroms):  # B share of the bp called B or D
    b = d = 0
    for l in open(f"{calls_dir}/final.{s}.seg.tsv"):
        t = l.rstrip("\n").split("\t")
        if t[0] == "final" and t[1] in chroms: n = int(t[3]) - int(t[2]); b += n * (t[4] == "B"); d += n * (t[4] == "D")
    if b + d == 0: sys.exit(f"FATAL: {s} has no B or D call on {chroms[0]}")
    return b / (b + d)
FA = {s: frac(s, [f"chr{i}" for i in range(1, 20)]) for s in S}; FX = {s: frac(s, ["chrX"]) for s in S}
Y = {r["strain"]: (r["sex"], r["consensus_y"].split()[0] if r["consensus_y"] else ".") for r in csv.DictReader(open(chry), delimiter="\t")}
if set(S) - set(Y): sys.exit(f"FATAL: no chrY row for {sorted(set(S) - set(Y))}")
sf = lambda s, n: res[s][n, "S"] / par["DBA_2J_reads" if n.startswith("DBA") else "C57BL_6J_reads", n]
def slope(xs, ys):
    mx, my = st.mean(xs), st.mean(ys); sxx = sum((x - mx) ** 2 for x in xs); sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys)); syy = sum((y - my) ** 2 for y in ys)
    return sxy / sxx, sxy / (sxx * syy) ** 0.5
print("set\tparent_S\tS_frac_median\ttest\tvalue\tr")
ok = [s for s in S if 0 < FA[s] < 1]
for n in ("Keane", "mhaESC", "mm10", "mm39", "C57BL_6NJ"):
    b, r = slope([math.log(FA[s] / (1 - FA[s])) for s in ok], [math.log(sf(s, n) / sf(s, "DBA_ours")) for s in ok])
    print(f"{n}\t{par['C57BL_6J_reads', n]}\t{st.median(sf(s, n) for s in S):.3f}\tautosome_slope\t{b:.3f}\t{r:.3f}")
for n in ("DBA_ours", "DBA_v3"):
    b, r = slope([math.log((1 - FA[s]) / FA[s]) for s in ok], [math.log(sf(s, n) / sf(s, "Keane")) for s in ok])
    print(f"{n}\t{par['DBA_2J_reads', n]}\t{st.median(sf(s, n) for s in S):.3f}\tautosome_slope_vs_Keane\t{b:.3f}\t{r:.3f}")
xb = [s for s in S if FX[s] >= 0.98]; xd = [s for s in S if FX[s] <= 0.02]
print(f"# chrX: {len(xb)} strains all B, {len(xd)} all D", file=sys.stderr)
for n in ("mm39_X", "mm10_X", "mhaESC_X", "C57BL_6NJ_X"):
    q = lambda g: st.median(sf(s, n) / sf(s, "DBA_ours") for s in g)
    print(f"{n}\t{par['C57BL_6J_reads', n]}\t{st.median(sf(s, n) for s in S):.3f}\tchrX_allB_over_allD\t{q(xb) / q(xd):.2f}\t.")
# chrY: 85% of mhaESC_Y's private k-mers are also in the reads of a female (BXD31_TyJ), so they are not Y-only; keep the k-mers no female carries
# (per-strain lists <strain>.S.mhaESC_Y.txt), then the share of them each male carries, B-chrY males against D-chrY males
fem = [s for s in S if Y[s][0] == "female"]
if not fem: sys.exit("FATAL: no female to remove non-Y k-mers")
ks = {s: {l.split()[0] for l in open(f"{out}/{s}.S.mhaESC_Y.txt")} for s in S}
yonly = set().union(*ks.values()) - set().union(*(ks[s] for s in fem))
yb = [s for s in S if Y[s] == ("male", "B")]; yd = [s for s in S if Y[s] == ("male", "D")]
fr = {s: len(ks[s] & yonly) / len(yonly) for s in yb + yd}
print(f"# chrY: {len(yb)} males B, {len(yd)} males D, {len(fem)} female(s); mhaESC_Y k-mers seen {len(set().union(*ks.values()))}, not in a female {len(yonly)}", file=sys.stderr)
lo, hi = min(fr[s] for s in yb), max(fr[s] for s in yd)
print(f"mhaESC_Y\t{par['C57BL_6J_reads', 'mhaESC_Y']}\t{st.median(sf(s, 'mhaESC_Y') for s in S):.3f}\tchrY_Yonly_Bmales_median/Dmales_median\t{st.median(fr[s] for s in yb):.3f}/{st.median(fr[s] for s in yd):.3f}\tB_min {lo:.3f} D_max {hi:.3f}")
if lo <= hi: print(f"FLAG: B- and D-chrY males overlap on Y-only k-mers: {sorted(s for s in yd if fr[s] >= lo)}", file=sys.stderr)
# per chromosome (optional 5th argument: the kchr dir of spec.sh chrom): for B assembly n and chromosome c, slope of log(S_n k-mers of c carried / DBA_2J_v3 S k-mers
# of c carried) on log(B / (1 - B)), B = the strain's B share on c (depth cancels in the ratio). Strains all B or all D on c have no log-odds and are left out (counted).
if len(sys.argv) > 5:
    kd = sys.argv[5]; Bn = ["Keane", "mhaESC", "mm10", "mm39", "C57BL_6NJ"]
    lists = {(s, n): {l.split()[0] for l in open(f"{out}/{s}.S.{n}.txt")} for s in S for n in Bn + ["DBA_v3"]}
    print("chrom\tstrains_used\tstrains_all_one_parent\t" + "\t".join(f"{n}_kmers\t{n}_slope\t{n}_r" for n in Bn) + "\tbest")
    for i in range(1, 20):
        c = f"chr{i}"; fc = {s: frac(s, [c]) for s in S}; use = [s for s in S if 0 < fc[s] < 1]
        if len(use) < 30: sys.exit(f"FATAL: {c} has {len(use)} strains with both B and D")
        kv = {l.split()[0] for l in open(f"{kd}/DBA_v3.{c}.txt")}; dv = {s: len(lists[s, "DBA_v3"] & kv) for s in use}
        if min(dv.values()) == 0: sys.exit(f"FATAL: a strain carries no DBA_v3 {c} k-mer")
        row = {}; cells = []
        for n in Bn:
            kn = {l.split()[0] for l in open(f"{kd}/{n}.{c}.txt")}
            u = [s for s in use if lists[s, n] & kn]
            if len(u) < 30: row[n] = float("-inf"); cells.append(f"{len(kn)}\t.\t."); continue
            b, r = slope([math.log(fc[s] / (1 - fc[s])) for s in u], [math.log(len(lists[s, n] & kn) / dv[s]) for s in u])
            row[n] = b; cells.append(f"{len(kn)}\t{b:.3f}\t{r:.3f}")
        print(f"{c}\t{len(use)}\t{len(S) - len(use)}\t" + "\t".join(cells) + f"\t{max(row, key=row.get)}")
