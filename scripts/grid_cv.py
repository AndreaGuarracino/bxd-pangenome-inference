"""Cross-validation of the smoothing grid choice: score every variant per strain against GATK, then choose on 4 folds, test on the fifth.

score <gatk_dir> <seg_prefix> <out.tsv>: per strain and variant (method column of <seg_prefix>.<strain>.seg.tsv), at every 100 kb along the GATK
  B or D segments: points where the variant calls B or D, and where it agrees; and the bp the variant calls B or D.
cv <scores.tsv> <folds.tsv> <current_variant>: rule (user 2026-11-24): the highest pooled B/D agreement with GATK, and among the variants within
  0.00001 of it the one calling the most genome; per fold the variant chosen on the other folds and its scores on the fold, against the current
  variant on the same strains; then the choice on all strains.
Checks: every strain has every variant; every strain of the folds is scored.
"""
import bisect, collections, csv, glob, os, sys

G0 = 2_633_776_672   # mm10 bp, as on the page
if sys.argv[1] == "score":
    GD, PRE, OUT = sys.argv[2:5]
    def load(f):
        L = collections.defaultdict(lambda: collections.defaultdict(list))
        for l in list(open(f))[1:]:
            m, c, a, b, v = l.rstrip("\n").split("\t")
            L[m][c].append((int(a), int(b), v))
        return {m: {c: (sorted(x), [y[0] for y in sorted(x)]) for c, x in d.items()} for m, d in L.items()}
    rows, V = [], None
    for f in sorted(glob.glob(PRE + ".*.seg.tsv")):
        q = os.path.basename(f)[len(os.path.basename(PRE)) + 1:-len(".seg.tsv")]
        gf = f"{GD}/gatk.{q}.seg.tsv"
        if not os.path.exists(gf):
            print(f"  {q}: no GATK calls, skipped", file=sys.stderr); continue
        S, G = load(f), load(gf)["gatk"]
        if V is None:
            V = sorted(S)
        elif sorted(S) != V:
            sys.exit(f"FATAL: {q} has other variants")
        pts = [(c, p, g) for c, (L, _) in G.items() for a, b, g in L if g in "BD" for p in range(a + 50000, b + 1, 100000)]
        for m in V:
            n = ok = 0
            for c, p, g in pts:
                L, st = S[m].get(c, ([], []))
                k = bisect.bisect_right(st, p) - 1
                v = L[k][2] if k >= 0 and L[k][1] >= p else None
                if v in ("B", "D"):
                    n += 1; ok += v == g
            rows.append((q, m, n, ok, sum(b - a + 1 for L, _ in S[m].values() for a, b, v in L if v in ("B", "D"))))
        print(f"  {q}: GATK B/D points {len(pts)}, variants {len(V)}", file=sys.stderr)
    with open(OUT, "w") as o:
        o.write("strain\tvariant\tpoints\tagree\tcalled_bp\n")
        o.writelines("\t".join(map(str, r)) + "\n" for r in rows)
    print(f"wrote {OUT}: strains {len({r[0] for r in rows})}, variants {len(V)}", file=sys.stderr)
elif sys.argv[1] == "cv":
    SC, FO, CUR = sys.argv[2:5]
    T = collections.defaultdict(dict)
    for r in csv.DictReader(open(SC), delimiter="\t"):
        T[r["variant"]][r["strain"]] = (int(r["points"]), int(r["agree"]), int(r["called_bp"]))
    fold = {r["strain"]: r["fold"] for r in csv.DictReader(open(FO), delimiter="\t")}
    if CUR not in T or any(set(d) != set(fold) for d in T.values()):
        sys.exit(f"FATAL: variants or strains missing: current {CUR in T}, strains scored {len(next(iter(T.values())))}, in folds {len(fold)}")
    def score(v, S):
        n, ok, bp = (sum(T[v][q][i] for q in S) for i in range(3))
        return ok / n, bp / (G0 * len(S))
    def choose(S):
        sc = {v: score(v, S) for v in T}
        top = max(a for a, _ in sc.values())
        return max((v for v in sc if sc[v][0] >= top - 1e-5), key=lambda v: (sc[v][1], v))
    print("fold\tstrains\tchosen\tchosen_agree\tchosen_called\tcurrent_agree\tcurrent_called")
    pool = collections.Counter()
    for k in sorted(set(fold.values())):
        te = [q for q in fold if fold[q] == k]; tr = [q for q in fold if fold[q] != k]
        v = choose(tr); a, c = score(v, te); a0, c0 = score(CUR, te)
        print(f"{k}\t{len(te)}\t{v}\t{a:.6f}\t{c:.4f}\t{a0:.6f}\t{c0:.4f}")
        for q in te:
            for j, w in enumerate((v, CUR)):
                n, ok, bp = T[w][q]; pool[(j, "n")] += n; pool[(j, "ok")] += ok; pool[(j, "bp")] += bp
    n = len(fold)
    print(f"pooled\t{n}\tchosen per fold\t{pool[(0, 'ok')] / pool[(0, 'n')]:.6f}\t{pool[(0, 'bp')] / (G0 * n):.4f}\t{pool[(1, 'ok')] / pool[(1, 'n')]:.6f}\t{pool[(1, 'bp')] / (G0 * n):.4f}")
    v = choose(list(fold)); a, c = score(v, list(fold)); a0, c0 = score(CUR, list(fold))
    print(f"all\t{n}\t{v}\t{a:.6f}\t{c:.4f}\t{a0:.6f}\t{c0:.4f}")
else:
    sys.exit("FATAL: mode is score or cv")
