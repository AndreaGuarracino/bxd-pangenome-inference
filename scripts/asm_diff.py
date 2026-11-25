"""Differences of mm10 regions against another assembly, from minimap2 -cx asm5 --cs PAF (primary alignments): mm10 bp aligned, mismatches,
bp only in mm10, bp only in the other, indels >= 50 bp (mm10 position, size). Optional sites chr:pos (mm10, 1-based): per PAF whose region holds
the site, "same as mm10", "differs", "only in mm10" or "not aligned"; "differs" carries a group number per site, the same number for the
same base in two assemblies (no base is printed).
Usage: asm_diff.py <paf_dir> [chr:pos ...] [copies=<dir of chr8.<assembly>.paf>] [tsv=<out.tsv>] (query names mm10#1#chr:start-end; PAF names
<region>.vs_<assembly>.paf). copies=: per assembly, alignments of 5 kb or more and their query bp. tsv=: every number above, long format
(kind, assembly, item, field, value), for the page.
Check: a PAF named *vs_mm10* must read "same as mm10" at every site it holds."""
import glob, re, sys
SITES = [(s.split(":")[0], int(s.split(":")[1])) for s in sys.argv[2:] if "=" not in s]
OPT = dict(a.split("=", 1) for a in sys.argv[2:] if "=" in a)
TSV = []
CO = str.maketrans("acgtn", "tgcan")
res, grp = [], {}
for f in sorted(glob.glob(sys.argv[1] + "/*.paf")):
    cov, mis, ins, dele, big, rows, site, reg = [], 0, 0, 0, [], 0, {}, set()
    for l in open(f):
        r = l.rstrip("\n").split("\t")
        if "tp:A:P" not in r:
            continue
        rows += 1
        q0, qs, qe, d = r[0], int(r[2]), int(r[3]), 1 if r[4] == "+" else -1
        qc, off = q0.split("#")[-1].split(":")[0], int(q0.split(":")[1].split("-")[0])
        cov.append((qs, qe)); reg.add((qc, off, off + int(r[1])))
        cs = next(x[5:] for x in r if x.startswith("cs:Z:"))
        qp = qs if d == 1 else qe   # cs follows the target forward strand, so on "-" the query is walked from its end
        for op, s in re.findall(r"([:*+\-~])([0-9a-z]+)", cs):
            if op == "~":
                sys.exit(f"FATAL: {f}: intron op in an assembly alignment")
            L = int(s) if op == ":" else 1 if op == "*" else len(s) if op == "+" else 0
            a, b = (qp, qp + L) if d == 1 else (qp - L, qp)
            for c, p in SITES:
                if c == qc and a <= p - off < b:
                    # cs "*xy": x target base, y query base, on the target forward strand; the target base turned to the mm10 strand
                    site[(c, p)] = ({":": "same as mm10", "*": "differs", "+": "only in mm10"}[op], (s[0] if d == 1 else s[0].translate(CO)) if op == "*" else None)
            if op == "*": mis += 1
            elif op == "+":          # in the query (mm10), not in the target
                ins += L; big += [(off + a, f"+{L}")] if L >= 50 else []
            elif op == "-":          # in the target, not in mm10
                dele += len(s); big += [(off + qp, f"-{len(s)}")] if len(s) >= 50 else []
            qp += d * L
    cov.sort(); m = []
    for a, b in cov:
        if m and a <= m[-1][1]: m[-1][1] = max(m[-1][1], b)
        else: m.append([a, b])
    res.append((f, f"{f.split('/')[-1]}: primary alignments {rows}, mm10 bp aligned {sum(b - a for a, b in m)}, mismatches {mis}, "
                f"bp only in mm10 {ins}, bp only in the other {dele}, indels >= 50 bp {big}",
                [(c, p, *site.get((c, p), ("not aligned", None))) for c, p in SITES if any(c == x and a <= p < b for x, a, b in reg)]))
for f, line, held in res:
    print(line)
    if ".vs_" not in f.split("/")[-1]:
        sys.exit(f"FATAL: {f}: name is not <region>.vs_<assembly>.paf")
    asm, reg0 = f.split("/")[-1][:-4].split(".vs_")[1], line.split(".vs_")[0]
    TSV += [("region", asm, reg0, k, v) for k, v in re.findall(r"(primary alignments|mm10 bp aligned|mismatches|bp only in mm10|bp only in the other) (\d+)", line)]
    for c, p, v, x in held:
        if "vs_mm10" in f and v != "same as mm10":
            sys.exit(f"FATAL: {f}: mm10 against itself reads '{v}' at {c}:{p}")
        g = grp.setdefault((c, p), {}).setdefault(x, len(grp[(c, p)]) + 1) if v == "differs" else None
        print(f"  {c}:{p}: {v}" + (f", base group {g}" if g else ""))
        TSV += [("site", asm, f"{c}:{p}", "call", v)] + ([("site", asm, f"{c}:{p}", "base group", g)] if g else [])
for f in sorted(glob.glob(OPT.get("copies", "/nonexistent") + "/chr8.*.paf")):
    asm, L = f.split("/")[-1][5:-4], [l.split("\t") for l in open(f)]
    q = {r[0] for r in L}
    if len(q) != 1:
        sys.exit(f"FATAL: {f}: {len(q)} query names, expected 1")
    k = [int(r[3]) - int(r[2]) for r in L if int(r[3]) - int(r[2]) >= 5000]
    print(f"{asm}: {next(iter(q))} alignments >= 5 kb {len(k)}, query bp {sum(k)}")
    TSV += [("copies", asm, next(iter(q)).split("#")[-1], "alignments >= 5 kb", len(k)), ("copies", asm, next(iter(q)).split("#")[-1], "query bp", sum(k))]
if "copies" in OPT and not any(r[0] == "copies" for r in TSV):
    sys.exit(f"FATAL: no chr8.*.paf in {OPT['copies']}")
if "tsv" in OPT:
    with open(OPT["tsv"], "w") as o:
        o.write("kind\tassembly\titem\tfield\tvalue\n"); o.writelines("\t".join(map(str, r)) + "\n" for r in TSV)
    print(f"wrote {OPT['tsv']}: {len(TSV)} rows", file=sys.stderr)
