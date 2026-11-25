"""Differences of mm10 regions against another assembly, from minimap2 -cx asm5 --cs PAF (primary alignments): mm10 bp aligned, mismatches,
bp only in mm10, bp only in the other, indels >= 50 bp (mm10 position, size). Optional sites chr:pos (mm10, 1-based): per PAF whose region holds
the site, "same as mm10", "differs", "only in mm10" or "not aligned"; "differs" carries a group number per site, the same number for the
same base in two assemblies (no base is printed).
Usage: asm_diff.py <paf_dir> [chr:pos ...] [copies=<dir of chr8.<assembly>.paf>] [tsv=<out.tsv>] (query names mm10#1#chr:start-end; PAF names
<region>.vs_<assembly>.paf). copies=: per assembly, alignments of 5 kb or more and their query bp. tsv=: every number above, long format
(kind, assembly, item, field, value), for the page.
Check: a PAF named *vs_mm10* must read "same as mm10" at every site it holds.
impg <bedpe> <sites.bed> <samtools> <mm10.fa> <out.tsv> <label:prefix:fasta>...: the same site rows from `impg query -o bedpe` of the 1 bp mm10 sites
  (whole-assembly alignments to mm10): per assembly (query names <prefix>#...), the base at each projected site against mm10's, the number
  of copies, and "copies differ" when they disagree; a projection longer or shorter than 1 bp is "indel", no projection "not aligned".
markers <site rows tsv>... sites=<chr:pos TAB marker> out=<tsv>: one row per marker: its category from both DBA/2J and the C57BL/6
  assemblies (B/D SNP, every aligned C57BL/6 carries the mm10 base; not a B/D SNP, both DBA/2J carry the mm10 base; the two DBA/2J differ;
  a C57BL/6 carries the DBA/2J base; a C57BL/6 carries a third base; not checked, with the reason: a DBA/2J without a 1 bp call) and the
  call of every assembly. A C57BL/6 assembly without a 1 bp call at the site (C57BL_6J_T2T_v1 has no chrX) is left out of the category."""
import collections, glob, re, subprocess, sys
D2, B6 = ["DBA_2J_ours", "DBA_2J_v3"], ["mm39", "mhaESC", "C57BL_6J_T2T_v1", "C57BL_6NJ_v3"]   # mm10 is the reference


def faidx(st, fa, regions):   # base of every 1 bp region, upper case
    out, cur, B = subprocess.run([st, "faidx", fa, "-r", "/dev/stdin"], input="\n".join(regions) + "\n", capture_output=True, text=True, check=True).stdout, None, {}
    for l in out.splitlines():
        if l.startswith(">"):
            cur = l[1:]
        else:
            B[cur] = B.get(cur, "") + l.upper()
    if set(B) != set(regions):
        sys.exit(f"FATAL: {fa}: {len(set(regions) - set(B))} regions not returned by samtools faidx")
    return B


if sys.argv[1] == "impg":
    BP, BED, ST, M10, OUT = sys.argv[2:7]
    LAB = [x.split(":", 2) for x in sys.argv[7:]]
    rows = [l.rstrip("\n").split("\t") for l in open(BP)]
    sites = sorted({(c, int(a)) for c, a, *_ in (l.split("\t") for l in open(BED))})   # every site, projected or not
    if not {(r[3], int(r[4])) for r in rows} <= set(sites):
        sys.exit(f"FATAL: {BP} holds sites not in {BED}")
    hits = collections.defaultdict(list)   # (label, site) -> (seq, start, end, strand)
    pre = {p: l for l, p, _ in LAB}
    for r in rows:
        if int(r[5]) - int(r[4]) != 1:
            sys.exit(f"FATAL: a query range is not 1 bp: {r[:7]}")
        lab = pre.get(r[0].split("#")[0])
        if lab is None:
            sys.exit(f"FATAL: no label for query sequence {r[0]}")
        hits[(lab, (r[3], int(r[4])))].append((r[0], int(r[1]), int(r[2]), r[8]))
    ref = faidx(ST, M10, sorted({f"{c}:{p + 1}-{p + 1}" for c, p in sites}))
    TSV, CO = [], str.maketrans("ACGTN", "TGCAN")
    for lab, pfx, fa in LAB:
        one = sorted({f"{s}:{a + 1}-{a + 1}" for (l, _), H in hits.items() if l == lab for s, a, b, _ in H if b - a == 1})
        Bq = faidx(ST, fa, one) if one else {}
        for c, p in sites:
            H, key = hits.get((lab, (c, p)), []), f"{c.split('#')[-1]}:{p + 1}"
            calls = []
            for s, a, b, sd in H:
                if b - a != 1:
                    calls.append(("indel", None)); continue
                x = Bq[f"{s}:{a + 1}-{a + 1}"]
                x = x.translate(CO) if sd == "-" else x
                calls.append(("same as mm10", None) if x == ref[f"{c}:{p + 1}-{p + 1}"] else ("differs", x))
            v = ("not aligned", None) if not calls else calls[0] if len(set(calls)) == 1 else ("copies differ", None)
            TSV += [("site", lab, key, "call", v[0]), ("site", lab, key, "copies", len(H))] + ([("site", lab, key, "base", v[1])] if v[1] else [])
    G = collections.defaultdict(dict)   # site -> base -> group, so no base leaves this script
    TSV = [r if r[3] != "base" else ("site", r[1], r[2], "base group", G[r[2]].setdefault(r[4], len(G[r[2]]) + 1)) for r in TSV]
    with open(OUT, "w") as o:
        o.write("kind\tassembly\titem\tfield\tvalue\n"); o.writelines("\t".join(map(str, r)) + "\n" for r in TSV)
    C = collections.Counter((r[1], r[4]) for r in TSV if r[3] == "call")
    print(f"impg sites {len(sites)}, assemblies {len(LAB)}; calls: " + "; ".join(f"{a} {v} {n}" for (a, v), n in sorted(C.items())), file=sys.stderr)
    sys.exit(0)
if sys.argv[1] == "markers":
    OPT = dict(a.split("=", 1) for a in sys.argv[2:] if "=" in a)
    NM = collections.defaultdict(list)   # site -> markers (two GN markers can share a position)
    for l in open(OPT["sites"]):
        s, m = l.rstrip("\n").split("\t"); NM[s].append(m)
    V = collections.defaultdict(dict)
    for f in (a for a in sys.argv[2:] if "=" not in a):
        for l in list(open(f))[1:]:
            k, a, s, fl, v = l.rstrip("\n").split("\t")
            if k == "site" and s in NM and fl in ("call", "base group"):
                if V[s].get((a, fl), v) != v:
                    sys.exit(f"FATAL: {s} {a} {fl}: {V[s][(a, fl)]} and {v} in the inputs")
                V[s][(a, fl)] = v
    out = []
    for s, nm in ((s, m) for s, L in NM.items() for m in L):
        c = {a: V[s].get((a, "call"), "missing") for a in D2 + B6}
        g = {a: V[s].get((a, "base group")) for a in D2 + B6}
        bad = [a for a in D2 if c[a] not in ("same as mm10", "differs")]
        b6 = [a for a in B6 if c[a] in ("same as mm10", "differs")]
        b6d = [a for a in b6 if c[a] == "differs" and g[a] == g["DBA_2J_v3"]]
        k = (f"not checked: {', '.join(sorted({c[a] for a in bad}))} in {', '.join(bad)}" if bad else
             "not a B/D SNP: both DBA/2J carry the mm10 base" if all(c[a] == "same as mm10" for a in D2) else
             "the two DBA/2J differ" if c["DBA_2J_ours"] != c["DBA_2J_v3"] or g["DBA_2J_ours"] != g["DBA_2J_v3"] else
             f"a C57BL/6 carries the DBA/2J base: {', '.join(b6d)}" if b6d else
             "B/D SNP: every aligned C57BL/6 carries the mm10 base" if all(c[a] == "same as mm10" for a in b6) else "a C57BL/6 carries a third base")
        out.append((nm, s.split(":")[0], s.split(":")[1], k, "; ".join(f"{a} {c[a]}" + (f" {g[a]}" if g[a] else "") for a in D2 + B6)))
    with open(OPT["out"], "w") as o:
        o.write("marker\tchr\tpos\tcategory\tassemblies\n"); o.writelines("\t".join(r) + "\n" for r in out)
    C = collections.Counter(r[3].split(":")[0] for r in out)
    print(f"markers {len(out)}: " + "; ".join(f"{k} {n}" for k, n in C.most_common()), file=sys.stderr)
    sys.exit(0)
SITES = [(s.split(":")[0], int(s.split(":")[1])) for s in sys.argv[2:] if "=" not in s]   # paf_dir mode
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
