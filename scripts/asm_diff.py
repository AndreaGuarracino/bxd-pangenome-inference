"""Differences of mm10 regions against another assembly, from minimap2 -cx asm5 --cs PAF (primary alignments): mm10 bp aligned, mismatches,
bp only in mm10, bp only in the other, indels >= 50 bp (mm10 position, size). Usage: asm_diff.py <paf_dir> (query names mm10#1#chr:start-end)."""
import glob, re, sys
for f in sorted(glob.glob(sys.argv[1] + "/*.paf")):
    cov, mis, ins, dele, big, rows = [], 0, 0, 0, [], 0
    for l in open(f):
        r = l.rstrip("\n").split("\t")
        if "tp:A:P" not in r:
            continue
        rows += 1
        q0, qs, qe = r[0], int(r[2]), int(r[3])
        off = int(q0.split(":")[1].split("-")[0])
        cov.append((qs, qe))
        cs = next(x[5:] for x in r if x.startswith("cs:Z:"))
        qp = qs
        for op, s in re.findall(r"([:*+\-~])([0-9a-z]+)", cs):
            if op == ":": qp += int(s)
            elif op == "*": mis += 1; qp += 1
            elif op == "+":          # in the query (mm10), not in the target
                ins += len(s); big += [(off + qp, f"+{len(s)}")] if len(s) >= 50 else []; qp += len(s)
            elif op == "-":          # in the target, not in mm10
                dele += len(s); big += [(off + qp, f"-{len(s)}")] if len(s) >= 50 else []
    cov.sort(); m = []
    for a, b in cov:
        if m and a <= m[-1][1]: m[-1][1] = max(m[-1][1], b)
        else: m.append([a, b])
    print(f"{f.split('/')[-1]}: primary alignments {rows}, mm10 bp aligned {sum(b - a for a, b in m)}, mismatches {mis}, "
          f"bp only in mm10 {ins}, bp only in the other {dele}, indels >= 50 bp {big}")
