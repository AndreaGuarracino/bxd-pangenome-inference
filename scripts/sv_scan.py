#!/usr/bin/env python3
# Large deletions and insertions against mm10 in every founder assembly (user 2026-12-11: preliminary D deletions and insertions), from whole-genome PAFs
# without CIGAR (founder_pos asm5): two consecutive same-strand primary alignments (>= 10 kb, MAPQ >= 5) of one contig on one chromosome, collinear on mm10
# (mm10 gap and contig gap both between -1 kb and 1 Mb); mm10 gap - contig gap >= MIN = deletion in the assembly, contig gap - mm10 gap >= MIN = insertion.
# Indels inside one chained alignment are not seen, so sensitivity below the chain break size is unknown (the CIGAR PAFs of inv_orient.sh will measure it).
# mm10 N bases in a deletion are counted: a deletion over an mm10 gap is mm10's gap size estimate, not a D deletion.
# Events of different assemblies: same type, same chromosome, mm10 intervals (insertion: its point +- 1 kb) overlapping by >= 50% of the longer = one event.
# Known answer: a planted PAF with one 20 kb deletion, one 15 kb insertion, a 5 kb deletion (below MIN) and a strand switch must give exactly the first two.
# Usage: sv_scan.py <dir with <assembly>.paf, assemblies.tsv> <mm10.fa(.gz) with .fai> <samtools> <out.tsv> [MIN, default 10000]
import sys, collections, subprocess, time
log = lambda m: print(f"{time.strftime('%F %T')} {m}", file=sys.stderr, flush=True)
d, fa, ST, out = sys.argv[1:5]; MIN = int(sys.argv[5]) if len(sys.argv) > 5 else 10_000
log(f"dir {d}, mm10 {fa}, min event {MIN} bp")
def scan(lines):
    al = collections.defaultdict(list)
    for l in lines:
        t = l.rstrip("\n").split("\t")
        if int(t[3]) - int(t[2]) < 10_000 or int(t[11]) < 5 or "tp:A:P" not in t[12:]: continue
        al[t[0], t[5].split("#")[-1]].append((int(t[2]), int(t[3]), t[4], int(t[7]), int(t[8])))
    ev = []
    for (ctg, chrom), v in al.items():
        v.sort()
        for x, y in zip(v, v[1:]):
            if x[2] != y[2]: continue
            qg = y[0] - x[1]; tg = y[3] - x[4] if x[2] == "+" else x[3] - y[4]
            if not (-1000 <= qg <= 1_000_000 and -1000 <= tg <= 1_000_000): continue
            if tg - qg >= MIN: ev.append(("DEL", chrom, *(sorted((x[4], y[3])) if x[2] == "+" else sorted((y[4], x[3]))), tg - qg, ctg))
            elif qg - tg >= MIN: p = x[4] if x[2] == "+" else x[3]; ev.append(("INS", chrom, p, p, qg - tg, ctg))
    return ev
test = ["c\t300000\t0\t50000\t+\tchrT\t1000000\t0\t50000\t50000\t50000\t60\ttp:A:P", "c\t300000\t50000\t100000\t+\tchrT\t1000000\t70000\t120000\t50000\t50000\t60\ttp:A:P",
        "c\t300000\t115000\t160000\t+\tchrT\t1000000\t120000\t165000\t45000\t45000\t60\ttp:A:P", "c\t300000\t160000\t200000\t+\tchrT\t1000000\t170000\t210000\t40000\t40000\t60\ttp:A:P",
        "c\t300000\t200000\t250000\t-\tchrT\t1000000\t210000\t260000\t50000\t50000\t60\ttp:A:P"]
k = sorted((e[0], e[2], e[3], e[4]) for e in scan(test))
if k != [("DEL", 50000, 70000, 20000), ("INS", 120000, 120000, 15000)]: sys.exit(f"FATAL: known answer failed: {k}")
log("known answer passed: DEL chrT 50,000-70,000 (20 kb), INS chrT 120,000 (15 kb)")
asm = [l.rstrip("\n").split("\t") for l in open(f"{d}/assemblies.tsv")]
NB = [n for n, p, f in asm if p == "B"]; ND = [n for n, p, f in asm if p == "D"]; WHOLE_D = [n for n in ND if "hap" not in n]
calls = []
for n, par, f in asm:
    e = scan(open(f"{d}/{n}.paf")); calls += [(n, par) + x for x in e]
    log(f"{n} ({par}): deletions {sum(x[0] == 'DEL' for x in e)}, insertions {sum(x[0] == 'INS' for x in e)}")
ev = []
for c in sorted(calls, key=lambda c: (c[2], c[3], c[4])):
    a, b = (c[4], c[5]) if c[2] == "DEL" else (c[4] - 1000, c[4] + 1000)
    for e in ev:
        if e["t"] == c[2] and e["chrom"] == c[3] and min(e["b"], b) - max(e["a"], a) >= 0.5 * max(e["b"] - e["a"], b - a): e["hits"].append(c); break
    else: ev.append({"t": c[2], "chrom": c[3], "a": a, "b": b, "hits": [c]})
ck = lambda c: (int(c[3:]) if c[3:].isdigit() else 100, c)
with open(out, "w") as o:
    o.write("type\tchrom\tstart\tend\tsize_median\tB_assemblies\tD_whole_assemblies\tD_haplotype_assemblies\tmm10_N_bp\tB_names\tD_whole_names\n")
    for e in sorted(ev, key=lambda e: (ck(e["chrom"]), e["a"])):
        s = sorted(c[6] for c in e["hits"]); a, b = (e["a"], e["b"]) if e["t"] == "DEL" else (e["a"] + 1000, e["a"] + 1000)
        nN = sum(x in "Nn" for x in "".join(subprocess.run([ST, "faidx", fa, f"{e['chrom']}:{a + 1}-{b}"], capture_output=True, text=True, check=True).stdout.split("\n")[1:])) if e["t"] == "DEL" else 0
        hb = sorted({c[0] for c in e["hits"] if c[1] == "B"}); hd = sorted({c[0] for c in e["hits"] if c[0] in WHOLE_D}); hh = {c[0] for c in e["hits"] if c[1] == "D"} - set(hd)
        o.write(f"{e['t']}\t{e['chrom']}\t{a}\t{b}\t{s[len(s) // 2]}\t{len(hb)}/{len(NB)}\t{len(hd)}/{len(WHOLE_D)}\t{len(hh)}/{len(ND) - len(WHOLE_D)}\t{nN}\t{','.join(hb) or '.'}\t{','.join(x.split('__')[-1] for x in hd) or '.'}\n")
log(f"calls {len(calls)}, events {len(ev)} (DEL {sum(e['t'] == 'DEL' for e in ev)}, INS {sum(e['t'] == 'INS' for e in ev)}); whole D assemblies {len(WHOLE_D)}")
