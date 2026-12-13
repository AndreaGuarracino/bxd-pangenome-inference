#!/usr/bin/env python3
# Are the two insertions of our DBA/2J assembly in the DBA/2J reads? (user 2026-12-11; insertions absent from hifiasm021 and from the BXD D strains)
# Two alleles per insertion, cut from our assembly: "ins" = contig [s-F, e+F], "del" = the same without [s, e].
# HiFi reads (our UTHSC Revio set, and the other DBA/2J HiFi set) are aligned to all alleles (minimap2 -cx map-hifi, primary only); a read supports
#   ins if its alignment on ins covers the whole insertion plus 1 kb each side, del if its alignment on del covers the junction plus 2 kb each side,
#   and its alignment score on that allele is higher than on the other.
# Check (known answer): reads cut from the two alleles themselves (10 kb windows over the insertion and over the junction) are assigned to their own allele;
#   the assembly the alleles come from, given as an asm set, must have each insertion (the first version kept only the last alignment per contig and gave 0, 2026-12-12).
# A set whose name starts with "asm" is another assembly (its contigs aligned with -x asm5, user 2026-12-11: check the other D assemblies).
# A read set whose name starts with "ont" is aligned with -x map-ont (2026-12-11: no HiFi read of our set crosses either junction in either allele, depth 0-6 there; ONT ultralong reads next).
# Usage: ins_reads.py <contigs.fa.gz> <minimap2> <samtools> <out prefix> <name:contig:start:end>... -- <set name>=<fastq,fastq...>...
import sys, os, subprocess, collections, time, re
log = lambda m: print(f"{time.strftime('%F %T')} {m}", file=sys.stderr, flush=True)
fa, MM, ST, out = sys.argv[1:5]; k = sys.argv.index("--"); F = 20000
INS = [x.split(":") for x in sys.argv[5:k]]; SETS = [x.split("=", 1) for x in sys.argv[k + 1:]]
log(f"assembly {fa}; insertions {INS}; read sets {[s for s, _ in SETS]}; flank {F}")
seq, L = {}, {}
for n, c, s, e in INS:
    s, e = int(s), int(e); x = "".join(subprocess.run([ST, "faidx", fa, f"{c}:{s - F + 1}-{e + F}"], capture_output=True, text=True, check=True).stdout.split("\n")[1:])
    if len(x) != e - s + 2 * F: sys.exit(f"FATAL: {n} allele {len(x)} bp, expected {e - s + 2 * F}")
    seq[f"{n}_ins"] = x; seq[f"{n}_del"] = x[:F] + x[F + e - s:]; L[n] = e - s
open(out + ".alleles.fa", "w").write("".join(f">{a}\n{x}\n" for a, x in seq.items()))
def assign(paf):
    best = collections.defaultdict(dict)
    for l in paf.splitlines():
        t = l.split("\t")
        if "tp:A:P" not in t[12:]: continue
        n, a = t[5].rsplit("_", 1); AS = int(next(x[5:] for x in t[12:] if x.startswith("AS:i:"))); ts, te = int(t[7]), int(t[8])
        ok = ts <= F - 1000 and te >= F + L[n] + 1000 if a == "ins" else ts <= F - 2000 and te >= F + 2000
        best[t[0]][n, a] = max(best[t[0]].get((n, a), (-1, False)), (AS, ok), key=lambda x: (x[1], x[0]))   # a read or contig has many alignments (repeats): keep a spanning one, then the best score
    cnt = collections.Counter()
    for r, d in best.items():
        for n, _, _, _ in INS:
            i, j = d.get((n, "ins"), (-1, False)), d.get((n, "del"), (-1, False))
            if i[1] and i[0] > j[0]: cnt[n, "ins"] += 1
            elif j[1] and j[0] > i[0]: cnt[n, "del"] += 1
    return cnt
# known answer
test = "".join(f">{n}_ins_test\n{seq[n + '_ins'][F - 5000:F + L[n] + 5000]}\n>{n}_del_test\n{seq[n + '_del'][F - 5000:F + 5000]}\n" for n, _, _, _ in INS)
open(out + ".test.fa", "w").write(test)
c = assign(subprocess.run([MM, "-cx", "map-hifi", "--secondary=no", out + ".alleles.fa", out + ".test.fa"], capture_output=True, text=True, check=True).stdout)
if any(c[n, a] != 1 for n, _, _, _ in INS for a in ("ins", "del")): sys.exit(f"FATAL: known answer failed: {dict(c)}")
log(f"known answer passed: {dict(c)}")
with open(out + ".tsv", "w") as o:
    o.write("read_set\tinsertion\tlength\treads_ins\treads_del\n")
    for sname, fq in SETS:
        log(f"{sname}: aligning {len(fq.split(','))} fastq")
        pf = f"{out}.{sname}.paf"
        if os.path.exists(pf) and os.path.getsize(pf): log(f"{sname}: reusing {pf}"); paf = open(pf).read()
        else: paf = subprocess.run([MM, "-cx", "map-ont" if sname.startswith("ont") else "asm5" if sname.startswith("asm") else "map-hifi", "--secondary=no", "-t", "32", out + ".alleles.fa"] + fq.split(","), capture_output=True, text=True, check=True).stdout
        open(pf, "w").write(paf); c = assign(paf)
        if sname.startswith("asm") and fq == fa and any(c[n, "ins"] != 1 for n, _, _, _ in INS): sys.exit(f"FATAL: the source assembly does not carry its own insertions: {dict(c)}")
        for n, _, _, _ in INS:
            o.write(f"{sname}\t{n}\t{L[n]}\t{c[n, 'ins']}\t{c[n, 'del']}\n"); log(f"{sname} {n} ({L[n]} bp): reads with the insertion {c[n, 'ins']}, without {c[n, 'del']}")
