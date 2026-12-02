"""Sex chromosomes and chrM of the strain-path graph. chrY by inheritance: chrY does not recombine, so a male strain carries the chrY of its founder father, and its
sampled chrY path (unreliable in the chrY repeats) is replaced by a copy of that founder's chrY walk: mm10 chrY for a B chrY, the DBA2J
chrY walks for a D chrY; a female gets no chrY walk. The unplaced chrY contigs (chrY_*_random) of the strains are dropped too, and a B chrY gets copies of the
mm10 ones. A male keeps one copy (haplotype 1) of every chrX contig, as vg haplotypes --half-cov-contig does for chrX itself; every strain
keeps one copy of chrM (one mitochondrial genome).
Streams the GFA of the merged graph (vg convert -f) from stdin to stdout: S and L lines unchanged; walks of the strains on chrY dropped;
walks of the founders and of the strains elsewhere unchanged; at the end one copy of the founder chrY walks per male strain, named after it.
The founder chrY: the mm10 chrY walk, and the DBA2J walks whose nodes all lie in the node ID range of the mm10 chrY walk (the MC graph numbers
each chromosome's nodes in one range; checked: no other mm10 chromosome walk enters that range).
Strain chrY call (chry.tsv of scripts/chry.py): sex female -> none; else consensus_y, or gatk_y where the consensus has no chrY call; the
call must cover >= 0.95 of the trusted part.
Usage: vg convert -f merged.gbz | pangeno_y.py <chry.tsv> <strains.txt> > out.gfa
Then: vg gbwt -G out.gfa --gbz-format -g out.gbz (the GFA header RS:Z:mm10 keeps mm10 as the reference)
Checks: every strain has a chrY decision; mm10 has one chrY walk; the DBA2J chrY walks are found; walks of every strain on chrY are
dropped and its copies added; counts logged.
"""
import csv, re, sys, time
from collections import Counter

CHRY, STR = sys.argv[1:3]
log = lambda m: print(f"{time.strftime('%F %T')} {m}", file=sys.stderr, flush=True)
strains = [l.strip() for l in open(STR) if l.strip()]
Y = {}
for r in csv.DictReader(open(CHRY), delimiter="\t"):
    if r["strain"] not in strains:
        continue
    if r["sex"] == "female":
        Y[r["strain"]] = None
        continue
    v = r["consensus_y"] or r["gatk_y"]
    if not v:
        sys.exit(f"FATAL: {r['strain']}: no consensus_y or gatk_y")
    call, share = v.split()
    if call not in ("B", "D") or float(share) < 0.95:
        sys.exit(f"FATAL: {r['strain']}: chrY call {v} not B/D over >= 0.95")
    Y[r["strain"]] = call
miss = [s for s in strains if s not in Y]
if miss:
    sys.exit(f"FATAL: no chrY decision for {miss}")
log(f"strains {len(strains)}: chrY B {sum(v == 'B' for v in Y.values())}, D {sum(v == 'D' for v in Y.values())}, none (female) {[s for s, v in Y.items() if v is None]}")
nodes = lambda walk: [int(x) for x in re.findall(r"[<>](\d+)", walk)]
SS = set(strains)
n = Counter(); mm10y = None; mm10_other = []; dba = []; myr = []
for l in sys.stdin:
    if l[0] == "W":
        f = l.rstrip("\n").split("\t")   # W sample hap seqid start end walk
        if f[1] in SS:
            if f[3].startswith("chrY"):
                n["strain chrY walks dropped" if f[3] == "chrY" else "strain unplaced chrY walks dropped"] += 1
                continue
            if f[2] != "1" and (f[3] == "chrM" or (f[3].startswith("chrX") and Y[f[1]] is not None)):
                n[f"strain {f[3].split('_')[0]} haplotype {f[2]} walks dropped (one copy)"] += 1
                continue
        elif f[1] == "mm10":
            if f[3].startswith("chrY_"):
                myr.append(f)
            if f[3] == "chrY":
                if mm10y is not None:
                    sys.exit("FATAL: two mm10 chrY walks")
                mm10y = f
            else:
                ids = nodes(f[6]); mm10_other.append((f[3], min(ids), max(ids)))
        elif f[1] == "DBA2J":
            dba.append(f)
    elif l[0] == "P":
        f = l.rstrip("\n").split("\t")
        if f[1] == "mm10#0#chrY":
            if mm10y is not None:
                sys.exit("FATAL: two mm10 chrY paths")
            mm10y = ["W", "mm10", "0", "chrY", "0", "0", "".join((">" if s[-1] == "+" else "<") + s[:-1] for s in f[2].split(","))]
        elif f[1].startswith("mm10#0#"):
            ids = [int(s[:-1]) for s in f[2].split(",")]; mm10_other.append((f[1], min(ids), max(ids)))
    sys.stdout.write(l)
if mm10y is None:
    sys.exit("FATAL: no mm10 chrY walk")
ids = nodes(mm10y[6]); lo, hi = min(ids), max(ids)
bad = [x for x in mm10_other if x[2] >= lo and x[1] <= hi and not x[0].split("#")[-1].startswith("chrY")]
if bad:
    sys.exit(f"FATAL: mm10 walks of other chromosomes in the chrY node range {lo}-{hi}: {bad[:5]}")
dy = [f for f in dba if all(lo <= x <= hi for x in nodes(f[6]))]
part = [f for f in dba if any(lo <= x <= hi for x in nodes(f[6])) and f not in dy]
if not dy:
    sys.exit("FATAL: no DBA2J chrY walk")
if part:
    sys.exit(f"FATAL: DBA2J walks partly in the chrY range: {[(f[3], f[4]) for f in part[:5]]}")
log(f"mm10 chrY walk: {len(ids)} steps, node range {lo}-{hi}; DBA2J chrY walks {len(dy)} ({sum(len(nodes(f[6])) for f in dy)} steps) of {len(dba)}")
src = {"B": [mm10y], "D": dy}
log(f"mm10 unplaced chrY walks {len(myr)}: {[f[3] for f in myr]}")
for s in strains:
    if Y[s] is None:
        continue
    off = 0
    for f in src[Y[s]]:   # haplotype 1, as the sampled walks; the fragments laid one after the other, so each has its own start
        ln = int(f[5]) - int(f[4])
        sys.stdout.write("\t".join(["W", s, "1", "chrY", str(off), str(off + ln), f[6]]) + "\n")
        off += ln
        n[f"chrY copies of {Y[s]}"] += 1
    if Y[s] == "B":
        for f in myr:
            sys.stdout.write("\t".join(["W", s, "1", f[3], f[4], f[5], f[6]]) + "\n")
            n["unplaced chrY copies of B"] += 1
log("walks: " + ", ".join(f"{k} {v}" for k, v in sorted(n.items())))
if n["strain chrY walks dropped"] == 0:
    sys.exit("FATAL: no strain chrY walk dropped")
