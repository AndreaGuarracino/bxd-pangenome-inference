#!/usr/bin/env python3
# Genotype of large deletions and insertions (sv_scan.py candidates) in each strain from its 10x linked reads on mm10 (user 2026-12-11), independent of the B/D segments.
# Reads kept: MAPQ >= 20, not secondary, supplementary, duplicate or QC-fail; BX tag = barcode of the long DNA molecule; windows of W bp.
#   DEL [l, r): m = reads in [l, l+W) + [r-W, r) / reads in [l-W, l) + [r, r+W) (about 0 when deleted); also barcodes joining [l-W, l) and [r, r+W) (molecules across the deletion).
#   INS at p (l = r = p): m = barcodes in both [p-W, p) and [p, p+W) / the smaller of the two barcode sets (low when an insertion longer than the molecules separates them).
# DEL: H when m lies in the middle half between the parents (2026-12-11 Skint: B 0.78-1.03, D 0.09-0.1x, the 4 segment-H strains 0.56-0.66); INS m spreads too much in B (0.28-0.61) for H.
# Call by the parents: C57BL/6J and DBA/2J are computed first and must differ by >= 0.3 in m (FATAL otherwise, known answer); a strain is D when m is on DBA/2J's side of their midpoint, else B.
# Rows with a 6th column "nocheck" (events also in B assemblies) do not stop on parents closer than 0.3: their strains get call "." (parents alike).
# Usage: sv_reads.py <bam dir> <samtools> <calls/final dir> <events.tsv: name chrom l r DEL|INS [known|nocheck]> <out.tsv> [W 20000]
import sys, os, re, glob, subprocess, collections, time
log = lambda m: print(f"{time.strftime('%F %T')} {m}", file=sys.stderr, flush=True)
bd, ST, fd, evf, out = sys.argv[1:6]; W = int(sys.argv[6]) if len(sys.argv) > 6 else 20_000
log(f"bams {bd}, calls {fd}, events {evf}, W {W}")
EV = [(x[0], x[1], int(x[2]), int(x[3]), x[4], x[5] if len(x) > 5 else "known") for x in (l.split() for l in open(evf) if l.strip())]
strains = sorted(os.path.basename(f)[6:-8] for f in glob.glob(f"{fd}/final.*.seg.tsv"))
short = lambda n: "BXD24_Cep290" if "Cep290" in n else re.sub(r"^BXD0*", "BXD", n.split("_")[0])   # as in inv_bp_reads.py
CALL = {short(x): x for x in strains}; bams = {}
for f in sorted(glob.glob(f"{bd}/*_phased_possorted_bam.bam")):
    b = os.path.basename(f)[:-len("_phased_possorted_bam.bam")]; n = re.sub(r"^4512-JFI-\d+_", "", b)
    if "Tlr4" in n: continue
    s = "C57BL/6J" if n.startswith("C57BL") else "DBA/2J" if n.startswith("DBA") else CALL.get("BXD128a" if b.startswith("4512-JFI-0457_") else short(n))
    if s is None: sys.exit(f"FATAL: BAM {b} matches no strain")
    bams.setdefault(s, []).append(f)
miss = [s for s in strains if s not in bams]
if miss or "C57BL/6J" not in bams or "DBA/2J" not in bams: sys.exit(f"FATAL: strains or parents without a BAM: {miss}")
log(f"strains {len(strains)}, BAMs for {len(bams)} incl. parents")
def win(s, c, a, b):  # (reads, set of barcodes) in [a, b), barcodes kept apart per library
    n, bx = 0, set()
    for i, f in enumerate(bams[s]):
        for l in subprocess.run([ST, "view", "-q", "20", "-F", "0xF04", f, f"{c}:{max(1, a)}-{b}"], capture_output=True, text=True, check=True).stdout.splitlines():
            n += 1; x = next((t[5:] for t in l.split("\t")[11:] if t.startswith("BX:Z:")), None)
            if x: bx.add((i, x))
    return n, bx
def seg_call(s, c, a, b):
    bp = collections.Counter()
    for l in open(f"{fd}/final.{s}.seg.tsv"):
        t = l.rstrip("\n").split("\t")
        if t[0] == "final" and t[1] == c: bp[t[4]] += max(0, min(int(t[3]), b) - max(int(t[2]), a))
    k, n = bp.most_common(1)[0] if bp else (".", 0)
    return k if n >= 0.95 * max(b - a, 1) else "."
with open(out, "w") as o:
    o.write("event\ttype\tstrain\tinner_or_joined\tflank_or_smaller\tjoined_across\tm\tcall_reads\tcall_segments\n")
    for n, c, l, r, t, chk in EV:
        log(f"{n} {t} {c}:{l:,}-{r:,}"); conf = collections.Counter(); ref = {}
        for s in ["C57BL/6J", "DBA/2J"] + strains:
            if t == "DEL":
                (a1, _), (a2, x1), (a3, _), (a4, x2) = win(s, c, l, l + W), win(s, c, l - W, l), win(s, c, r - W, r), win(s, c, r, r + W)
                num, den, jo = a1 + a3, a2 + a4, len(x1 & x2)
            else:
                (_, x1), (_, x2) = win(s, c, l - W, l), win(s, c, l, l + W); num, den, jo = len(x1 & x2), min(len(x1), len(x2)), len(x1 & x2)
            m = num / den if den else float("nan")
            if s in ("C57BL/6J", "DBA/2J"):
                ref[s] = m
                if len(ref) == 2:
                    sep = abs(ref["C57BL/6J"] - ref["DBA/2J"]) >= 0.3
                    if not sep and chk == "known": sys.exit(f"FATAL: {n}: parents not separated, C57BL/6J m {ref['C57BL/6J']:.3f}, DBA/2J {ref['DBA/2J']:.3f}")
                    log(f"{n}: parents C57BL/6J m {ref['C57BL/6J']:.3f}, DBA/2J m {ref['DBA/2J']:.3f}")
                call, sc = ("B" if s == "C57BL/6J" else "D"), "parent"
            else:
                mid = (ref["C57BL/6J"] + ref["DBA/2J"]) / 2; call = ("D" if (m < mid) == (ref["DBA/2J"] < mid) else "B") if sep else "."
                q = (m - ref["DBA/2J"]) / (ref["C57BL/6J"] - ref["DBA/2J"]) if sep else 0   # 0 = DBA/2J, 1 = C57BL/6J
                if t == "DEL" and sep and 0.25 <= q <= 0.75: call = "H"   # one deleted copy halves the inside depth
                sc = seg_call(s, c, l, max(r, l + 1))   # an insertion point: the segment over its base
            conf[sc, call] += 1
            o.write(f"{n}\t{t}\t{s}\t{num}\t{den}\t{jo}\t{m:.3f}\t{call}\t{sc}\n"); o.flush()
        log(f"{n} segment call x read call: " + ", ".join(f"{k[0]}>{k[1]} {v}" for k, v in sorted(conf.items())))
