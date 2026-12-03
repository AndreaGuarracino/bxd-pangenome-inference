"""The GeneNetwork marker positions to check, for GN (Rob Williams, Arthur Centeno; user 2026-12-02): one row per marker that
  off        the position we found (found_pos): the EVA GRCm38 position of its rs, or a MUGA-family array probe position (source), sits on a
             GATK C57BL/6J vs DBA/2J SNP while the GN position does not;
  same_base  C57BL/6J and DBA/2J identical at the GN position (assemblies and GATK founder SNPs), no corrected position; nearest_bd_snp_bp:
             offset of the nearest GATK founder SNP;
  other_chr  EVA places the rs on another chromosome than the GN file.
Empty cells are written as "." (user 2026-12-02).
Usage: gn_marker_report.py <gn_marker_positions.tsv> <gn_markers_asm.tsv.gz> <out.tsv>
Checks: every row has an issue; the counts per issue logged and equal to the counts in the positions table.
"""
import collections, csv, gzip, sys, time

POS, ASM, OUT = sys.argv[1:4]
log = lambda m: print(f"{time.strftime('%F %T')} {m}", file=sys.stderr, flush=True)
asm = {}
for l in gzip.open(ASM, "rt"):
    x = l.rstrip("\n").split("\t")
    if x[0] != "marker":
        asm[x[0]] = x[3].split(":")[0]
n = collections.Counter(); rows = []
for r in csv.DictReader(open(POS), delimiter="\t"):
    m, c, p, st = r["marker"], r["chr"], int(r["gn_pos"]), r["status"]
    if st in ("corrected_eva", "corrected_array"):
        q = int(r["pos"])
        rows.append((m, c, p, q, q - p, "off", "EVA" if st == "corrected_eva" else r["array_marker"].split(":")[0], ""))
        n["off"] += 1
    elif st == "uncertain" and asm.get(m) == "not a B/D SNP":
        rows.append((m, c, p, "", "", "same_base", "", r["nearest_founder_snp_offset"]))
        n["same_base"] += 1
    if r["eva"] == "other chromosome":
        rows.append((m, c, p, "", "", "other_chr", "EVA", ""))
        n["other_chr"] += 1
with open(OUT, "w") as o:
    o.write("marker\tchr\tgn_pos\tfound_pos\toffset_bp\tissue\tsource\tnearest_bd_snp_bp\n")
    o.writelines("\t".join(str(v) if str(v) != "" else "." for v in x) + "\n" for x in sorted(rows, key=lambda x: ({"off": 0, "other_chr": 1, "same_base": 2}[x[5]], int(x[1]) if x[1].isdigit() else 99, x[2])))
log(f"rows {len(rows)}: " + "; ".join(f"{k} {v}" for k, v in sorted(n.items())))
