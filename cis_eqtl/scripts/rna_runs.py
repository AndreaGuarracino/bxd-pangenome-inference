"""RNA-seq runs of BXD strains and founders from ENA filereports, one row per run.

Strain from sample_title: 'BXD' then the number, leading zeros dropped, and suffix a or b when no letter follows
('HypoTBXD12zTyJ' is BXD12, 'BXD065a_1' is BXD65a); 'BXD-011219' is a batch id, not a strain. C57BL/6J and DBA/2J
are kept as controls. Only library_strategy RNA-Seq.
Usage: rna_runs.py <out.tsv> <ena_PRJ.tsv>...
"""
import csv, os, re, sys
from collections import Counter
import builtins as _b, gzip as _gz
open = lambda p, m="r", **k: _gz.open(p, m if "b" in m else m.replace("r", "rt").replace("w", "wt"), **k) if str(p).endswith(".gz") else _b.open(p, m, **k)   # .gz read and written transparently
OUT, FILES = sys.argv[1], sys.argv[2:]
o = open(OUT, "w")
o.write("project\trun\tstrain\tlayout\tbytes\tfastq_ftp\ttitle\n")
tot = Counter()
for fn in FILES:
    prj = os.path.basename(fn)[4:-4]
    n = Counter()
    for r in csv.DictReader(open(fn), delimiter="\t"):
        t = r["sample_title"]
        m = re.search(r"BXD0*([1-9]\d*)(?:([ab])(?![a-z]))?", t)
        s = f"BXD{m.group(1)}{m.group(2) or ''}" if m else "C57BL/6J" if "C57BL/6J" in t else "DBA/2J" if "DBA/2J" in t else None
        if s is None or r["library_strategy"] != "RNA-Seq" or not r["fastq_ftp"]:
            n["skipped"] += 1
            continue
        if not r["fastq_ftp"].count(";") == (r["library_layout"] == "PAIRED"):
            print(f"  {r['run_accession']}: layout {r['library_layout']} with files {r['fastq_ftp']}", file=sys.stderr)
        n["control" if s in ("C57BL/6J", "DBA/2J") else "BXD"] += 1
        o.write(f"{prj}\t{r['run_accession']}\t{s}\t{r['library_layout']}\t{sum(int(x) for x in r['fastq_bytes'].split(';'))}\t{r['fastq_ftp']}\t{t}\n")
    print(f"{prj}: {dict(n)}", file=sys.stderr)
    tot.update(n)
print(f"total {dict(tot)}", file=sys.stderr)
if tot["BXD"] == 0:
    sys.exit("FATAL: no BXD run")
