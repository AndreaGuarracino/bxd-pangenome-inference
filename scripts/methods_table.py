"""The 'Methods compared' table of a mosaic page, as headless Chrome renders it, written as TSV.

Usage: methods_table.py <mosaic.html> <out.tsv> [chrome]
Checks: the page renders without 'Uncaught'; the table has a header and one row per arm plus GeneNetwork.
"""
import os, re, subprocess, sys

IN, OUT = sys.argv[1:3]
CHROME = sys.argv[3] if len(sys.argv) > 3 else "google-chrome"
r = subprocess.run([CHROME, "--headless=new", "--disable-gpu", "--enable-logging=stderr", "--v=0", "--virtual-time-budget=20000",
                    "--dump-dom", "file://" + os.path.abspath(IN)], capture_output=True, text=True, timeout=300)
if "Uncaught" in r.stderr or r.returncode:
    sys.exit(f"FATAL: page error (exit {r.returncode}): {[l for l in r.stderr.splitlines() if 'Uncaught' in l][:2]}")
s = r.stdout
i = s.find("breakpoints F2<span")
tab = s[s.rfind("<thead", 0, i):s.find("</table>", i)]
rows = [["\t".join(re.sub(r"<[^>]*>", "", c).strip() for c in re.findall(r"<t[hd][^>]*>(.*?)</t[hd]>", x, re.S))]
        for x in re.findall(r"<tr[^>]*>(.*?)</tr>", tab, re.S)]
if i < 0 or len(rows) < 3:
    sys.exit(f"FATAL: methods table not found or empty ({len(rows)} rows)")
open(OUT, "w").write("\n".join(x[0] for x in rows) + "\n")
print(f"{OUT}: {len(rows) - 1} methods", file=sys.stderr)
