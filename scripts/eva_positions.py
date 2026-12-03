"""mm10 (GRCm38: GCA_000001635.2 to .8, the patch releases, same chromosome coordinates) positions of the rs-named GeneNetwork markers from the European Variation Archive (EVA), which holds the mouse
dbSNP rs ids: https://www.ebi.ac.uk/eva/webservices/identifiers/v1/clustered-variants/<number>. Only the public rs ids are sent.
Usage: eva_positions.py <GN geno.txt[.gz]> <out.tsv>   (resumes: rs ids already in out.tsv are not asked again)
Output: rs, the GN marker name, GRCm38 contig accessions and starts (comma-separated when EVA lists several), or 'none' / 'error: <reason>'.
A retired or merged rs answers HTTP 410 with its last placements in the body: those are read as the others. resume=errors asks again the
rows written as error.
Checks: every rs-named marker gets one row; errors are retried 3 times, then written as error and counted.
"""
import gzip, json, os, re, sys, time, urllib.error, urllib.request

GENO, OUT = sys.argv[1:3]
RETRY = "resume=errors" in sys.argv[3:]
GRCM38 = {f"GCA_000001635.{v}" for v in range(2, 9)}
log = lambda m: print(f"{time.strftime('%F %T')} {m}", file=sys.stderr, flush=True)
op = lambda p: gzip.open(p, "rt") if p.endswith(".gz") else open(p)
M = [l.split("\t")[1] for l in op(GENO) if l[0] not in "#@" and re.match(r"rs\d", l.split("\t")[1] if "\t" in l else "")]
if RETRY and os.path.exists(OUT):   # drop the error rows, ask them again
    keep = [l for l in open(OUT) if "\terror" not in l]
    open(OUT, "w").writelines(keep)
done = {l.split("\t")[1] for l in open(OUT)} if os.path.exists(OUT) else set()
log(f"rs-named markers {len(M)}; already in {OUT}: {len(done)}")
new = not os.path.exists(OUT)
o = open(OUT, "a")
if new:
    o.write("rs\tmarker\tcontig\tstart\n")
n = {"ok": 0, "none": 0, "error": 0}
for k, m in enumerate(M):
    if m in done:
        continue
    rs = re.match(r"rs(\d+)", m).group(1)
    for t in range(3):
        try:
            try:
                d = json.load(urllib.request.urlopen(f"https://www.ebi.ac.uk/eva/webservices/identifiers/v1/clustered-variants/{rs}", timeout=30))
            except urllib.error.HTTPError as h:
                if h.code != 410:
                    raise
                d = json.loads(h.read())   # retired or merged: the body still lists its placements
            P = sorted({(x["data"]["contig"], x["data"]["start"]) for x in d if x["data"].get("assemblyAccession") in GRCM38})
            o.write(f"rs{rs}\t{m}\t{','.join(c for c, _ in P) or 'none'}\t{','.join(str(s) for _, s in P) or 'none'}\n")
            n["ok" if P else "none"] += 1
            break
        except Exception as e:
            err = str(e)[:80]; time.sleep(2 * (t + 1))
    else:
        o.write(f"rs{rs}\t{m}\terror: {err}\terror\n"); n["error"] += 1
    o.flush(); time.sleep(0.1)
    if k % 500 == 0:
        log(f"{k + 1}/{len(M)} {n}")
log(f"done {n}")
