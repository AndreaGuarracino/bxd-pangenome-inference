"""Tissue and status of every downloaded GeneNetwork dataset, for the page.

Reads fetch_gn.py summaries (main, extra), asks the GeneNetwork API for each dataset's tissue and type (cached as
<cache>/<name>.json), counts each dataset's votes in the loci file.
Usage: gn_info.py <cache_dir> <loci.tsv.gz> <out.tsv> <set>=<summary.tsv>...
"""
import csv, json, os, subprocess, sys, time
from collections import Counter
import builtins as _b, gzip as _gz
open = lambda p, m="r", **k: _gz.open(p, m if "b" in m else m.replace("r", "rt").replace("w", "wt"), **k) if str(p).endswith(".gz") else _b.open(p, m, **k)   # .gz read and written transparently

CACHE, LOCI, OUT = sys.argv[1:4]
SETS = [a.split("=", 1) for a in sys.argv[4:]]
os.makedirs(CACHE, exist_ok=True)


def info(name):
    f = f"{CACHE}/{name}.json"
    for k in range(3):                            # GeneNetwork times out now and then
        if os.path.exists(f) and os.path.getsize(f):
            return json.load(open(f))
        r = subprocess.run(["curl", "-s", "-m", "60", "-o", f, f"https://genenetwork.org/api/v_pre1/dataset/{name}"])
        if r.returncode:
            print(f"{name}: curl exit {r.returncode}, try {k + 1}", file=sys.stderr); os.remove(f) if os.path.exists(f) else None; time.sleep(5)
    sys.exit(f"FATAL: {name}: no API answer after 3 tries")


votes = Counter(e.split(":")[0] for r in csv.DictReader(open(LOCI), delimiter="\t") for e in r["evidence"].split(","))
rows, seen = [], set()
for st, path in SETS:
    for r in csv.DictReader(open(path), delimiter="\t"):
        if r["name"] in seen:
            sys.exit(f"FATAL: {r['name']} in two summaries")
        seen.add(r["name"])
        j = info(r["name"])
        if "errors" in j and r["samples"] in ("", "0") and not votes.get(r["name"]):   # names with a dot fail in the API; only for datasets never downloaded
            print(f"WARNING: {r['name']}: no API record, never downloaded (no samples); tissue left unknown", file=sys.stderr)
            j = dict(name=r["name"], tissue="unknown, no API record", dataset_type="")
        if j.get("name") != r["name"] or not j.get("tissue"):
            sys.exit(f"FATAL: {r['name']}: API answer without this name or a tissue: {str(j)[:200]}")
        rows.append([r["id"], r["name"], j["tissue"], j["dataset_type"], r["full_name"], st, r["samples"], r["sequenced"], r["kept"], votes.get(r["name"], 0)])
miss = set(votes) - seen
if miss:
    sys.exit(f"FATAL: datasets with votes but no summary row: {sorted(miss)}")
with open(OUT, "w") as f:
    f.write("id\tname\ttissue\ttype\tfull_name\tset\tsamples\tsequenced\tkept\tvotes\n")
    f.writelines("\t".join(map(str, r)) + "\n" for r in rows)
print(f"datasets {len(rows)}: " + ", ".join(f"{s} {sum(r[5] == s for r in rows)}" for s, _ in SETS) + f"; kept {sum(r[8] == 'yes' for r in rows)}; with votes {sum(r[9] > 0 for r in rows)} ({sum(votes.values())} votes)")
print("tissues: " + ", ".join(f"{t} {n}" for t, n in Counter(r[2] for r in rows).most_common()))
