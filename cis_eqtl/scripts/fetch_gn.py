"""Download GeneNetwork expression datasets once, as files: whole-dataset CSV and trait positions from the API.

Per dataset in candidates.json (one per experiment, ProbeFreezeId): sample_data/<name>.csv (one row per sample, one column
per probe set) and traits/<name>.json (mm10 positions), then write <name>.expr.tsv in the layout of the GeneNetwork
download (ProbeSet, 13 annotation columns, then samples), keeping samples with at least one value.
summary.tsv: samples, BXD strains, strains we sequenced, probe sets, positions; kept when sequenced >= MIN.
Usage: fetch_gn.py <candidates.json> <out_dir> <strains142.txt> <min_sequenced>
"""
import csv, json, os, subprocess, sys
import builtins as _b, gzip as _gz
open = lambda p, m="r", **k: _gz.open(p, m if "b" in m else m.replace("r", "rt").replace("w", "wt"), **k) if str(p).endswith(".gz") else _b.open(p, m, **k)   # .gz read and written transparently
CAND, OD, SEQ, MIN = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
API = "https://genenetwork.org/api/v_pre1"
seq = {l.strip() for l in open(SEQ)}
os.makedirs(OD, exist_ok=True)
csv.field_size_limit(10 ** 9)


def get(url, out):
    for k in range(3):                            # GeneNetwork times out now and then
        r = subprocess.run(["curl", "-s", "--max-time", "3600", "-o", out, "-w", "%{http_code}", url], capture_output=True, text=True)
        if r.stdout == "200" and os.path.getsize(out) > 200:
            return True
        print(f"  attempt {k + 1} failed: HTTP {r.stdout}, {os.path.getsize(out) if os.path.exists(out) else 0} bytes", file=sys.stderr)
    return False


s = open(f"{OD}/summary.tsv", "w")
s.write("id\tname\tsamples\tbxd\tsequenced\tprobes\tpositions\tkept\tfull_name\n")
for d in json.load(open(CAND)):
    n, tsv = d["Short_Abbreviation"], f"{OD}/{d['Short_Abbreviation']}.expr.tsv"
    if not os.path.exists(tsv):
        c, t = f"{OD}/{n}.csv", f"{OD}/{n}.traits.json"
        if not (get(f"{API}/sample_data/{n}.csv", c) and get(f"{API}/traits/{n}.json", t)):
            print(f"FAILED {d['Id']} {n}", file=sys.stderr)
            s.write(f"{d['Id']}\t{n}\t\t\t\t\t\tdownload failed\t{d['FullName']}\n")
            continue
        rows = list(csv.reader(open(c)))
        hdr, rows = rows[0], [r for r in rows[1:] if any(x not in ("", "x", "NA") for x in r[1:])]
        with open(tsv, "w") as o:
            o.write("\t".join(["ProbeSet"] + [f"a{k}" for k in range(1, 14)] + [r[0] for r in rows]) + "\n")
            for j, p in enumerate(hdr[1:], 1):
                o.write("\t".join([p] + [""] * 13 + [r[j] if r[j] not in ("NA",) else "" for r in rows]) + "\n")
        os.remove(c)                              # the TSV holds every value of the CSV
    samples = open(tsv).readline().rstrip("\n").split("\t")[14:]
    probes = sum(1 for _ in open(tsv)) - 1
    T = json.load(open(f"{OD}/{n}.traits.json"))
    bxd = [x for x in samples if x.startswith("BXD")]
    ns = len(set(bxd) & seq)
    s.write(f"{d['Id']}\t{n}\t{len(samples)}\t{len(bxd)}\t{ns}\t{probes}\t{sum(1 for x in T if x.get('Mb'))}\t{'yes' if ns >= MIN else 'no'}\t{d['FullName']}\n")
    s.flush()
    print(f"{d['Id']} {n}: samples {len(samples)}, BXD {len(bxd)}, sequenced {ns}, probe sets {probes}", file=sys.stderr)
s.close()
