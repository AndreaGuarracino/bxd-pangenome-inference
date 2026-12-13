"""Interactive B/D mosaic page: strains on rows, genome on x, one tab per method.

Usage: mosaic.py <truth.txt> <epochs.txt> <template.html> <out.html> <label|src|method|seg_dir|page_prefix>... [cis=<explore.json>] [anom=<anomalies.json>] [lab=<expr_identify.json>] [ds=<gn_dataset_info.tsv>] [loci=<case_loci.json.gz>] [mh=<manhattan.json.gz>] [gnerr=<gn_errors.json>] [annot=<mm10.annot.json>] [ranno=<region_annot dir>] [rule=<roles.rule.json>] [chry=<chry.json>] [inv=<inv_page.json>] [gnplus=<final GN file with every sequenced strain>] [ids=<label>|<identify.tsv>|<runs.tsv>|<windows.tsv.gz or seg_dir:src:method>]... [dna=<label>|<windows.tsv.gz>]
Coordinates are kept in kb; GeneNetwork is shown as a method, runs of equal markers.
"""
import csv, bisect, glob, json, os, re, shutil, subprocess, sys
from collections import defaultdict
import builtins as _b, gzip as _gz
open = lambda p, m="r", **k: _gz.open(p, m if "b" in m else m.replace("r", "rt").replace("w", "wt"), **k) if str(p).endswith(".gz") else _b.open(p, m, **k)   # .gz read and written transparently

TRUTH, EPO, TPL, OUT = sys.argv[1:5]
CIS = [a[4:] for a in sys.argv[5:] if a.startswith("cis=")]
ANOM = [a[5:] for a in sys.argv[5:] if a.startswith("anom=")]
LAB = [a[4:] for a in sys.argv[5:] if a.startswith("lab=")]
DS = [a[3:] for a in sys.argv[5:] if a.startswith("ds=")]
LOCI = [a[5:] for a in sys.argv[5:] if a.startswith("loci=")]
MH = [a[3:] for a in sys.argv[5:] if a.startswith("mh=")]
RULE = [a[5:] for a in sys.argv[5:] if a.startswith("rule=")]
IDS = [a[4:].split("|") for a in sys.argv[5:] if a.startswith("ids=")]
DNA = [a[4:].split("|") for a in sys.argv[5:] if a.startswith("dna=")]
GNERR = [a[6:] for a in sys.argv[5:] if a.startswith("gnerr=")]
ANNOT = [a[6:] for a in sys.argv[5:] if a.startswith("annot=")]
RANNO = [a[6:] for a in sys.argv[5:] if a.startswith("ranno=")]
CHRY = [a[5:] for a in sys.argv[5:] if a.startswith("chry=")]
INVP = [a[4:] for a in sys.argv[5:] if a.startswith("inv=")]   # Inversions tab data (inv_page.py)
NOGN = {x for a in sys.argv[5:] if a.startswith("nogn=") for x in a[5:].split(",")}
GNPLUS = [a[7:] for a in sys.argv[5:] if a.startswith("gnplus=")]   # the final GN file with every sequenced strain (final-20261204): the GeneNetwork row of a strain GeneNetwork has no column for (user 2026-12-04)


def ids_calls(spec, runs):   # B/D/H calls per run: windows table, or one segment file per run
    out = defaultdict(list)
    if spec.endswith(".tsv.gz"):
        for r in csv.DictReader(open(spec), delimiter="\t"):
            if r["run"] in runs and r["call"] in "BDH":
                out[r["run"]].append([r["chr"][3:], int(r["start"]) // 1000, int(r["end"]) // 1000, "BDH".index(r["call"])])
    else:
        d, src, meth = spec.split(":")
        for q in runs:
            for l in open(f"{d}/{src}.{q}.seg.tsv"):
                m, c, a, b, v = l.rstrip("\n").split("\t")
                if m == meth and v in "BDH":
                    out[q].append([c[3:], int(a) // 1000, int(b) // 1000, "BDH".index(v)])
    return out


def ids_load(lab, idf, runf, calls):   # identity rows not OK, with project, specimen title and calls
    R = {r["run"]: r for r in csv.DictReader(open(runf), delimiter="\t")}
    out = [dict(src=lab, run=r["sample"], project=R.get(r["sample"], {}).get("project", ""), title=R.get(r["sample"], {}).get("title", ""), label=r["title_strain"],
                n=int(r["markers"]), best=r["best"], ba=float(r["best_agree"]), second=r["second"], sa=float(r["second_agree"]),
                own=float(r["expected_agree"]) if r["expected_agree"] else None, v=r["verdict"]) for r in csv.DictReader(open(idf), delimiter="\t") if r["verdict"] != "OK"]
    ok = sorted(float(r["expected_agree"]) for r in csv.DictReader(open(idf), delimiter="\t") if r["verdict"] == "OK")
    med = ok[len(ok) // 2]   # a typical sample of this source against its own label
    for x in out:
        x["med"] = med
    K = ids_calls(calls, {x["run"] for x in out})
    for x in out:
        x["calls"] = K.get(x["run"], [])
    print(f"{lab}: median own agreement of {len(ok)} OK samples {med:.4f}; identity rows not OK {len(out)}, with a run record {sum(bool(x['project']) for x in out)}, with calls {sum(bool(x['calls']) for x in out)}", file=sys.stderr)
    if any(not x["calls"] for x in out):   # listed, shown as text only
        print(f"WARNING: {lab}: runs without calls in {calls}: {[x['run'] for x in out if not x['calls']]}", file=sys.stderr)
    return out
SPECS = [s.split("|") for s in sys.argv[5:] if not s.startswith(("cis=", "anom=", "lab=", "ds=", "loci=", "mh=", "rule=", "ids=", "dna=", "gnerr=", "annot=", "ranno=", "chry=", "nogn=", "gnplus=", "inv="))]
FILES = {x[0]: os.path.basename(x[4]) for x in SPECS if len(x) > 4}   # page file prefix
SPECS = [x[:4] for x in SPECS]
EP = dict(l.split()[:2] for l in open(EPO) if not l.startswith("sample"))
EPB = defaultdict(set)   # epoch by the name before the first '_', for a strain listed under that name only (BXD224 for BXD224_RwwJ)
for k, v in EP.items():
    EPB[k.split("_")[0]].add(v)
CH = [("chr%s" % c, L) for c, L in zip(list(range(1, 20)) + ["X"], (
    195471971, 182113224, 160039680, 156508116, 151834684, 149736546, 145441459, 129401213,
    124595110, 130694993, 122082543, 120129022, 120421639, 124902244, 104043685, 98207768,
    94987271, 90702639, 61431566, 171031299))]
OFF, o = {}, 0
for c, L in CH:
    OFF[c] = o; o += L // 1000
AI = ((43, 102), (160, 186))
CODE = {"B": 0, "D": 1, "H": 2}


def num(s):
    return int(re.match(r"BXD(\d+)", s).group(1))


def dsyear(name):   # the month-year GeneNetwork puts in a dataset name, e.g. "(Mar04)", "Oct19", "(Dec10v2)"; None without one
    m = re.findall(r"(?:Jan|Feb|Mar|Apr|May|Jun|Jul|Aug|Sep|Oct|Nov|Dec)(\d{2})(?!\d)", name)
    if len(set(m)) > 1:
        sys.exit(f"FATAL: dataset name with two years: {name}")
    return (2000 + int(m[0]) if int(m[0]) < 50 else 1900 + int(m[0])) if m else None


BLKBIN = [10_000, 100_000, 500_000, 1_000_000, 2_000_000, 5_000_000, 10_000_000, 20_000_000, 50_000_000]   # block size bins, bp


def load(src, method, path):
    seg = defaultdict(lambda: defaultdict(list))
    for f in glob.glob(f"{path}/{src}.*.seg.tsv"):
        s = os.path.basename(f).split(".")[1]
        for line in open(f):
            m, c, a, b, v = line.rstrip("\n").split("\t")
            if m == method and c in OFF:
                seg[s][c].append((int(a), int(b), v))
    for s in seg:
        for c in seg[s]:
            seg[s][c].sort()
    return seg


hdr, rows, REMOVED = None, [], set()
for line in open(TRUTH):
    if line.startswith(("#", "@")):
        if ": removed columns " in line:   # columns dropped by fix_truth.py
            REMOVED |= {c.strip() for c in line.split(": removed columns ")[1].split(",")}
        continue
    f = line.rstrip("\n").split("\t")
    if hdr is None:
        hdr = f
    else:
        rows.append(("chr" + f[0], int(round(float(f[3]) * 1e6)), f))
col = {h: j for j, h in enumerate(hdr)}

arms = [(lab, load(src, m, p)) for lab, src, m, p in SPECS]
sets = [set(a) for _, a in arms]
if not sets[0] or any(not sets[0] <= x for x in sets):
    sys.exit(f"FATAL: methods miss strains of the first: {sorted(set.union(*sets) - set.intersection(*sets))}")
for lab, a in arms:                               # extra strains of a method are dropped
    if set(a) - sets[0]:
        print(f"{lab}: dropped {len(set(a) - sets[0])} strains not in the first method: {sorted(set(a) - sets[0])}", file=sys.stderr)
        for q in set(a) - sets[0]:
            del a[q]
strains = sorted(sets[0], key=lambda s: (num(s), s))
print(f"columns removed from the truth: {sorted(REMOVED)}", file=sys.stderr)
tcol = {s: None if "Cep290" in s else col.get(s.split("_")[0]) for s in strains}
for s in strains:
    if s not in EP and len(EPB.get(s.split("_")[0], ())) == 1:
        EP[s] = next(iter(EPB[s.split("_")[0]]))
bad = [s for s in strains if s not in EP or (tcol[s] is None and "Cep290" not in s and s.split("_")[0] not in REMOVED | NOGN)]
if bad:
    sys.exit(f"FATAL: no epoch or no GeneNetwork column for {bad}")
if NOGN - {s.split("_")[0] for s in strains if tcol[s] is None}:
    sys.exit(f"FATAL: nogn= names a strain that is not shown or has a GeneNetwork column: {sorted(NOGN - {s.split('_')[0] for s in strains if tcol[s] is None})}")
print(f"strains without a GeneNetwork column (nogn=): {sorted(s for s in strains if s.split('_')[0] in NOGN)}", file=sys.stderr)

# GeneNetwork as one more arm: runs of equal calls between markers
gn = defaultdict(lambda: defaultdict(list))
for s in strains:
    j = tcol[s]
    if j is None:
        continue
    for c, p, f in sorted(rows, key=lambda r: (r[0], r[1])):
        v, L = f[j], gn[s][c]
        if v not in CODE:
            continue
        if L and L[-1][2] == v:
            L[-1] = (L[-1][0], p, v)
        else:
            L.append((p, p, v))
FILL = set()
if GNPLUS:   # strains without a GeneNetwork column: their column of the final GN file with every sequenced strain (our final calls at the GeneNetwork markers), flagged in the page
    gp = [l.rstrip("\n").split("\t") for l in open(GNPLUS[0]) if l[0] not in "#@"]
    for s in strains:
        if tcol[s] is not None:
            continue
        x = "BXD24_Cep290" if "Cep290" in s else s.split("_")[0]
        if x not in gp[0]:
            sys.exit(f"FATAL: {s} has neither a GeneNetwork column nor a column in {GNPLUS[0]}")
        j = gp[0].index(x)
        for r in sorted(gp[1:], key=lambda r: ("chr" + r[0], round(float(r[3]) * 1e6))):
            c, v = "chr" + r[0], r[j]
            if v not in CODE or c not in OFF:
                continue
            p, L = round(float(r[3]) * 1e6), gn[s][c]
            if L and L[-1][2] == v:
                L[-1] = (L[-1][0], p, v)
            else:
                L.append((p, p, v))
        FILL.add(s)
    print(f"GeneNetwork row from the final GN file for {len(FILL)} strains without a column: {sorted(FILL)}", file=sys.stderr)
arms.append(("GeneNetwork", gn))

data = dict(dnalab=DNA[0][0] if DNA else None, chroms=[[c, L // 1000, OFF[c]] for c, L in CH], strains=[], arms=[], anom=json.load(open(ANOM[0])) if ANOM else None, lab=json.load(open(LAB[0])) if LAB else None,
            ds={r["name"]: [r["id"], r["tissue"], r["full_name"], r["set"], r["samples"] or "0", r["sequenced"] or "0", r["kept"], int(r["votes"]), dsyear(r["full_name"])] for r in csv.DictReader(open(DS[0]), delimiter="\t")} if DS else None,
            loci=json.load(open(LOCI[0])) if LOCI else None, mh=json.load(open(MH[0])) if MH else None, rule=json.load(open(RULE[0])) if RULE else None, ids=[x for a in IDS for x in ids_load(*a)],
            chry=json.load(open(CHRY[0])) if CHRY else None)
for s in strains:
    n = num(s)
    data["strains"].append(dict(id=s, name="BXD24-Cep290" if "Cep290" in s else s.split("_")[0],
                                group="AI" if any(a <= n <= b for a, b in AI) else "F2", epoch=EP.get(s), gn=tcol[s] is not None, gnfill=s in FILL))
# independent DNA (other animals): B/D windows per strain
DW = defaultdict(list)
if DNA:
    for r in csv.DictReader(open(DNA[0][1]), delimiter="\t"):
        if r["call"] in ("B", "D"):
            DW[r["strain"]].append((r["chr"], (int(r["start"]) + int(r["end"])) // 2, r["call"]))
    print(f"{DNA[0][0]}: B/D windows {sum(map(len, DW.values()))} in {len(DW)} strains", file=sys.stderr)
for lab, seg in arms:
    A = dict(label=lab, segs=[], mism=[], conc=[], brk=[], called=[], tot=[0, 0, 0], files=FILES.get(lab), dna=[0, 0])
    BL = defaultdict(list)   # group -> interior block sizes: B/D segments merged while the call stays, both ends at a B/D switch
    for s in strains:
        flat, mm, ok, n, brk, bp, pairs = [], [], 0, 0, 0, 0, 0
        for c in OFF:
            L = seg[s].get(c, [])
            bd = [x[2] for x in L if x[2] in ("B", "D")]   # breakpoints: B to D changes; an H tract in between is not one
            brk += sum(1 for x, y in zip(bd, bd[1:]) if x != y)
            bl = []
            for a, b, v in (x for x in L if x[2] in ("B", "D")):
                if bl and bl[-1][2] == v:
                    bl[-1][1] = b
                else:
                    bl.append([a, b, v])
            BL[data["strains"][strains.index(s)]["group"]] += [b - a + 1 for a, b, _ in bl[1:-1]]
            for a, b, v in L:
                bp += b - a + 1
                flat += [OFF[c] + a // 1000, OFF[c] + b // 1000, CODE[v]]
        j = tcol[s]
        if j is not None and lab != "GeneNetwork":
            idx = {c: [x[0] for x in seg[s].get(c, [])] for c in OFF}
            for c, p, f in rows:
                t = f[j]
                if t not in ("B", "D") or c not in OFF:
                    continue
                pairs += 1
                k = bisect.bisect_right(idx[c], p) - 1
                if k >= 0 and seg[s][c][k][1] >= p and seg[s][c][k][2] in ("B", "D"):   # an H call is not compared with GN's B or D
                    n += 1
                    if seg[s][c][k][2] == t:
                        ok += 1
                    else:
                        mm.append(OFF[c] + p // 1000)
        A["segs"].append(flat); A["mism"].append(mm); A["brk"].append(brk)
        A["conc"].append(round(ok / n, 4) if n else None)
        A["called"].append(round(bp / 2_633_776_672, 4))
        A["tot"] = [A["tot"][0] + pairs, A["tot"][1] + n, A["tot"][2] + ok]
        W = DW.get(s.split("_")[0], []) if "Cep290" not in s else []
        for c, p, t in W:   # a window counts where the method calls B or D at its middle
            L = seg[s].get(c, [])
            k = bisect.bisect_right([x[0] for x in L], p) - 1
            if k >= 0 and L[k][1] >= p and L[k][2] in ("B", "D"):
                A["dna"][0] += 1; A["dna"][1] += L[k][2] == t
    A["blk"] = {g: [len(v), sorted(v)[len(v) // 2] if v else None, [sum(1 for x in v if lo <= x < hi) for lo, hi in zip([0] + BLKBIN, BLKBIN + [10 ** 10])]] for g, v in sorted(BL.items())}
    if any(sum(h) != n for n, _, h in A["blk"].values()):
        sys.exit(f"FATAL: {lab}: block size bins do not add up")
    print(f"{lab}: interior blocks " + "; ".join(f"{g} {n}, median {m / 1e6 if m else 0:.2f} Mb" for g, (n, m, _) in A["blk"].items()), file=sys.stderr)
    data["arms"].append(A)
    print(f"{lab}: {len(strains)} strains, {sum(len(x) for x in A['segs']) // 3} segments, "
          f"{sum(len(x) for x in A['mism'])} disagreements" + (f"; {DNA[0][0]} {A['dna'][1]} of {A['dna'][0]}" if DNA else ""), file=sys.stderr)
    if DNA and A["dna"][0] == 0:
        sys.exit(f"FATAL: {lab}: no {DNA[0][0]} window compared")

for A in data["arms"]:
    if len(A["segs"]) != len(strains) or not any(A["segs"]):
        sys.exit(f"FATAL: {A['label']}: {len(A['segs'])} strains, expected {len(strains)}")
    if A["label"] != "GeneNetwork" and sum(map(len, A["mism"])) != A["tot"][1] - A["tot"][2]:
        sys.exit(f"FATAL: {A['label']}: disagreements do not equal called minus correct")
# compact payload, nothing lost: segments as gap from the previous end, length, call;
# disagreeing markers as gaps between indices into the sorted marker list mk
mk = sorted({OFF[c] + p // 1000 for c, p, f in rows if c in OFF})
mi = {m: i for i, m in enumerate(mk)}
orig = [(A["segs"], [sorted(x) for x in A["mism"]]) for A in data["arms"]]
for A in data["arms"]:
    A["mism"] = [[j - (L[k - 1] if k else 0) for k, j in enumerate(L)] for L in ([mi[m] for m in sorted(x)] for x in A["mism"])]
    A["segs"] = [[v for k in range(0, len(f), 3) for v in (f[k] - (f[k - 2] if k else 0), f[k + 1] - f[k], f[k + 2])] for f in A["segs"]]
data["mk"] = [mk[0]] + [y - x for x, y in zip(mk, mk[1:])]
for A, (sg, mm) in zip(data["arms"], orig):      # decode as the page does: must give back the originals
    dec = []
    for f in A["segs"]:
        o, e = [], 0
        for k in range(0, len(f), 3):
            a = e + f[k]; e = a + f[k + 1]; o += [a, e, f[k + 2]]
        dec.append(o)
    dm = [[mk[j] for j in __import__("itertools").accumulate(L)] for L in A["mism"]]
    if dec != sg or dm != mm:
        sys.exit(f"FATAL: {A['label']}: compact encoding does not decode to the original segments or markers")
print(f"compact encoding decodes exactly for {len(orig)} arms", file=sys.stderr)
cisname = os.path.basename(OUT).replace(".html", ".cis.json")   # explorer data beside the page, fetched by it
if CIS:
    cj = json.load(open(CIS[0]))
    json.dump(cj, open(os.path.join(os.path.dirname(OUT), cisname), "w"), separators=(",", ":"))
    print(f"wrote {cisname}: {os.path.getsize(os.path.join(os.path.dirname(OUT), cisname))} bytes, {len(cj['probes'])} probe sets", file=sys.stderr)
data["annot"] = json.load(open(ANNOT[0])) if ANNOT else None   # centromeres, segdups, complex loci (genome_annot.py)
data["gnerr"] = json.load(open(GNERR[0])) if GNERR else None   # GN errors tab: corrections applied, candidates
if GNERR and DS:   # per run: years of the datasets voting with the DNA and with GN between the flanks
    for r, V in zip(data["gnerr"]["cand"], data["gnerr"]["votes"]):
        f0, f1 = int(r["prev_agree"] or r["start"]) / 1e6, int(r["next_agree"] or r["end"]) / 1e6
        Y = {k: sorted({data["ds"][data["gnerr"]["dsn"][v[0]]][8] for v in V if f0 <= v[2] <= f1 and v[3] == r[k]} - {None}) for k in ("dna", "gn")}
        if any(v[3] not in ("B", "D") for v in V):
            sys.exit(f"FATAL: a vote call is not B or D in run {r['strain']} chr{r['chr']}")
        r["years"] = " / ".join((f"{y[0]}-{y[-1]}" if len(y) > 1 and y[0] != y[-1] else str(y[0])) if y else "-" for y in (Y["dna"], Y["gn"])) if Y["dna"] or Y["gn"] else ""
    print(f"dataset years: {sum(v[8] is not None for v in data['ds'].values())} of {len(data['ds'])} datasets dated; runs with dated votes "
          f"{sum(bool(r['years']) for r in data['gnerr']['cand'])}; undated: {[k for k, v in data['ds'].items() if v[8] is None]}", file=sys.stderr)
if GNERR:   # per-run cis-eQTL votes beside the page, fetched on the first row click
    gv = os.path.basename(OUT).replace(".html", ".gnvotes.json")
    json.dump(dict(dsn=data["gnerr"].pop("dsn"), votes=data["gnerr"].pop("votes"), gm=data["gnerr"].pop("gm")), open(os.path.join(os.path.dirname(OUT), gv), "w"), separators=(",", ":"))
    data["gnerr"]["votes_url"] = gv
    ex = data["gnerr"].pop("expr")   # per-chromosome expression, fetched for the strip plot
    for c, T in ex["chr"].items():
        json.dump(dict(strains=ex["strains"], t=T), open(os.path.join(os.path.dirname(OUT), gv.replace(".gnvotes.", f".gnexpr.{c}.")), "w"), separators=(",", ":"))
    data["gnerr"]["expr_url"] = gv.replace(".gnvotes.", ".gnexpr.CHR.")
    print(f"wrote {len(ex['chr'])} expression files {data['gnerr']['expr_url']}", file=sys.stderr)
    if RANNO:   # genes, segdups, repeats per chromosome, fetched by Error detail
        for f in sorted(glob.glob(f"{RANNO[0]}/chr*.json")):
            shutil.copy(f, os.path.join(os.path.dirname(OUT), gv.replace(".gnvotes.", f".ranno.{os.path.basename(f)[:-5]}.")))
        data["gnerr"]["ranno_url"] = gv.replace(".gnvotes.", ".ranno.CHR.")
        print(f"copied {len(glob.glob(f'{RANNO[0]}/chr*.json'))} region annotation files", file=sys.stderr)
    print(f"wrote {gv}: {os.path.getsize(os.path.join(os.path.dirname(OUT), gv))} bytes", file=sys.stderr)
if INVP: data["inv"] = json.load(open(INVP[0]))
html = open(TPL).read().replace("__DATA__", json.dumps(data, separators=(",", ":"))).replace("__CIS__", json.dumps(cisname) if CIS else "null")
if len(html) > 16_000_000:
    sys.exit(f"FATAL: page {len(html)} bytes, over the 16 MB artifact limit")
# the page's script must parse: a broken page publishes silently otherwise
js = html[html.index("<script>") + 8:html.rindex("</script>")]
r = subprocess.run(["node", "--check", "-"], input=js, capture_output=True, text=True) if shutil.which("node") else None
if r is None:
    print("node not found: page script syntax NOT checked", file=sys.stderr)
elif r.returncode:
    sys.exit("FATAL: page script does not parse: " + next((l for l in r.stderr.splitlines() if "Error" in l), r.stderr[-300:]))
open(OUT, "w").write(html)
print(f"wrote {OUT} {len(html)} bytes", file=sys.stderr)
