#!/usr/bin/env python3
# Target sequences of the array probe sets inside the inversions with q < 0.05 in inv_expr.tsv (user 2026-12-11: check probe SNP artifacts).
# GN's trait page (https://genenetwork.org/show_trait) holds each probe set's target sequence in its BLAT link (userSeq=); RNA-seq datasets have none and are skipped.
# Output: one record per GN FASTA record, named <probe set>|<index>|<GN record name>.
# Check: every sequence holds A, C, G, T, N only; a probe set without a sequence stops the run (FATAL) unless it is a TC* transcript cluster (listed in <out.fa>.missing.tsv).
# Usage: probe_seqs.py <repo> <inv_expr.tsv.gz> <out.fa>
import sys, csv, re, subprocess, urllib.parse, time, gzip
R, inv, out = sys.argv[1:4]
want = {}
for r in csv.DictReader(gzip.open(inv, "rt"), delimiter="\t"):
    if r["region"] == "inside" and float(r["q_BH"]) < 0.05 and "rna-seq" not in r["dataset_name"].lower() and "rnaseq" not in r["dataset_name"].lower():
        want.setdefault(r["probe"], r["dataset"])
print(f"array probe sets inside with q < 0.05: {len(want)}", file=sys.stderr)
seqs, bad = {}, []
for i, (p, ds) in enumerate(sorted(want.items())):
    url = f"https://genenetwork.org/show_trait?trait_id={urllib.parse.quote(p)}&dataset={urllib.parse.quote(ds)}"
    h = subprocess.run(["curl", "-s", "-m", "120", url], capture_output=True, text=True).stdout
    m = re.search(r"userSeq=([A-Za-z0-9%_.\-]+)", h)   # FASTA text: the target sequence, then (Affymetrix 3' arrays) each 25-mer probe as its own record
    rec = [x.split("\n", 1) for x in urllib.parse.unquote(m.group(1)).split(">") if x.strip()] if m else []
    rec = [(n.strip(), re.sub(r"\s", "", q).upper()) for n, q in (r if len(r) == 2 else (r[0], "") for r in rec)]
    if not rec or any(not re.fullmatch(r"[ACGTN]+", q) for _, q in rec): bad.append(f"{ds}:{p}"); print(f"{i + 1}/{len(want)} {ds} {p}: no sequence", file=sys.stderr); continue
    seqs[p] = rec; print(f"{i + 1}/{len(want)} {ds} {p}: {len(rec)} records, {sum(len(q) for _, q in rec)} bp", file=sys.stderr); time.sleep(0.5)
with open(out, "w") as o:
    for p, rec in seqs.items(): o.write("".join(f">{p}|{j}|{n}\n{q}\n" for j, (n, q) in enumerate(rec)))
print(f"sequences {len(seqs)}, failed {len(bad)}", file=sys.stderr)
open(out + ".missing.tsv", "w").write("dataset\tprobe\n" + "".join(x.replace(":", "\t", 1) + "\n" for x in bad))   # GN shows no sequence for them (2026-12-11: the Affymetrix MTA/Clariom TC* transcript clusters)
if bad and any(not x.split(":", 1)[1].startswith("TC") for x in bad): sys.exit(f"FATAL: no sequence for probe sets other than TC* transcript clusters: {[x for x in bad if not x.split(':', 1)[1].startswith('TC')]}")
