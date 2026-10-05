"""Place k-mers from a KMC dump onto a FASTA: hits and union span.

KMC stores no positions, so every canonical k-mer of the FASTA is encoded
to a uint64 and looked up in the sorted dump.
Usage: kmer_census.py --kmers <kmc_dump | cut -c1-K> --fasta <fa[.gz]> -k 29 --out <tsv>
"""
import argparse, gzip, sys
import numpy as np
import builtins as _b, gzip as _gz
open = lambda p, m="r", **k: _gz.open(p, m if "b" in m else m.replace("r", "rt").replace("w", "wt"), **k) if str(p).endswith(".gz") else _b.open(p, m, **k)   # .gz read and written transparently

CODE = np.full(256, 255, dtype=np.uint8)
for b, v in zip(b"ACGT", range(4)):
    CODE[b] = CODE[b + 32] = v      # soft-masked lowercase too


def load_kmers(path, k):
    """fixed-width records, decoded a block at a time"""
    rec, blocks = k + 1, []
    with open(path, "rb") as fh:
        while buf := fh.read(rec * 4_000_000):
            if len(buf) % rec:
                buf += fh.read(rec - len(buf) % rec)
            if len(buf) % rec:
                sys.exit(f"FATAL: {path} is not {k}-mers one per line ({len(buf)} bytes left)")
            vals = CODE[np.frombuffer(buf, dtype=np.uint8).reshape(-1, rec)[:, :k]]
            if (vals == 255).any():
                sys.exit("FATAL: non-ACGT character in the k-mer stream; check the cut width")
            code = np.zeros(len(vals), dtype=np.uint64)
            for i in range(k):
                code = (code << np.uint64(2)) | vals[:, i].astype(np.uint64)
            blocks.append(code)
    arr = np.concatenate(blocks) if blocks else np.empty(0, np.uint64)
    arr.sort()
    return arr


def read_fasta(path):
    name, chunks = None, []
    with (gzip.open if path.endswith(".gz") else open)(path, "rb") as fh:
        for line in fh:
            if line.startswith(b">"):
                if name is not None:
                    yield name, b"".join(chunks)
                name, chunks = line[1:].split()[0].decode(), []
            else:
                chunks.append(line.strip())
    if name is not None:
        yield name, b"".join(chunks)


def canonical(seq, k):
    """positions and canonical codes of every ACGT-only k-mer"""
    vals = CODE[np.frombuffer(seq, dtype=np.uint8)]
    n = vals.size - k + 1
    if n <= 0:
        return np.empty(0, np.int64), np.empty(0, np.uint64)
    fwd, rev, bad = np.zeros(n, np.uint64), np.zeros(n, np.uint64), np.zeros(n, bool)
    for i in range(k):
        col = vals[i:i + n]
        bad |= col == 255
        safe = np.where(col == 255, 0, col).astype(np.uint64)
        fwd = (fwd << np.uint64(2)) | safe
        rev |= (np.uint64(3) - safe) << np.uint64(2 * i)
    ok = ~bad
    return np.nonzero(ok)[0], np.minimum(fwd[ok], rev[ok])


def union_span(pos, k):
    """bp covered by [p, p+k), overlaps once"""
    ends = np.maximum.accumulate(pos + k)
    first = np.r_[True, pos[1:] > ends[:-1]]
    seg = np.nonzero(first)[0]
    return int(np.sum(ends[np.r_[seg[1:], pos.size] - 1] - pos[seg]))


ap = argparse.ArgumentParser()
ap.add_argument("--kmers", required=True)
ap.add_argument("--fasta", required=True)
ap.add_argument("-k", type=int, default=29)
ap.add_argument("--out", required=True)
a = ap.parse_args()
if a.k > 31:
    sys.exit("FATAL: k must be <= 31 to fit a uint64")
ref = load_kmers(a.kmers, a.k)
print(f"loaded {ref.size} kmers", file=sys.stderr)
hits = span = total = 0
for name, seq in read_fasta(a.fasta):
    pos, codes = canonical(seq, a.k)
    idx = np.searchsorted(ref, codes)
    idx[idx == ref.size] = 0
    h = pos[ref[idx] == codes]
    hits += h.size; total += len(seq)
    span += union_span(h, a.k) if h.size else 0
    print(f"{name}\tlen={len(seq)}\thits={h.size}", file=sys.stderr)
if not ref.size or not hits or span > total:
    sys.exit(f"FATAL: kmers {ref.size}, hits {hits}, span {span} over {total} bp")
with open(a.out, "w") as fh:
    fh.write(f"metric\tvalue\nhits\t{hits}\nunion_span_bp\t{span}\n")
print(f"hits {hits}   union_span_bp {span}", file=sys.stderr)
