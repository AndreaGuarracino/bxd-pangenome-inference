#!/usr/bin/env python3
"""Place k-mers from a KMC database onto a FASTA and report windowed counts.

KMC databases store no positions, so we scan the sequence ourselves. Every valid
canonical 29-mer is encoded to a uint64 and looked up in a sorted array dumped
from the KMC database.

Two output modes:
  --bins   count hits per fixed-size window, for mm10 coordinates
  --span   union of [i, i+k) intervals per contig, for founder coordinates
"""
import argparse
import gzip
import sys

import numpy as np

CODE = np.full(256, 255, dtype=np.uint8)
for b, v in zip(b"ACGT", range(4)):
    CODE[b] = v
    CODE[b + 32] = v            # lowercase, soft-masked assemblies


def load_kmers(path, k):
    """Read a fixed-width k-mer stream into a sorted uint64 array.

    Expects one k-mer per line and nothing else, so every record is k+1 bytes.
    Produce it with:  kmc_dump db /dev/stdout | cut -c1-K
    Reading fixed-width lets numpy decode the whole block at once; a per-line
    Python loop over 10^8 k-mers does not finish in reasonable time.
    """
    rec = k + 1
    fh = gzip.open(path, "rb") if path.endswith(".gz") else open(path, "rb")
    blocks = []
    with fh:
        while True:
            buf = fh.read(rec * 4_000_000)
            if not buf:
                break
            if len(buf) % rec:
                extra = fh.read(rec - len(buf) % rec)
                if extra:
                    buf += extra
            rows = np.frombuffer(buf, dtype=np.uint8).reshape(-1, rec)[:, :k]
            vals = CODE[rows]
            if (vals == 255).any():
                sys.exit("non-ACGT character in the k-mer stream; check the cut width")
            code = np.zeros(rows.shape[0], dtype=np.uint64)
            for i in range(k):
                code = (code << np.uint64(2)) | vals[:, i].astype(np.uint64)
            blocks.append(code)
    arr = np.concatenate(blocks) if blocks else np.empty(0, np.uint64)
    arr.sort()
    return arr


def read_fasta(path):
    """Yield (name, uppercase bytes) per record."""
    opener = gzip.open if path.endswith(".gz") else open
    name, chunks = None, []
    with opener(path, "rb") as fh:
        for line in fh:
            if line.startswith(b">"):
                if name is not None:
                    yield name, b"".join(chunks)
                name = line[1:].split()[0].decode()
                chunks = []
            else:
                chunks.append(line.strip())
    if name is not None:
        yield name, b"".join(chunks)


def canonical_codes(seq, k):
    """Return (positions, canonical codes) for every valid k-mer in seq."""
    vals = CODE[np.frombuffer(seq, dtype=np.uint8)]
    n = vals.size - k + 1
    if n <= 0:
        return np.empty(0, np.int64), np.empty(0, np.uint64)

    fwd = np.zeros(n, dtype=np.uint64)
    rev = np.zeros(n, dtype=np.uint64)
    bad = np.zeros(n, dtype=bool)
    for i in range(k):
        col = vals[i:i + n]
        bad |= col == 255
        safe = np.where(col == 255, 0, col).astype(np.uint64)
        fwd = (fwd << np.uint64(2)) | safe
        # reverse complement: complement, and fill from the other end
        rev |= (np.uint64(3) - safe) << np.uint64(2 * i)

    ok = ~bad
    pos = np.nonzero(ok)[0]
    return pos, np.minimum(fwd[ok], rev[ok])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--kmers", required=True,
                    help="fixed-width k-mer stream: kmc_dump db /dev/stdout | cut -c1-K")
    ap.add_argument("--fasta", required=True)
    ap.add_argument("-k", type=int, default=29)
    ap.add_argument("--bins", type=int, default=0, help="window size; 0 disables")
    ap.add_argument("--span", action="store_true", help="report unioned interval span")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    if args.k > 31:
        sys.exit("k must be <= 31 to fit a uint64")

    ref = load_kmers(args.kmers, args.k)
    print(f"loaded {ref.size} kmers", file=sys.stderr)

    skipped_windows = 0
    total_hits = 0
    span_total = 0
    rows = []

    for name, seq in read_fasta(args.fasta):
        pos, codes = canonical_codes(seq, args.k)
        n_possible = max(0, len(seq) - args.k + 1)
        skipped_windows += n_possible - pos.size

        idx = np.searchsorted(ref, codes)
        idx[idx == ref.size] = 0
        hit = ref[idx] == codes
        hpos = pos[hit]
        total_hits += hpos.size

        if args.span and hpos.size:
            span_total += union_span(hpos, args.k)

        if args.bins and hpos.size:
            nb = len(seq) // args.bins + 1
            counts = np.bincount(hpos // args.bins, minlength=nb)
            for w, c in enumerate(counts):
                rows.append((name, w * args.bins, int(c)))
        elif args.bins:
            for w in range(len(seq) // args.bins + 1):
                rows.append((name, w * args.bins, 0))

        print(f"{name}\tlen={len(seq)}\thits={hpos.size}", file=sys.stderr)

    with open(args.out, "w") as fh:
        if args.bins:
            fh.write("contig\twindow_start\tn_kmers\n")
            for name, start, c in rows:
                fh.write(f"{name}\t{start}\t{c}\n")
        else:
            fh.write("metric\tvalue\n")
            fh.write(f"hits\t{total_hits}\n")
            fh.write(f"union_span_bp\t{span_total}\n")
            fh.write(f"skipped_windows\t{skipped_windows}\n")

    print(f"hits={total_hits} union_span_bp={span_total} "
          f"skipped_windows={skipped_windows}", file=sys.stderr)


def union_span(pos, k):
    """Total bp covered by [p, p+k) intervals, counting overlaps once."""
    if pos.size == 0:
        return 0
    starts = pos
    ends = pos + k
    keep_start = np.empty(starts.size, dtype=bool)
    keep_start[0] = True
    keep_start[1:] = starts[1:] > np.maximum.accumulate(ends)[:-1]
    seg = np.nonzero(keep_start)[0]
    seg_end = np.append(seg[1:], starts.size) - 1
    return int(np.sum(np.maximum.accumulate(ends)[seg_end] - starts[seg]))


if __name__ == "__main__":
    main()
