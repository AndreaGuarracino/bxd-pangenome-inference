"""GeneNetwork geno: marker gaps, breakpoints and rate per epoch, H rate."""
import re, statistics as st, sys
from collections import defaultdict
import builtins as _b, gzip as _gz
open = lambda p, m="r", **k: _gz.open(p, m if "b" in m else m.replace("r", "rt").replace("w", "wt"), **k) if str(p).endswith(".gz") else _b.open(p, m, **k)   # .gz read and written transparently

AI = ((43, 102), (160, 186))
hdr, rows = None, []
for line in open(sys.argv[1]):
    if line.startswith(("#", "@")):
        continue
    f = line.rstrip("\n").split("\t")
    if hdr is None:
        hdr = f
    else:
        rows.append(f)
if len(rows) < 1000 or len(hdr) < 100:
    sys.exit(f"FATAL: {len(rows)} markers, {len(hdr)} columns: not a GeneNetwork geno")
chrs = defaultdict(list)
for f in rows:
    chrs[f[0]].append((int(round(float(f[3]) * 1e6)), f))
span, gaps = 0, []
for v in chrs.values():
    v.sort(key=lambda x: x[0])
    span += v[-1][0] - v[0][0]
    gaps += [v[i+1][0] - v[i][0] for i in range(len(v) - 1)]
print(f"chromosomes {len(chrs)}  markers {len(rows)}  covered span {span/1e6:.1f} Mb  median gap {st.median(gaps)} bp")
for t in (500_000, 1_000_000):
    s = [g for g in gaps if g > t]
    print(f"  gaps > {t/1000:>5.0f} kb: {len(s):>5d} gaps, {sum(s)/1e6:>7.1f} Mb = {100*sum(s)/span:.1f}%")
print(f"largest gap {max(gaps)/1e6:.1f} Mb")

brk, hr = defaultdict(list), []
for j, name in enumerate(hdr):
    m = re.match(r"BXD0*(\d+)", name)
    if j < 4 or name.endswith("F1") or not m:
        continue
    nb = nh = n = 0
    for v in chrs.values():
        prev = None
        for _, f in v:
            n += 1; nh += f[j] == "H"
            if f[j] in ("B", "D"):
                nb += prev is not None and f[j] != prev
                prev = f[j]
    k = int(m.group(1))
    brk["advanced_intercross" if any(a <= k <= b for a, b in AI) else "F2_derived"].append(nb)
    hr.append(nh / n)
for e, v in sorted(brk.items()):
    print(f"  {e:<20s} n={len(v):>3d} median={st.median(v):>4.0f}")
print(f"median H rate {100*st.median(hr):.2f}%")
