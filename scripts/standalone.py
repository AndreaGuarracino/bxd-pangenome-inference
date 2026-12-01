"""One self-contained HTML of the page for the repository: the side files it fetches (expression, votes, region annotation, downloads) are
embedded in the page, and fetch() of those names reads the embedded copy, so the file opens from disk (file://), where a browser blocks
reading the files beside it.
Usage: standalone.py <page.html> <out.html> <side file>...
Checks: every side file name the page refers to is embedded once; no embedded text holds a closing script tag.
"""
import html, os, sys, time

PAGE, OUT, SIDE = sys.argv[1], sys.argv[2], sys.argv[3:]
log = lambda m: print(f"{time.strftime('%F %T')} {m}", file=sys.stderr, flush=True)
s = open(PAGE).read()
names = [os.path.basename(f) for f in SIDE]
if len(set(names)) != len(names):
    sys.exit("FATAL: two side files with one name")
blocks = []
for f, n in zip(SIDE, names):
    t = open(f).read()
    if "</script" in t.lower():
        sys.exit(f"FATAL: {f} holds a closing script tag")
    blocks.append(f'<script type="text/plain" data-file="{html.escape(n)}">{t}</script>')
shim = ('<script>(() => { const F = {}; document.querySelectorAll("script[data-file]").forEach(x => F[x.dataset.file] = x.textContent);'
        ' const f0 = window.fetch.bind(window); window.fetch = (u, o) => { const k = decodeURIComponent(String(u).split("?")[0].split("/").pop());'
        ' return k in F ? Promise.resolve(new Response(F[k], { status: 200 })) : f0(u, o); }; })();</script>')
i = s.index("<script>")   # before the page's first script: the shim must replace fetch before the page uses it
out = s[:i] + "\n".join(blocks) + "\n" + shim + "\n" + s[i:]
open(OUT, "w").write(out)
log(f"embedded {len(names)} side files ({sum(os.path.getsize(f) for f in SIDE) / 1e6:.1f} MB); wrote {OUT} ({len(out.encode()) / 1e6:.1f} MB)")
