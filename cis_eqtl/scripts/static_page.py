"""A static copy of a page for an email attachment: the DOM as headless Chrome renders it, without scripts,
external links, buttons and the light/dark switch; system fonts only.
Usage: static_page.py <in.html> <out.html> [chrome]
Checks: no <script>, no http(s) reference, every table kept, file under 200 kB.
"""
import os, re, subprocess, sys

IN, OUT = sys.argv[1:3]
CHROME = sys.argv[3] if len(sys.argv) > 3 else "google-chrome"
dom = subprocess.run([CHROME, "--headless=new", "--disable-gpu", "--dump-dom", "file://" + os.path.abspath(IN)],
                     capture_output=True, text=True, timeout=120, check=True).stdout
n_tab = dom.count("<table")
s = re.sub(r"<script\b.*?</script>", "", dom, flags=re.S)
s = re.sub(r"<link\b[^>]*>", "", s)
s = re.sub(r"<button\b.*?</button>", "", s, flags=re.S)
s = re.sub(r"<meta name=\"claude:[^>]*>", "", s)
s = re.sub(r'"(?:Source Serif 4|IBM Plex Sans|IBM Plex Mono)",?', "", s)   # web fonts: fall back to system ones
s = s.replace("<head>", '<head><meta charset="utf-8">', 1)
open(OUT, "w").write(s)
size = os.path.getsize(OUT)
print(f"{OUT}: {size} bytes, tables {s.count('<table')} of {n_tab}", file=sys.stderr)
if "<script" in s or re.search(r"https?://", s) or s.count("<table") != n_tab or n_tab == 0 or size > 200_000:
    sys.exit("FATAL: script or external link left, table lost, or file over 200 kB")
