"""The public copy of the commands: pipeline.md from the private code.md, with the paths of one computer and one user replaced.
Usage: pipeline_md.py <code.md> <pipeline.md>
Checks: every replacement matches at least once; the output holds no home path, no user scratch, no Dropbox and no private link.
"""
import re, sys, time

IN, OUT = sys.argv[1:3]
log = lambda m: print(f"{time.strftime('%F %T')} {m}", file=sys.stderr, flush=True)
s = open(IN).read()
REP = [   # (regex, replacement): written without any user's name, so the public script holds none
    (r"ISAAC, one Duo push per day through the ControlMaster socket of `~/\.ssh/config`:", "ISAAC (`ssh isaac` is a host alias for login.isaac.tennessee.edu); `$out` is ours, readable by the UTHSC0007 project: to rerun a step, read its inputs there and write into your own directory:"),
    (r"export TMPDIR=/tmp\n", "export TMPDIR=/tmp\nSCR=/lustre/isaac24/scratch/$USER/tmp/bxd-typer   # temporary files\n"),
    (r"/lustre/isaac24/scratch/[a-z0-9]+/tmp/bxd-typer", "$SCR"),
    (r"\nR=/home/\S+\n", "\nR=$(git rev-parse --show-toplevel)   # this repository\n"),
    (r"\nPM=/home/\S+\n", "\n"),
    (r"\nPG=/home/\S+\n", "\n"),
    (r"git -C /home/\S+/vg worktree add /home/\S+/vg-bxd 4408045ee\ncd /home/\S+/vg-bxd && patch -p1 < /home/\S+/scripts/vg-subchain-score\.patch",
     "git clone https://github.com/vgteam/vg vg-bxd && git -C vg-bxd checkout 4408045ee\ncd vg-bxd && patch -p1 < $R/scripts/vg-subchain-score.patch"),
    (r"\(`/home/\S+/t2t-mouse/code\.md`, Assembly and Pangenome\)", "(Assembly and Pangenome)"),
    (r"node presence of the 143 strains on the PGGB graph \(`\$PM/matrices/143samples\.p1\.median\.bimbam\.gz`, `\$PM/graph_meta/meta_mm10\.tsv`, `\$PG/data/143samples\.pack-list\.tsv`\) and its HMM `\$PG/1_genotype\.py`, copied to ISAAC \(Node coverage\)",
     "node presence of the 143 strains on the PGGB graph (`143samples.p1.median.bimbam.gz`, `meta_mm10.tsv`, `143samples.pack-list.tsv`) and its HMM `1_genotype.py` (panQTL_paper), in `$out/inputs/node_coverage/` on ISAAC (Node coverage)"),
    (r"rsync -a \$PM/\S+ \$PM/\S+ \$PG/\S+ \$PG/\S+ \$I/inputs/node_coverage/\n", ""),
]
for a, b in REP:
    s, n = re.subn(a, lambda m: b, s)
    if n == 0:
        sys.exit(f"FATAL: no match for {a[:80]!r}")
    log(f"replaced {n}x: {a[:70]!r}")
n = len(re.findall(r"\(user (20\d\d-\d\d-\d\d)", s)); s = re.sub(r"\(user (20\d\d-\d\d-\d\d)", r"(decided \1", s); log(f"'(user <date>' -> '(decided <date>': {n}")
bad = [m for m in ("/home/", "Dropbox", "claude.ai", "$PM", "$PG") if m in s] + re.findall(r"/scratch/(?!\$USER)[a-z0-9]+/", s)
if bad:
    sys.exit(f"FATAL: left in the output: {bad}")
s = s.replace("# bxd-typer\n", "# bxd-pangenome-inference pipeline\n\nEvery command that made the results, in order, with the numbers each step printed (indented `#` lines). Generated from our working notes by `scripts/pipeline_md.py`.\n", 1)
open(OUT, "w").write(s)
log(f"wrote {OUT}: {s.count(chr(10))} lines")
