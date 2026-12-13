#!/usr/bin/env python3
# Which DBA/2J HiFi files to put next to the 1908M ONT R10 in the reassembly (user 2026-12-12: our HiFi only, or ours + the best of theirs; do not mix mice).
# Reads the GRCm39 BAMs of lr_sv.sh (lrsv/<name>.bam, one per fastq of lr_sv.fq.tsv).
# Mode qc <name>: samtools stats + idxstats of one BAM -> lrsv/<name>.qc.tsv: reads, unmapped share, mismatch rate (vs GRCm39, the same DBA/2J-vs-GRCm39 differences for
#   every file, so the rate compares read accuracy between files), chrX and chrY share of mapped bases (sex check: 494F must have ~0 chrY).
# Mode call <chunk>: bcftools mpileup + call on one 10 Mb window of chr1-19, X, every HiFi file one sample, the 4 ONT R10 files of 1908M one sample (R9 left out)
#   -> lrsv/gt/<chunk>.vcf.gz (variant sites only). Several jobs may share the windows (lrsv/gt/<chunk>.vcf.gz.lock claims one).
# Mode sum: for each pair of samples, sites where both have depth >= 6 and genotype quality >= 20: share with different genotypes -> lrsv/hifi_dist.tsv.
#   Two files of one mouse differ only by errors, two mice also by their own mutations; the files closest to 1908M ONT R10 are the HiFi of the mouse of the ONT.
import subprocess as sp, sys, os, gzip, itertools, time
X = "/lustre/isaac24/scratch/aguarra1/tmp/bxd-typer"; CT = "/lustre/isaac24/proj/UTHSC0007/guarracino/condatools/pggb/0.7.4/bin"
REF = "/lustre/isaac24/proj/UTHSC0007/guarracino/t2t-mouse/assemblies/mm39.fa.gz"; W = 10_000_000; CHR = [f"chr{i}" for i in range(1, 20)] + ["chrX"]
def log(*a): print(time.strftime("%F %T"), *a, flush=True)
def die(m): log("FATAL:", m); sys.exit(1)
def run(c): log("run", c); return sp.run(c, shell=True, check=True, capture_output=True, text=True, executable="/bin/bash").stdout
os.chdir(X)
sets = [l.split("\t")[:2] for l in open("lr_sv.fq.tsv").read().splitlines()]
def sample(n, p): return None if p == "map-ont" and ("run7" in n or "kidney" in n) else ("ont_1908M_R10" if p == "map-ont" else n)
def chunks(): return [(c, s, min(s + W, L)) for c, L in (l.split("\t")[:2] for l in open(REF + ".fai")) if c in CHR for L in [int(L)] for s in range(0, L, W)]
mode = sys.argv[1]
if mode == "qc":
    n = sys.argv[2]; b = f"lrsv/{n}.bam"
    sn = {l.split("\t")[1].rstrip(":"): l.split("\t")[2] for l in run(f"{CT}/samtools stats -@ 4 {b} | grep ^SN").splitlines()}
    idx = {l.split("\t")[0]: int(l.split("\t")[2]) for l in run(f"{CT}/samtools idxstats {b}").splitlines()}
    tot = sum(idx.values()); r = int(sn["raw total sequences"]); um = int(sn["reads unmapped"])
    if r == 0 or tot == 0: die(f"{n}: {r} reads, {tot} mapped")
    row = [n, r, round(um / r, 5), sn["error rate"], round(idx.get("chrX", 0) / tot, 5), round(idx.get("chrY", 0) / tot, 6)]
    open(f"lrsv/{n}.qc.tsv", "w").write("\t".join(map(str, row)) + "\n"); log("qc", *row)
elif mode == "call":
    c, s, e = chunks()[int(sys.argv[2]) - 1]; os.makedirs("lrsv/gt", exist_ok=True); o = f"lrsv/gt/{sys.argv[2]}.vcf.gz"
    if os.path.exists(o): log("skip", o, "exists"); sys.exit(0)
    try: os.mkdir(o + ".lock")   # one job per window when several jobs share the windows; after a killed job remove the locks of windows without a VCF
    except FileExistsError: log("skip", o, "taken by another job"); sys.exit(0)
    rg = "".join(f"*\tlrsv/{n}.bam\t{sample(n, p)}\n" for n, p in sets if sample(n, p))
    open(f"lrsv/gt/{sys.argv[2]}.rg.tsv", "w").write(rg)
    bams = " ".join(f"lrsv/{n}.bam" for n, p in sets if sample(n, p))
    run(f"{CT}/bcftools mpileup -Ou -f {REF} -r {c}:{s + 1}-{e} -q 20 -Q 20 -a AD,DP -d 1000 --read-groups lrsv/gt/{sys.argv[2]}.rg.tsv {bams}"
        f" | {CT}/bcftools call -m -v -Oz -o {o}.tmp && mv {o}.tmp {o}")
    k = int(run(f"{CT}/bcftools query -l {o} | wc -l"))
    if k != len(set(filter(None, (sample(n, p) for n, p in sets)))): die(f"{o}: {k} samples")
    log("call", c, s, e, run(f"{CT}/bcftools view -H {o} | wc -l").strip(), "variant sites")
elif mode == "sum":
    N = len(chunks()); miss = [i for i in range(1, N + 1) if not os.path.exists(f"lrsv/gt/{i}.vcf.gz")]
    if miss: die(f"{len(miss)} of {N} chunks missing, first {miss[:5]}")
    def tally(lines, both, diff, het):
        for l in lines:
            g = [x.split(":") for x in l.rstrip("\t").split("\t")]
            ok = [x[0].replace("|", "/") if x[1] not in (".", "") and x[2] not in (".", "") and int(x[1]) >= 6 and int(x[2]) >= 20 and "." not in x[0] else None for x in g]
            for a, x in enumerate(ok):
                if x and len(set(x.split("/"))) > 1: het[a] = het.get(a, 0) + 1
            for a, b in itertools.combinations(range(len(ok)), 2):
                if ok[a] and ok[b]:
                    both[a, b] = both.get((a, b), 0) + 1
                    if sorted(ok[a].split("/")) != sorted(ok[b].split("/")): diff[a, b] = diff.get((a, b), 0) + 1
    # known answer: site 1 samples 0,1 equal 1/1, sample 2 0/0 -> (0,2),(1,2) differ; site 2 sample 1 depth 5 is dropped, sample 2 het 1|0 = 0/1 of sample 0
    t = ({}, {}, {}); tally(["1/1:10:50\t1/1:8:40\t0/0:9:30\t", "0/1:10:50\t1/1:5:99\t1|0:7:20\t"], *t)
    if t != ({(0, 1): 1, (0, 2): 2, (1, 2): 1}, {(0, 2): 1, (1, 2): 1}, {0: 1, 2: 1}): die(f"tally known answer: {t}")
    S = run(f"{CT}/bcftools query -l lrsv/gt/1.vcf.gz").split(); both = {}; diff = {}; het = {}; nsite = 0
    for i in range(1, N + 1):
        L = run(f"{CT}/bcftools query -i 'TYPE=\"snp\"' -f '[%GT:%DP:%GQ\\t]\\n' lrsv/gt/{i}.vcf.gz").splitlines(); nsite += len(L)
        if run(f"{CT}/bcftools query -l lrsv/gt/{i}.vcf.gz").split() != S: die(f"chunk {i}: other samples")
        tally(L, both, diff, het)
    if not both: die("no comparable sites")
    with open("lrsv/hifi_dist.tsv", "w") as o:
        o.write("sample_a\tsample_b\tsites_both\tsites_different\tshare_different\n")
        for (a, b), n in sorted(both.items()): o.write(f"{S[a]}\t{S[b]}\t{n}\t{diff.get((a, b), 0)}\t{diff.get((a, b), 0) / n:.6f}\n")
    log("sum", nsite, "SNP sites,", len(both), "pairs; heterozygous calls per sample:", {S[a]: n for a, n in het.items()})
else: die(f"mode {mode}")
