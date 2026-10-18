#!/usr/bin/env bash
set -euo pipefail
out=/lustre/isaac24/proj/UTHSC0007/guarracino/t2t-mouse/vg-haplotypes
cd $out/refine/all
n=$(ls present/*.txt | wc -l); [ $n -eq $(wc -l < strains.txt) ] || { echo "FATAL: present files $n of $(wc -l < strains.txt)"; exit 1; }
/usr/bin/time -v python3 ../refine_bp.py score windows.tsv mm10_win.fa dba_win.fa dba_map.tsv diagB.txt diagD.txt present ../../cis_eqtl/gatk refined.tsv
