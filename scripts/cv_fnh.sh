#!/usr/bin/env bash
# Cross-validation of fnH: fit it on the strains outside one fold, then call the strains of that fold (fold "all": fit on every strain).
# Usage (from $out on ISAAC): cv_fnh.sh <mc|pg> <fold|all> <folds.tsv: strain fold> <out_dir>
set -euxo pipefail
case $1 in
  mc) T=mcdef C=graphs/mc/mcdef.coords.tsv B=smoothing/grid2/bl.mm10mc.json.gz P="10 3 16 0.25" D=scores/kmer_mc ;;
  pg) T=pggbcut C=graphs/pggb/pggbcut.coords.tsv B=smoothing/grid/bl.mm10pg.json.gz P="10 3 8 0.5" D=scores/kmer_pggb ;;
  *) echo "FATAL: unknown arm $1"; exit 1 ;;
esac
tr=$(awk -v k=$2 -v d=$D -v t=$T 'NR>1 && $2!=k {print d"/scores."t"."$1".tsv"}' $3)
te=$(awk -v k=$2 -v d=$D -v t=$T 'NR>1 && $2==k {print d"/scores."t"."$1".tsv"}' $3)
f=$(python3 scripts/smooth_grid.py hfit $T $C calls/gatk dlocal=off $tr | tee /dev/stderr | awk '/fnH/{print $NF}')
[ -n "$f" ] || { echo "FATAL: no fnH from hfit"; exit 1; }
echo "arm $1 fold $2: train $(echo $tr | wc -w) strains, test $(echo $te | wc -w) strains, fnH $f"
[ "$2" = all ] || python3 scripts/smooth_grid.py one $T $C $B $4/$1.$2 $P $f dlocal=off $te
