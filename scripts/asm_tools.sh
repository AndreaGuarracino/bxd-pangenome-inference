#!/bin/bash
# Install the DBA/2J reassembly tools on ISAAC (user 2026-12-12: hifiasm hybrid route and verkko + verkko-fillet + TTT route, as in FAP code.md).
# hifiasm hybrid_v1 is built separately (tools/hifiasm-hybrid_v1, 0.25.1-r942).
set -euxo pipefail
C=/lustre/isaac24/proj/UTHSC0007/guarracino/condatools; T=/lustre/isaac24/proj/UTHSC0007/guarracino/tools
echo "$(date '+%F %T') start"
[ -x $C/verkko/2.3.2/bin/verkko ] || conda create -y -p $C/verkko/2.3.2 -c conda-forge -c bioconda verkko=2.3.2
$C/verkko/2.3.2/bin/verkko --version
cd $T; [ -d verkko-fillet ] || git clone https://github.com/marbl/verkko-fillet; git -C verkko-fillet checkout v0.1.28
[ -d TTT ] || git clone https://github.com/marbl/TTT; git -C TTT checkout ea2c0495398e8666fcadb7de22708d601943a7ce
# TTT solves with pulp.GLPK; pulp 3.7 drops LpVariable(cat=), so pulp 2.9.0 (FAP notes/memory/verkko.md)
[ -x $C/ttt/ea2c049/bin/glpsol ] || conda create -y -p $C/ttt/ea2c049 -c conda-forge python=3.12 networkx pyahocorasick glpk
$C/ttt/ea2c049/bin/python -m pip install pulp==2.9.0
# pulp finds glpsol on PATH, so TTT runs need $C/ttt/ea2c049/bin first on PATH
PATH=$C/ttt/ea2c049/bin:$PATH $C/ttt/ea2c049/bin/python -c "import pulp; assert pulp.GLPK_CMD(msg=0).available(), 'FATAL: no glpsol'; print('pulp', pulp.__version__, 'GLPK ok')"
# the ISAAC conda (2024.06) has no --channel-priority for env create: the environment variable sets it
# the yml's pip part needs pywfa (truvari), whose source build fails here (gcc 15: WFA2 AVX-512 kernels): conda part first, bioconda pywfa 0.5.1, then the pip part
Y=$T/verkko-fillet/vf_environment.Jun252025.yml
sed '/^  - pip:/,$d' $Y > /lustre/isaac24/scratch/aguarra1/tmp/bxd-typer/vf_conda.yml   # conda env create needs a .yml name
[ -x $C/verkko-fillet/0.1.28/bin/python ] || CONDA_CHANNEL_PRIORITY=flexible conda env create -y -p $C/verkko-fillet/0.1.28 -f /lustre/isaac24/scratch/aguarra1/tmp/bxd-typer/vf_conda.yml
CONDA_CHANNEL_PRIORITY=flexible conda install -y -p $C/verkko-fillet/0.1.28 -c conda-forge -c bioconda pywfa=0.5.1
$C/verkko-fillet/0.1.28/bin/pip install $(sed -n '/^  - pip:/,$p' $Y | sed -n 's/^    - //p')
$C/verkko-fillet/0.1.28/bin/pip install verkkofillet==0.1.28 pyahocorasick==2.2.0
$C/verkko-fillet/0.1.28/bin/python -c "import verkkofillet; print('verkkofillet ok')"
for b in GraphAligner mashmap samtools seqtk bgzip; do [ -x $C/verkko-fillet/0.1.28/bin/$b ] || { echo "FATAL: $b missing in verkko-fillet env"; exit 1; }; done
echo "$(date '+%F %T') end"
