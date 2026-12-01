#!env bash
set -o pipefail
wget -qO- https://dev.mmseqs.com/metabuli/metabuli-linux-avx2.tar.gz | tar xvz
mv metabuli $CONDA_PREFIX/.
