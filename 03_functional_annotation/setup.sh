#!/usr/bin/env bash
# Stage 03 setup: eggNOG-mapper env and reference databases (about 50 GB, run once).
#   bash 03_functional_annotation/setup.sh
# Python is pinned to 3.10: eggnog-mapper imports distutils, which newer Pythons lack.
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$HERE/../00_setup/lib.sh"
DATA="$GRAC_WORK/03/eggnog_data"
mkdir -p "$DATA"
if [ ! -x "$MAMBA_ROOT_PREFIX/envs/eggnog/bin/emapper.py" ]; then
  "$MICROMAMBA" create -y -q -n eggnog -c conda-forge -c bioconda eggnog-mapper python=3.10
fi
"$MICROMAMBA" env export -n eggnog > "$HERE/env_eggnog.yml"
if [ ! -e "$DATA/.download_ok" ]; then
  mrun eggnog download_eggnog_data.py -y --data_dir "$DATA"
  [ -s "$DATA/eggnog.db" ] && ls "$DATA"/*.dmnd >/dev/null || die "download incomplete in $DATA"
  touch "$DATA/.download_ok"
fi
mrun eggnog emapper.py --data_dir "$DATA" --version
