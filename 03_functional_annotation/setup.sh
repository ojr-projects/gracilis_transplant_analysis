#!/usr/bin/env bash
# Stage 03 setup: eggNOG-mapper 2.1 env and the eggNOG 5.0.2 databases (about 50 GB, run once).
#   bash 03_functional_annotation/setup.sh
# - eggnog-mapper is pinned to 2.1 (the web server's line). Unpinned, bioconda installs the
#   3.0 beta, whose output format and database differ.
# - Python is pinned to 3.10: eggnog-mapper imports distutils, which newer Pythons lack.
# - The files are fetched directly: the host written into download_eggnog_data.py 2.1.x
#   (eggnogdb.embl.de) no longer answers; eggnog5.embl.de serves the same release.
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$HERE/../00_setup/lib.sh"
ENVN=${EMAPPER_ENV:-eggnog2}
DATA=${EGGNOG_DATA:-$GRAC_WORK/03/eggnog5_data}
URL=${EGGNOG_URL:-http://eggnog5.embl.de/download/emapperdb-5.0.2}
mkdir -p "$DATA"
if [ ! -x "$MAMBA_ROOT_PREFIX/envs/$ENVN/bin/emapper.py" ]; then
  "$MICROMAMBA" create -y -q -n "$ENVN" -c conda-forge -c bioconda "eggnog-mapper=2.1" python=3.10
fi
"$MICROMAMBA" env export -n "$ENVN" > "$HERE/env_eggnog.yml"
if [ ! -e "$DATA/.download_ok" ]; then
  cd "$DATA"
  (wget -q "$URL/eggnog.db.gz" && gunzip -f eggnog.db.gz) & p1=$!
  (wget -q "$URL/eggnog_proteins.dmnd.gz" && gunzip -f eggnog_proteins.dmnd.gz) & p2=$!
  (wget -q "$URL/eggnog.taxa.tar.gz" && tar xzf eggnog.taxa.tar.gz && rm eggnog.taxa.tar.gz) & p3=$!
  wait $p1 && wait $p2 && wait $p3 || die "download failed in $DATA"
  [ -s eggnog.db ] && [ -s eggnog_proteins.dmnd ] && [ -s eggnog.taxa.db ] || die "download incomplete in $DATA"
  md5sum eggnog.db eggnog_proteins.dmnd eggnog.taxa.db > "$HERE/results/eggnog_data_md5.txt" 2>/dev/null || true
  touch .download_ok
fi
mrun "$ENVN" emapper.py --data_dir "$DATA" --version
