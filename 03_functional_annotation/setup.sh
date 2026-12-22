#!/usr/bin/env bash
# Stage 03 setup: eggNOG-mapper 2.1.15 env and the eggNOG 5.0.2 databases (about 50 GB, run once).
#   bash 03_functional_annotation/setup.sh
# - Exact pins. Unpinned, bioconda installs the eggNOG-mapper 3.0 beta, whose output format and
#   database differ. Python 3.10: eggnog-mapper imports distutils, which newer Pythons lack.
# - The files are fetched directly: the host written into download_eggnog_data.py 2.1.x
#   (eggnogdb.embl.de) no longer answers; eggnog5.embl.de serves the same release.
# - Every run verifies the unpacked files against the md5 digests below (eggNOG publishes none;
#   these are of the files downloaded on 2026-12-21) and writes results/eggnog_data_md5.txt.
#   An existing verified download is not fetched again.
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$HERE/../00_setup/lib.sh"
ENVN=${EMAPPER_ENV:-eggnog2}
DATA=${EGGNOG_DATA:-$GRAC_WORK/03/eggnog5_data}
URL=${EGGNOG_URL:-https://eggnog5.embl.de/download/emapperdb-5.0.2}
MD5="065763df8f1593dc6d08c5ce06401fcf  eggnog.db
64fefa838833a6f3e220a06fb9d403cd  eggnog_proteins.dmnd
07f200b77e4741b1aadb5df9c39f4c77  eggnog.taxa.db
73429f021137006f81ba5482b1b4293c  eggnog.taxa.db.traverse.pkl"
mkdir -p "$DATA" "$HERE/results"

if [ ! -e "$MAMBA_ROOT_PREFIX/envs/$ENVN/.ready" ]; then
  "$MICROMAMBA" create -y -q -n "$ENVN" -c conda-forge -c bioconda \
    eggnog-mapper=2.1.15 diamond=2.0.15 python=3.10
  touch "$MAMBA_ROOT_PREFIX/envs/$ENVN/.ready"
fi
"$MICROMAMBA" env export -n "$ENVN" > "$HERE/env_eggnog.yml.tmp"
mv "$HERE/env_eggnog.yml.tmp" "$HERE/env_eggnog.yml"

cd "$DATA"
fetch() { # fetch <archive>: download to <archive>.part, then unpack
  local a=$1
  wget -q -O "$a.part" "$URL/$a" || return 1
  case $a in
    *.tar.gz) tar xzf "$a.part" ;;
    *.gz) gunzip -c "$a.part" > "${a%.gz}.tmp" && mv "${a%.gz}.tmp" "${a%.gz}" ;;
  esac || return 1
  rm -f "$a.part"
}
if [ ! -e .download_ok ]; then
  rm -f ./*.part ./*.tmp
  trap 'kill $(jobs -p) 2>/dev/null || true' EXIT
  archives=(); pids=()
  for pair in eggnog.db.gz:eggnog.db eggnog_proteins.dmnd.gz:eggnog_proteins.dmnd \
              eggnog.taxa.tar.gz:eggnog.taxa.db; do
    [ -s "${pair#*:}" ] && continue          # unpacked earlier; md5 check below
    archives+=("${pair%:*}"); fetch "${pair%:*}" & pids+=($!)
  done
  failed=()
  for i in "${!pids[@]}"; do wait "${pids[$i]}" || failed+=("${archives[$i]}"); done
  trap - EXIT
  [ ${#failed[@]} -eq 0 ] || die "download failed in $DATA: ${failed[*]}"
fi

log "verifying md5 of the eggNOG files in $DATA"
rm -f .download_ok
echo "$MD5" | md5sum -c - >&2 || die "md5 mismatch in $DATA (delete the bad file, both eggnog.taxa.* if either, and re-run)"
echo "$MD5" > "$HERE/results/eggnog_data_md5.txt.tmp"
mv "$HERE/results/eggnog_data_md5.txt.tmp" "$HERE/results/eggnog_data_md5.txt"
touch .download_ok
mrun "$ENVN" emapper.py --data_dir "$DATA" --version
