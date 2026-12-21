#!/usr/bin/env bash
# BUSCO (protein mode, metazoa) on an annotation's proteins.faa.
#   bash busco_proteins.sh <proteins.faa> <name>
# -> $GRAC_WORK/02/busco/<name>/, 02_gene_calling/results/busco_<name>.tsv and _short_summary.txt
# Lineage: metazoa_odb12 on BUSCO >= 6, metazoa_odb10 on BUSCO 5 (override with BUSCO_LINEAGE).
# A finished run is reused only if its input.stamp (md5 of the proteins + lineage) matches the
# current input; otherwise (changed proteins, other lineage, or no stamp) BUSCO is re-run.
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$HERE/../00_setup/lib.sh"
PROT=$1; NAME=$2
THREADS=${THREADS:-48}
W="$GRAC_WORK/02/busco"
RES="$HERE/results"
mkdir -p "$W" "$RES"
wait_env busco
use_env busco
if [ -z "${BUSCO_LINEAGE:-}" ]; then
  v=$(busco --version 2>&1 | grep -o '[0-9][0-9.]*' | head -1)
  if [ "${v%%.*}" -ge 6 ] 2>/dev/null; then BUSCO_LINEAGE=metazoa_odb12; else BUSCO_LINEAGE=metazoa_odb10; fi
fi
stamp="$(md5sum < "$PROT" | cut -d' ' -f1) $BUSCO_LINEAGE"
sum=$(ls "$W/$NAME"/short_summary*.txt 2>/dev/null | head -1 || true)
if [ -n "$sum" ] && [ "$(cat "$W/$NAME/input.stamp" 2>/dev/null || true)" != "$stamp" ]; then
  log "BUSCO $NAME: cached summary is not for this proteins.faa/lineage; re-running"
  sum=""
fi
if [ -z "$sum" ]; then
  log "BUSCO $BUSCO_LINEAGE on $PROT ($THREADS threads)"
  rm -rf "${W:?}/$NAME"
  busco -i "$PROT" -m proteins -l "$BUSCO_LINEAGE" -c "$THREADS" -o "$NAME" --out_path "$W" \
    --download_path "$W/downloads" > "$W/$NAME.log" 2>&1 || die "BUSCO failed, see $W/$NAME.log"
  sum=$(ls "$W/$NAME"/short_summary*.txt | head -1)
  echo "$stamp" > "$W/$NAME/input.stamp"
fi
line=$(grep -m1 -o 'C:[^[:space:]]*' "$sum")
printf 'annotation\tlineage\tbusco_version\tsummary\n%s\t%s\t%s\t%s\n' \
  "$NAME" "$BUSCO_LINEAGE" "$(busco --version 2>&1 | head -1)" "$line" > "$RES/busco_$NAME.tsv.tmp"
mv "$RES/busco_$NAME.tsv.tmp" "$RES/busco_$NAME.tsv"
cp "$sum" "$RES/busco_${NAME}_short_summary.txt"
log "BUSCO $NAME: $line"
