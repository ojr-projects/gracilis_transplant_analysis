#!/usr/bin/env bash
# miRanda on the 3'UTRs as supporting evidence for seed sites (not an edge rule).
# Parallelised by splitting the miRNA FASTA into $THREADS round-robin chunks; each chunk
# runs one single-threaded miranda against the full UTR file. Only per-hit lines
# ('>' but not '>>') are kept, then parsed to a flat table.
#
# Usage: run_miranda.sh <mirnas.fa> <utr3.fa> <out_hits.tsv.gz>
# Env:   THREADS (default 48), MIRANDA_SC (140), MIRANDA_EN (-15), MIRANDA_EXTRA ("")
# miRanda defaults otherwise (-strict off, scale 4, gap open -9, gap extend -4).
set -euo pipefail
MIR=$1; UTR=$2; OUT=$3
THREADS=${THREADS:-48}
SC=${MIRANDA_SC:-140}
EN=${MIRANDA_EN:--15}
HERE=$(cd "$(dirname "$0")" && pwd)
# miranda is called by its path in the env, not through `micromamba run`: the parallel workers
# below would otherwise contend for micromamba's process lock and fail.
MIRANDA_BIN="${MAMBA_ROOT_PREFIX:-$HOME/mamba}/envs/mirna/bin/miranda"
[ -x "$MIRANDA_BIN" ] || { echo "miranda not found at $MIRANDA_BIN" >&2; exit 1; }

# Safe to reuse: run.sh puts $OUT in a dir keyed on annotation tag + mirnas.fa/utr3.fa md5,
# and its name carries the miRanda parameters.
if [[ -s $OUT ]]; then echo "[miranda] $OUT exists, skipping"; exit 0; fi
TMP=$(mktemp -d "${OUT%.tsv.gz}.tmp.XXXX")
trap 'rm -rf "$TMP"' EXIT

# Round-robin split (sequence-per-record safe for multi-line FASTA)
awk -v n="$THREADS" -v d="$TMP" '
  /^>/ {k = (c++ % n); f = sprintf("%s/chunk_%03d.fa", d, k)}
  {print > f}' "$MIR"

ls "$TMP"/chunk_*.fa | xargs -P "$THREADS" -I{} bash -c \
  "set -o pipefail; '$MIRANDA_BIN' {} '$UTR' -sc $SC -en $EN -quiet ${MIRANDA_EXTRA:-} \
     | { grep -a '^>[^>]' || [ \$? -eq 1 ]; } > {}.hits"

cat "$TMP"/chunk_*.fa.hits | python3 "$HERE/parse_miranda.py" - "$OUT.tmp"
mv "$OUT.tmp" "$OUT"
echo "[miranda] sc=$SC en=$EN chunks=$THREADS -> $OUT ($(zcat "$OUT" | tail -n +2 | wc -l) hits)"
