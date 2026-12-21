#!/usr/bin/env bash
# Soft-mask the genome with Red (REpeat Detector), minutes instead of RepeatModeler's hours.
#     bash 00_setup/mask.sh
# Env: THREADS (default 32). Red runs one thread per input file, so the genome is split
# into THREADS chunk files first (order kept), then the masked chunks are concatenated.
# Output: $GRAC_DATA/genome/genome.sm.fa (+ .fai), repeats in lower case;
#         00_setup/results/mask_summary.txt (Red's repeat content line).
set -euo pipefail
source "$(dirname "$0")/lib.sh"
THREADS=${THREADS:-32}
OUT="$GRAC_DATA/genome/genome.sm.fa"
W="$GRAC_WORK/00/red"
# The GenBank genome is already soft-masked by the submitter (~38% lower case); on the box
# genome.sm.fa is a symlink to genome.fa and this script is not run. It skips whenever
# genome.sm.fa exists (file or symlink); delete the symlink to force a Red re-mask.
[ -e "$OUT" ] && { log "genome.sm.fa exists, skipping"; exit 0; }
[ -s "$GENOME" ] || die "no $GENOME (run download.sh genome)"
wait_env annot
use_env annot
[ -s "$GENOME.fai" ] || samtools faidx "$GENOME"
rm -rf "$W"; mkdir -p "$W/in" "$W/msk" "$GRAC_REPO/00_setup/results"

# chunks part_001.fa ... in genome order (Red only reads files ending in .fa)
seqkit split2 -p "$THREADS" -O "$W/split" "$GENOME" 2> /dev/null
for f in "$W"/split/*; do mv "$f" "$W/in/$(basename "${f%.*}" | sed 's/.*\.part_/part_/').fa"; done

log "Red on $(ls "$W/in" | wc -l) chunks"
Red -gnm "$W/in" -msk "$W/msk" -cor "$THREADS" > "$W/red.log" 2>&1
grep -E 'Repeats content|Genome length' "$W/red.log" | tail -1 | tee "$GRAC_REPO/00_setup/results/mask_summary.txt"

ls "$W"/msk/part_*.msk | sort | xargs cat > "$OUT.tmp"
# sanity: same sequences, same lengths
samtools faidx "$OUT.tmp"
cmp -s <(cut -f1,2 "$GENOME.fai") <(cut -f1,2 "$OUT.tmp.fai") || die "masked genome differs from genome.fa in names/lengths"
mv "$OUT.tmp" "$OUT"; mv "$OUT.tmp.fai" "$OUT.fai"
awk -v OFS='\t' '/^>/ {next} {n += length($0); s += gsub(/[acgtn]/, "")} END {print "soft-masked fraction", s / n}' "$OUT" \
  | tee -a "$GRAC_REPO/00_setup/results/mask_summary.txt"
rm -rf "$W/in" "$W/split"
log "mask done: $OUT"
