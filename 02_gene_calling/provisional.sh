#!/usr/bin/env bash
# Stage 02a: provisional annotation from the RNA-seq alone (target: well under 1 h on 96 cores).
#
#   1. StringTie per RNA library, all libraries in parallel (unstranded; STAR wrote XS tags)
#   2. stringtie --merge                          -> $GRAC_WORK/02/stringtie/merged.gtf
#      (also the UTR/isoform evidence for the final BRAKER3 annotation)
#   3. gffread transcript sequences; TransDecoder LongOrfs + Predict
#      (--single_best_only --no_refine_starts, no homology search); spliced transcripts
#      with -S (strand known from splice sites), single-exon '.' transcripts both strands
#   4. transdecoder_to_gtf.py: ORFs to genome, transcripts grouped into genes by CDS overlap
#   5. finalize_annotation.py --prefix AgraP      -> $GRAC_WORK/02/annotation/provisional
#      and `current` -> provisional (unless current already points at final)
#   6. BUSCO on proteins (background-able, BUSCO=0 to skip) -> 02_gene_calling/results/
#
# Run:  tmux new -d -s prov 'bash 02_gene_calling/provisional.sh 2>&1 | tee -a $HOME/work/logs/02_provisional.log'
# Idempotent: each step is skipped when its output exists; delete an output to redo it.
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$HERE/../00_setup/lib.sh"

THREADS=${THREADS:-96}
W="$GRAC_WORK/02"
ST="$W/stringtie"
TD="$W/transdecoder"
ANN="$W/annotation"
RES="$HERE/results"
GENOME_FA="$GRAC_DATA/genome/genome.fa"
BAMDIR="$GRAC_WORK/01/bam"
mkdir -p "$ST/lib" "$TD" "$ANN" "$RES" "$GRAC_WORK/logs"

wait_env annot
use_env annot
[ -s "$GENOME_FA.fai" ] || samtools faidx "$GENOME_FA"
# TransDecoder <= 5 has TransDecoder.LongOrfs; >= 6 only the TransDecoder wrapper (prints e.g. 7.0.0)
if command -v TransDecoder.LongOrfs > /dev/null; then TD_CMD=TransDecoder.LongOrfs; else TD_CMD=TransDecoder; fi
TD_VER=$($TD_CMD --version 2>&1 | grep -m1 -o '[0-9][0-9]*\.[0-9.]*' || true)
VERS="stringtie $(stringtie --version 2>&1 | head -1); gffread $(gffread --version 2>&1 | head -1); TransDecoder ${TD_VER:-unknown} ($TD_CMD)"
log "versions: $VERS"
printf '%s\n' "$VERS" | tr ';' '\n' | sed 's/^ //' > "$RES/provisional_versions.txt"

# ---- 1. StringTie per library ---------------------------------------------------------
mapfile -t LIBS < <(sheet_rows RNA library)
[ ${#LIBS[@]} -gt 0 ] || die "no RNA libraries in the sample sheet"
PER=$(( THREADS / ${#LIBS[@]} )); [ "$PER" -ge 1 ] || PER=1
export ST BAMDIR PER
st_one() {
  local lib=$1 out="$ST/lib/$1.gtf"
  [ -s "$out" ] && return 0
  [ -s "$BAMDIR/$lib.bam" ] || { echo "missing $BAMDIR/$lib.bam" >&2; return 1; }
  # -m 200: drop tiny fragments; -f 0.05: drop isoforms <5% of the locus (noise for gene models)
  stringtie "$BAMDIR/$lib.bam" -p "$PER" -l "$lib" -m 200 -f 0.05 -o "$out.tmp" && mv "$out.tmp" "$out"
}
export -f st_one
log "StringTie on ${#LIBS[@]} libraries, $PER threads each"
printf '%s\n' "${LIBS[@]}" | xargs -P "${#LIBS[@]}" -I{} bash -c 'st_one {}'

# ---- 2. merge -----------------------------------------------------------------------
if [ ! -s "$ST/merged.gtf" ]; then
  log "stringtie --merge"
  # defaults kept for -F 1 (FPKM) / -T 1 (TPM); -f 0.05 and -m 200 as above; -c 2 ignores
  # transcripts with per-library coverage < 2 (one-off assemblies)
  # inputs from the sample sheet only (a stale GTF left in $ST/lib must not enter the merge)
  MERGE_IN=(); for l in "${LIBS[@]}"; do MERGE_IN+=("$ST/lib/$l.gtf"); done
  stringtie --merge -p "$THREADS" -m 200 -c 2 -f 0.05 -l MSTRG -o "$ST/merged.tmp.gtf" "${MERGE_IN[@]}"
  mv "$ST/merged.tmp.gtf" "$ST/merged.gtf"
fi
log "merged: $(awk -F'\t' '$3=="transcript"' "$ST/merged.gtf" | wc -l) transcripts"

# ---- 3. TransDecoder ----------------------------------------------------------------
# Spliced transcripts carry the splice-site strand: TransDecoder -S (sense ORFs only).
# Unstranded single-exon transcripts ('.'): both strands searched. The two sets run in parallel.
if [ ! -s "$TD/stranded/tx.fa" ] || [ ! -s "$TD/unstranded/tx.fa" ]; then
  gffread -w "$TD/transcripts.tmp.fa" -g "$GENOME_FA" "$ST/merged.gtf"
  mv "$TD/transcripts.tmp.fa" "$TD/transcripts.fa"
  mkdir -p "$TD/stranded" "$TD/unstranded"
  awk -F'\t' '$3 == "transcript" && $7 == "." { match($9, /transcript_id "[^"]+"/);
       print substr($9, RSTART + 15, RLENGTH - 16) }' "$ST/merged.gtf" > "$TD/unstranded.ids"
  awk -v S="$TD/stranded/tx.fa" -v U="$TD/unstranded/tx.fa" '
    NR == FNR { u[$1] = 1; next }
    /^>/ { id = substr($1, 2); out = (id in u) ? U : S }
    { print > out }' "$TD/unstranded.ids" "$TD/transcripts.fa"
fi
td_one() {  # td_one <set> [LongOrfs extra args]
  local d="$TD/$1"; shift
  [ -s "$d/result.gff3" ] && return 0
  cd "$d"
  if command -v TransDecoder.LongOrfs > /dev/null; then   # TransDecoder <= 5: two commands
    [ -s td/longest_orfs.pep ] || { rm -rf td; TransDecoder.LongOrfs -t tx.fa -m 100 --output_dir td "$@" > longorfs.log 2>&1; }
    TransDecoder.Predict -t tx.fa --output_dir td --single_best_only --no_refine_starts > predict.log 2>&1
  else                                                     # TransDecoder >= 6: one wrapper, single best ORF is the default
    rm -rf td; TransDecoder -t tx.fa -m 100 -O td --no_refine_starts "$@" > predict.log 2>&1
  fi
  local f
  for f in tx.fa.transdecoder.gff3 td/tx.fa.transdecoder.gff3 $(ls td/*.transdecoder.gff3 2>/dev/null); do
    [ -s "$f" ] && { cp "$f" result.gff3; return 0; }
  done
  echo "TransDecoder produced no gff3 in $d (see predict.log)" >&2; return 1
}
log "TransDecoder: $(grep -c '^>' "$TD/stranded/tx.fa") stranded, $(grep -c '^>' "$TD/unstranded/tx.fa") unstranded transcripts"
( td_one stranded -S ) & p1=$!
( td_one unstranded ) & p2=$!
wait $p1 || die "TransDecoder (stranded) failed"
wait $p2 || die "TransDecoder (unstranded) failed"
cat "$TD/stranded/result.gff3" "$TD/unstranded/result.gff3" > "$TD/transdecoder.gff3"
TD_GFF="$TD/transdecoder.gff3"
cd "$HERE"

# ---- 4. genome models -----------------------------------------------------------------
if [ ! -s "$W/provisional_models.gtf" ]; then
  python3 "$HERE/transdecoder_to_gtf.py" --stringtie "$ST/merged.gtf" --td-gff3 "$TD_GFF" \
    --out "$W/provisional_models.gtf"
fi

# ---- 5. annotation directory ------------------------------------------------------------
LINK=--link-current
if [ "$(readlink "$ANN/current" 2>/dev/null || true)" = "final" ]; then
  LINK=""; log "current -> final already; not relinking to provisional"
fi
python3 "$HERE/finalize_annotation.py" --gtf "$W/provisional_models.gtf" --genome "$GENOME_FA" \
  --outdir "$ANN/provisional" --prefix AgraP --source StringTie_TransDecoder $LINK
cp "$ANN/provisional/stats.tsv" "$RES/provisional_stats.tsv"
log "provisional annotation ready: $ANN/provisional ($(($(wc -l < "$ANN/provisional/gene_info.tsv") - 1)) genes)"

# ---- 6. BUSCO --------------------------------------------------------------------------
if [ "${BUSCO:-1}" = 1 ]; then
  THREADS=$THREADS bash "$HERE/busco_proteins.sh" "$ANN/provisional/proteins.faa" provisional
fi
log "02 provisional done"
