#!/usr/bin/env bash
# Stage 10: MeDIP read counts per gene and element type (promoter, exon, intron, gene body).
#
# Inputs : $GRAC_WORK/08/bam/{library}.bam (MAPQ>=10, duplicates marked), MeDIP libraries from the
#          sample sheet (4 IP + input); $GRAC_WORK/08/fragment_length.tsv (column extend_used,
#          read by header name; required for every library); $ANNOT/features/elements.saf
# Outputs: 10_MeDIP_counts/results/medip_counts_{promoter,exon,intron,genebody}.tsv
#            primary: duplicates ignored (--ignoreDup)
#          10_MeDIP_counts/results/dupkept/medip_counts_{promoter,exon,intron,genebody}.tsv
#            sensitivity variant: identical but duplicates kept
#          (gene_id + one integer column per MeDIP library), medip_counts_assignment_summary.tsv
#          (in each), featurecounts_settings.tsv (both variants), annotation_tag.txt.
#          Input region flags (per variant, next to the counts; skipped with a note if the sheet has
#          no MeDIP library with group Input): input_bins.tsv.gz, input_bins_summary.tsv,
#          input_region_flags.tsv (see input_bins.py for the rules). Artefact-region filter only:
#          the input is never used to normalise per-gene counts.
#          Bulk: $GRAC_WORK/10/<annotation tag>/{fc,fc_dupkept}/
#
# featureCounts: SAF meta-features gene_id|element; single-end; -s 0; -Q 10 --primary
#   (+ --ignoreDup in the primary variant);
#   -O without --fraction: a read overlapping several meta-features counts once in each (e.g. the
#   promoter of one gene and an exon of a neighbour, or exon and intron of the same gene, and
#   always also the gene body), so element tables are not mutually exclusive and do not sum to
#   the library total. Reads are extended at their 3' end to the stage-08 fragment length
#   (--readExtension3 = fragment length - read length), matching the coverage tracks.
#   Each count file has a .params sidecar (annotation tag, SAF md5, BAM size/mtime, extension,
#   variant); counts are recomputed whenever it differs, so no count made with another
#   extension, SAF, annotation or BAM is reused.
#
# Env vars: GRAC_REPO GRAC_WORK ANNOT THREADS (default 40) FORCE=1
#           READ_LEN (default: avg_spot_len from the sample sheet)
#           VARIANTS (default "primary dupkept"); a variant not run keeps its earlier outputs only
#             if they carry the current annotation tag, otherwise they are removed
#           INPUT_BIN (default 10000) bin size for the input flags; INPUT_OPTS extra options for
#             input_bins.py (thresholds, e.g. "--high-k 6 --feature-min-frac 0.3")
set -euo pipefail
source "$(dirname "$0")/../00_setup/lib.sh"

THREADS=${THREADS:-40}
FORCE=${FORCE:-0}
VARIANTS=${VARIANTS:-primary dupkept}
INPUT_BIN=${INPUT_BIN:-10000}
RUN=${RUN_MAP-$MICROMAMBA run -n map}       # set RUN_MAP="" to use tools on PATH

STAGE=$GRAC_REPO/10_MeDIP_counts
RES=$STAGE/results
SAF=$ANNOT/features/elements.saf
FRAGTSV=$GRAC_WORK/08/fragment_length.tsv
TAG=$(basename "$(readlink -f "$ANNOT")")
W=$GRAC_WORK/10/$TAG
mkdir -p "$RES" "$W/logs"
[[ -s $SAF ]] || die "missing $SAF"
[[ -s $FRAGTSV ]] || die "missing $FRAGTSV (run stage 08 first)"
SAFSUM=$(md5sum < "$SAF" | cut -d' ' -f1)

# library <tab> avg_spot_len for MeDIP rows of the sheet
mapfile -t ROWS < <(sheet_rows MeDIP library,avg_spot_len)
NL=${#ROWS[@]}
(( NL > 0 )) || die "no MeDIP libraries in $SHEET"
# the input (gDNA) library: MeDIP row with group Input; at most one
mapfile -t INPUTS < <(sheet_rows MeDIP library,group | awk -F'\t' '$2=="Input"{print $1}')
(( ${#INPUTS[@]} <= 1 )) || die "more than one MeDIP Input library in $SHEET"
INPUT_LIB=${INPUTS[0]:-}
[[ $INPUT_BIN =~ ^[0-9]+$ && $INPUT_BIN -ge 1000 ]] || die "INPUT_BIN must be an integer >= 1000"

# fragment length: column `extend_used` (the single length stage 08 extended its coverage
# tracks to), looked up by header name; missing column, library or a non-positive value is an error
fraglen() {
  awk -F'\t' -v L="$1" '
    NR==1{for(i=1;i<=NF;i++){if($i=="library")lc=i; if($i=="extend_used")eu=i}
          if(!lc||!eu){print "no library/extend_used column" > "/dev/stderr"; exit 2}; next}
    $lc==L{print $eu; f=1; exit} END{if(!f)exit 3}' "$FRAGTSV"
}

NJ=0; for V in $VARIANTS; do NJ=$((NJ + NL)); done
T=$(( THREADS / NJ > 1 ? THREADS / NJ : 1 )); (( T > 64 )) && T=64
SETTINGS="library\tvariant\tread_len\tfragment_len\treadExtension3\tignoreDup\n"
declare -A SPECS
for V in $VARIANTS; do
  case $V in primary) DUP=(--ignoreDup); FC=$W/fc ;; dupkept) DUP=(); FC=$W/fc_dupkept ;;
             *) die "unknown variant $V" ;; esac
  mkdir -p "$FC"
  SPECS[$V]=""
  for r in "${ROWS[@]}"; do
    lib=${r%%$'\t'*}; rl=${READ_LEN:-${r##*$'\t'}}
    bam=$GRAC_WORK/08/bam/$lib.bam
    [[ -s $bam ]] || die "missing $bam"
    fl=$(fraglen "$lib") || die "no extend_used fragment length for $lib in $FRAGTSV"
    [[ $fl =~ ^[0-9]+$ && $fl -gt 0 ]] || die "bad extend_used '$fl' for $lib in $FRAGTSV"
    [[ $rl =~ ^[0-9]+$ && $rl -gt 0 ]] || die "bad read length '$rl' for $lib"
    ext=$(( fl > rl ? fl - rl : 0 ))
    SETTINGS+="$lib\t$V\t$rl\t$fl\t$ext\t$([[ $V == primary ]] && echo yes || echo no)\n"
    out=$FC/$lib.txt
    SPECS[$V]+="$lib=$out "
    params=$(printf 'variant=%s annotation=%s saf_md5=%s bam=%s ext=%s' "$V" "$TAG" "$SAFSUM" \
             "$(stat -L -c '%s_%Y' "$bam")" "$ext")
    if [[ -s $out && -s $out.summary && $FORCE != 1 && "$(cat "$out.params" 2>/dev/null)" == "$params" ]]; then
      log "$lib [$V]: counts exist for the same inputs, skipping"; continue
    fi
    rm -f "$out" "$out.summary" "$out.params"
    log "$lib [$V]: featureCounts (extension $ext, $T threads)"
    ( $RUN featureCounts -F SAF -a "$SAF" -o "$out.tmp" -T "$T" -s 0 -O -Q 10 --primary "${DUP[@]}" \
          --readExtension3 "$ext" "$bam" > "$W/logs/${lib}_$V.log" 2>&1 \
      && mv "$out.tmp.summary" "$out.summary" && mv "$out.tmp" "$out" \
      && printf '%s\n' "$params" > "$out.params" ) &
  done
done
# input coverage in fixed bins (reads counted at their 5' base; same MAPQ/primary/duplicate handling
# as the variant). Bins come from the BAM header; the last bin of a scaffold is the partial remainder.
if [[ -n $INPUT_LIB ]]; then
  ibam=$GRAC_WORK/08/bam/$INPUT_LIB.bam
  BINSAF=$W/input_bins_$INPUT_BIN.saf
  $RUN samtools view -H "$ibam" | awk -F'\t' -v B="$INPUT_BIN" '
    BEGIN { OFS = "\t"; print "GeneID", "Chr", "Start", "End", "Strand" }
    $1 == "@SQ" { sn = ""; ln = 0
      for (i = 2; i <= NF; i++) { if ($i ~ /^SN:/) sn = substr($i, 4); if ($i ~ /^LN:/) ln = substr($i, 4) + 0 }
      for (s = 1; s <= ln; s += B) { e = s + B - 1; if (e > ln) e = ln; print sn ":" s "-" e, sn, s, e, "+" } }' \
    > "$BINSAF.tmp"
  (( $(wc -l < "$BINSAF.tmp") > 1 )) || die "no @SQ lines in the header of $ibam"
  mv "$BINSAF.tmp" "$BINSAF"
  for V in $VARIANTS; do
    case $V in primary) DUP=(--ignoreDup); FC=$W/fc ;; dupkept) DUP=(); FC=$W/fc_dupkept ;; esac
    out=$FC/$INPUT_LIB.bins$INPUT_BIN.txt
    params=$(printf 'variant=%s bins=%s saf_md5=%s bam=%s read2pos=5' "$V" "$INPUT_BIN" \
             "$(md5sum < "$BINSAF" | cut -d' ' -f1)" "$(stat -L -c '%s_%Y' "$ibam")")
    if [[ -s $out && $FORCE != 1 && "$(cat "$out.params" 2>/dev/null)" == "$params" ]]; then
      log "$INPUT_LIB [$V]: input bin counts exist for the same inputs, skipping"; continue
    fi
    rm -f "$out" "$out.summary" "$out.params"
    log "$INPUT_LIB [$V]: featureCounts over $INPUT_BIN bp bins"
    ( $RUN featureCounts -F SAF -a "$BINSAF" -o "$out.tmp" -T "$T" -s 0 -Q 10 --primary "${DUP[@]}" \
          --read2pos 5 "$ibam" > "$W/logs/${INPUT_LIB}_bins_$V.log" 2>&1 \
      && mv "$out.tmp.summary" "$out.summary" && mv "$out.tmp" "$out" \
      && printf '%s\n' "$params" > "$out.params" ) &
  done
else
  log "no MeDIP library with group Input in $SHEET: input region flags will be skipped"
fi
fail=0; for j in $(jobs -p); do wait "$j" || fail=1; done
[[ $fail == 0 ]] || die "featureCounts failed, see $W/logs"

# a variant not run now keeps its outputs only if they were built on the current annotation
# (otherwise stage 11 could read stale tables); the tags of the variants run now are removed
# before reshaping and written last
for V in primary dupkept; do
  od=$RES; [[ $V == primary ]] || od=$RES/$V
  if [[ " $VARIANTS " != *" $V "* && "$(cat "$od/annotation_tag.txt" 2>/dev/null)" != "$TAG" ]]; then
    log "removing $V outputs in $od: not run now and not built on annotation $TAG"
    rm -f "$od"/medip_counts_*.tsv "$od"/input_bins.tsv.gz "$od"/input_bins_summary.tsv \
          "$od"/input_region_flags.tsv "$od"/annotation_tag.txt
  fi
done
for V in $VARIANTS; do od=$RES; [[ $V == primary ]] || od=$RES/$V; rm -f "$od/annotation_tag.txt"; done
for V in $VARIANTS; do
  od=$RES; [[ $V == primary ]] || od=$RES/$V
  # shellcheck disable=SC2086
  $RUN python "$STAGE/reshape_counts.py" "$od" ${SPECS[$V]}
done
for V in $VARIANTS; do
  od=$RES; FC=$W/fc; [[ $V == primary ]] || { od=$RES/$V; FC=$W/fc_$V; }
  rm -f "$od/input_bins.tsv.gz" "$od/input_bins_summary.tsv" "$od/input_region_flags.tsv"
  if [[ -z $INPUT_LIB ]]; then log "[$V] input region flags skipped: no Input library"; continue; fi
  # shellcheck disable=SC2086
  $RUN python "$STAGE/input_bins.py" --bins-fc "$FC/$INPUT_LIB.bins$INPUT_BIN.txt" --saf "$SAF" \
       --outdir "$od" --tag "$TAG" --bin "$INPUT_BIN" ${INPUT_OPTS:-} 2> "$W/logs/input_bins_$V.log" \
    || die "input_bins.py ($V) failed, see $W/logs/input_bins_$V.log"
done
printf "$SETTINGS" > "$RES/featurecounts_settings.tsv.tmp"
mv "$RES/featurecounts_settings.tsv.tmp" "$RES/featurecounts_settings.tsv"
$RUN featureCounts -v 2>&1 | grep -i 'v[0-9]' | head -1 > "$RES/featurecounts_version.txt" || true
for V in $VARIANTS; do [[ $V == primary ]] || echo "$TAG" > "$RES/$V/annotation_tag.txt"; done
[[ " $VARIANTS " != *" primary "* ]] || echo "$TAG" > "$RES/annotation_tag.txt"
log "stage 10 done ($TAG; variants: $VARIANTS)"
