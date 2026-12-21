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
#           VARIANTS (default "primary dupkept")
set -euo pipefail
source "$(dirname "$0")/../00_setup/lib.sh"

THREADS=${THREADS:-40}
FORCE=${FORCE:-0}
VARIANTS=${VARIANTS:-primary dupkept}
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
fail=0; for j in $(jobs -p); do wait "$j" || fail=1; done
[[ $fail == 0 ]] || die "featureCounts failed, see $W/logs"

rm -f "$RES/annotation_tag.txt" "$RES"/*/annotation_tag.txt
for V in $VARIANTS; do
  od=$RES; [[ $V == primary ]] || od=$RES/$V
  # shellcheck disable=SC2086
  $RUN python "$STAGE/reshape_counts.py" "$od" ${SPECS[$V]}
done
printf "$SETTINGS" > "$RES/featurecounts_settings.tsv.tmp"
mv "$RES/featurecounts_settings.tsv.tmp" "$RES/featurecounts_settings.tsv"
$RUN featureCounts -v 2>&1 | grep -i 'v[0-9]' | head -1 > "$RES/featurecounts_version.txt" || true
for V in $VARIANTS; do [[ $V == primary ]] || echo "$TAG" > "$RES/$V/annotation_tag.txt"; done
echo "$TAG" > "$RES/annotation_tag.txt"
log "stage 10 done ($TAG; variants: $VARIANTS)"
