#!/usr/bin/env bash
# Stage 10: MeDIP read counts per gene and element type (promoter, exon, intron, gene body).
#
# Inputs : $GRAC_WORK/08/bam/{library}.bam (MAPQ>=10, duplicates marked), MeDIP libraries from the
#          sample sheet (4 IP + input); $GRAC_WORK/08/fragment_length.tsv (column extend_used); $ANNOT/features/elements.saf
# Outputs: 10_MeDIP_counts/results/medip_counts_{promoter,exon,intron,genebody}.tsv
#          (gene_id + one integer column per MeDIP library), medip_counts_assignment_summary.tsv,
#          featurecounts_settings.tsv, annotation_tag.txt. Bulk: $GRAC_WORK/10/<annotation tag>/
#
# featureCounts: SAF meta-features gene_id|element; single-end; -s 0; -Q 10 --primary --ignoreDup;
#   -O without --fraction: a read overlapping several meta-features counts once in each (e.g. the
#   promoter of one gene and an exon of a neighbour, or exon and intron of the same gene, and
#   always also the gene body), so element tables are not mutually exclusive and do not sum to
#   the library total. Reads are extended at their 3' end to the stage-08 fragment length
#   (--readExtension3 = fragment length - read length), matching the coverage tracks.
#
# Env vars: GRAC_REPO GRAC_WORK ANNOT THREADS (default 40) FORCE=1
#           READ_LEN (default: avg_spot_len from the sample sheet), FRAG_DEFAULT (used when
#           fragment_length.tsv lacks a library; default 0 = no extension)
set -euo pipefail

GRAC_REPO=${GRAC_REPO:-$HOME/gracilis_transplant_analysis}
GRAC_WORK=${GRAC_WORK:-$HOME/work}
ANNOT=${ANNOT:-$GRAC_WORK/02/annotation/current}
THREADS=${THREADS:-40}
FORCE=${FORCE:-0}
FRAG_DEFAULT=${FRAG_DEFAULT:-0}
RUN=${RUN_MAP-micromamba run -n map}       # set RUN_MAP="" to use tools on PATH

STAGE=$GRAC_REPO/10_MeDIP_counts
RES=$STAGE/results
SHEET=$GRAC_REPO/00_setup/sample_sheet.tsv
SAF=$ANNOT/features/elements.saf
FRAGTSV=$GRAC_WORK/08/fragment_length.tsv
TAG=$(basename "$(readlink -f "$ANNOT")")
W=$GRAC_WORK/10/$TAG
mkdir -p "$RES" "$W/fc" "$W/logs"
log() { echo "[$(date '+%F %T')] $*"; }
[[ -s $SAF ]] || { echo "missing $SAF" >&2; exit 1; }

# library <tab> avg_spot_len for MeDIP rows of the sheet
mapfile -t ROWS < <(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)h[$i]=i;next} $h["assay"]=="MeDIP"{print $h["library"]"\t"$h["avg_spot_len"]}' "$SHEET")

# fragment length lookup: header row, column `library`; length from `extend_used` (the single
# length stage 08 extended the coverage tracks to), else the first column whose name contains "frag"
fraglen() {
  [[ -s $FRAGTSV ]] || { echo "$FRAG_DEFAULT"; return; }
  awk -F'\t' -v L="$1" -v D="$FRAG_DEFAULT" '
    NR==1{for(i=1;i<=NF;i++){if($i=="library")lc=i; if($i=="extend_used")eu=i; if(tolower($i)~/frag/ && !fc)fc=i}; if(eu)fc=eu; next}
    $lc==L{v=$fc; sub(/\..*/,"",v); print v; f=1; exit} END{if(!f)print D}' "$FRAGTSV"
}

NJ=${#ROWS[@]}
T=$(( THREADS / NJ > 1 ? THREADS / NJ : 1 ))
printf 'library\tread_len\tfragment_len\treadExtension3\n' > "$RES/featurecounts_settings.tsv"
SPECS=()
for r in "${ROWS[@]}"; do
  lib=${r%%$'\t'*}; rl=${READ_LEN:-${r##*$'\t'}}
  bam=$GRAC_WORK/08/bam/$lib.bam
  [[ -s $bam ]] || { echo "missing $bam" >&2; exit 1; }
  fl=$(fraglen "$lib")
  ext=$(( fl > rl ? fl - rl : 0 ))
  [[ $fl == 0 ]] && log "WARNING: no fragment length for $lib, reads not extended"
  printf '%s\t%s\t%s\t%s\n' "$lib" "$rl" "$fl" "$ext" >> "$RES/featurecounts_settings.tsv"
  out=$W/fc/$lib.txt
  SPECS+=("$lib=$out")
  if [[ -s $out && $FORCE != 1 ]]; then log "$lib: counts exist, skipping"; continue; fi
  log "$lib: featureCounts (extension $ext, $T threads)"
  ( $RUN featureCounts -F SAF -a "$SAF" -o "$out.tmp" -T "$T" -s 0 -O -Q 10 --primary --ignoreDup \
        --readExtension3 "$ext" "$bam" > "$W/logs/$lib.log" 2>&1 \
    && mv "$out.tmp" "$out" && mv "$out.tmp.summary" "$out.summary" ) &
done
fail=0; for j in $(jobs -p); do wait "$j" || fail=1; done
[[ $fail == 0 ]] || { echo "featureCounts failed, see $W/logs" >&2; exit 1; }

$RUN python "$STAGE/reshape_counts.py" "$RES" "${SPECS[@]}"
echo "$TAG" > "$RES/annotation_tag.txt"
$RUN featureCounts -v 2>&1 | grep -i 'v[0-9]' | head -1 > "$RES/featurecounts_version.txt" || true
log "stage 10 done ($TAG)"
