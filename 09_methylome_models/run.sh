#!/usr/bin/env bash
# Stage 09: methylome models (RENOO rebuild, renoo2.py).
#
# Inputs : $GRAC_WORK/08/bw/{library}.cpm.bw (MeDIP IP libraries + input, from the sample sheet)
#          $ANNOT/features/*.bed, $GRAC_DATA/genome/genome.fa(.fai)
#          04_RNAseq_counts_isoforms/results/rna_counts.tsv (expression deciles; skipped if absent)
# Outputs: 09_methylome_models/results/
#            profile_{library}.{depth,occurrence}.tsv.gz        gene x 180 bins (promoter = 1 kb)
#            profile_{library}.promoter34.{depth,occurrence}.tsv.gz   legacy 34 bp promoter bins
#            profile_{library}.feature_stats.tsv.gz             whole-feature mean depth, breadth
#            profile_{library}.intron3p.tsv                     intron 3'-terminal 200 bp counts
#            cpg_oe(.promoter34).tsv.gz                         CpG o/e per gene x bin
#            models/*.tsv, models_promoter34/*.tsv, figures/*.pdf, figures/promoter34/*.pdf
#            annotation_tag.txt
#
# Env vars: GRAC_REPO GRAC_DATA GRAC_WORK ANNOT THREADS (default 48) FORCE=1 (recompute profiles)
#           RENOO_ARGS (extra args for `renoo2.py models`, e.g. "--rank-metric breadth_x_depth")
set -euo pipefail

GRAC_REPO=${GRAC_REPO:-$HOME/gracilis_transplant_analysis}
GRAC_DATA=${GRAC_DATA:-$HOME/data}
GRAC_WORK=${GRAC_WORK:-$HOME/work}
ANNOT=${ANNOT:-$GRAC_WORK/02/annotation/current}
THREADS=${THREADS:-48}
FORCE=${FORCE:-0}
RENOO_ARGS=${RENOO_ARGS:-}
PY=${PY:-micromamba run -n annot python}

STAGE=$GRAC_REPO/09_methylome_models
RES=$STAGE/results
SHEET=$GRAC_REPO/00_setup/sample_sheet.tsv
RNA=$GRAC_REPO/04_RNAseq_counts_isoforms/results/rna_counts.tsv
TAG=$(basename "$(readlink -f "$ANNOT")")
mkdir -p "$RES" "$GRAC_WORK/09/logs"
LOGS=$GRAC_WORK/09/logs
log() { echo "[$(date '+%F %T')] $*"; }

mapfile -t LIBS < <(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)h[$i]=i;next} $h["assay"]=="MeDIP"{print $h["library"]}' "$SHEET")
BW=()
for l in "${LIBS[@]}"; do
  f=$GRAC_WORK/08/bw/$l.cpm.bw
  [[ -s $f ]] || { echo "missing $f" >&2; exit 1; }
  BW+=("$l=$f")
done

# profiles are tied to the annotation: recompute when the tag changes
OLDTAG=$(cat "$RES/annotation_tag.txt" 2>/dev/null || true)
need=0
[[ $FORCE == 1 || $OLDTAG != "$TAG" ]] && need=1
for l in "${LIBS[@]}"; do [[ -s $RES/profile_$l.depth.tsv.gz ]] || need=1; done
[[ -s $RES/cpg_oe.tsv.gz ]] || need=1

if [[ $need == 1 ]]; then
  log "profiles + CpG for annotation $TAG (${#LIBS[@]} libraries, $THREADS threads)"
  rm -f "$RES/annotation_tag.txt"
  # CpG uses only the genome: run beside the bigWig profiling
  CT=$(( THREADS / 4 > 1 ? THREADS / 4 : 1 ))
  $PY "$STAGE/renoo2.py" cpg --features "$ANNOT/features" --genome "$GRAC_DATA/genome/genome.fa" \
      --outdir "$RES" --threads "$CT" > "$LOGS/cpg.log" 2>&1 &
  CPID=$!
  $PY "$STAGE/renoo2.py" profile --features "$ANNOT/features" --bigwig "${BW[@]}" \
      --outdir "$RES" --threads "$THREADS" 2>&1 | tee "$LOGS/profile.log"
  wait $CPID || { echo "cpg failed, see $LOGS/cpg.log" >&2; exit 1; }
  echo "$TAG" > "$RES/annotation_tag.txt"
else
  log "profiles for $TAG present, skipping (FORCE=1 to redo)"
fi

RNAARG=()
[[ -s $RNA ]] && RNAARG=(--rna-counts "$RNA") || log "WARNING: $RNA missing, expression deciles skipped"

# models + figures for the main (1 kb) and legacy (34 bp) promoter definitions, in parallel
for P in promoter1k promoter34; do
  sfx=""; [[ $P == promoter34 ]] && sfx="_promoter34"
  fdir=$RES/figures; [[ $P == promoter34 ]] && fdir=$RES/figures/promoter34
  ( $PY "$STAGE/renoo2.py" models --profiles "$RES" --sample-sheet "$SHEET" "${RNAARG[@]}" \
        --outdir "$RES/models$sfx" --promoter $P $RENOO_ARGS \
    && $PY "$STAGE/renoo2.py" plot --models "$RES/models$sfx" --figdir "$fdir" ) \
    > "$LOGS/models$sfx.log" 2>&1 &
done
fail=0; for j in $(jobs -p); do wait "$j" || fail=1; done
cat "$LOGS"/models*.log
[[ $fail == 0 ]] || { echo "models/plot failed" >&2; exit 1; }
mkdir -p "$RES/logs" && cp "$LOGS"/*.log "$RES/logs/" 2>/dev/null || true
log "stage 09 done ($TAG)"
