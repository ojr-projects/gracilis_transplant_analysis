#!/usr/bin/env bash
# Stage 09: methylome models (RENOO rebuild, renoo2.py).
#
# Inputs : $GRAC_WORK/08/bw/{library}.cpm.bw          (primary: duplicates excluded)
#          $GRAC_WORK/08/bw_dupkept/{library}.cpm.bw  (variant dupkept: duplicates kept)
#          MeDIP IP libraries + input from the sample sheet; each bigWig's .ext sidecar
#          $ANNOT/features/*.bed, $GRAC_DATA/genome/genome.fa(.fai)
#          04_RNAseq_counts_isoforms/results/rna_counts.tsv (expression deciles; skipped if absent;
#          refused if 04's annotation_tag.txt is not the current annotation tag)
# Outputs: 09_methylome_models/results/            (primary)
#          09_methylome_models/results/dupkept/    (same file names, duplicates-kept bigWigs)
#            profile_{library}.{depth,occurrence}.tsv.gz        gene x 180 bins (promoter = 1 kb)
#            profile_{library}.promoter34.{depth,occurrence}.tsv.gz   legacy 34 bp promoter bins
#            profile_{library}.feature_stats.tsv.gz             whole-feature mean depth, breadth
#            profile_{library}.intron3p.tsv                     intron 3'-terminal 200 bp counts
#            profile_inputs.txt     annotation tag, feature-BED checksum, bigWig .ext/size/mtime:
#                                   profiles are recomputed whenever any of these changes
#            models/*.tsv, models_promoter34/*.tsv, figures/*.pdf, figures/promoter34/*.pdf
#              (incl. the IP-over-Input variant: *_over_input.tsv, over_input_settings.txt,
#              *over_input*.pdf; written only if the sheet has an Input library)
#            annotation_tag.txt
#          Models and figures carry no stamp: they are rebuilt from the profiles on every run
#          (into .tmp dirs, swapped in), so the over-Input outputs always follow the profiles.
#          results/ only (genome-based, shared by both variants):
#            cpg_oe(.promoter34).tsv.gz, cpg_bin_sums.tsv, cpg_inputs.txt
#            models/variant_comparison.tsv (primary vs dupkept), models/library_depth_summary.tsv
#            (both variants), versions.txt
#
# Env vars: GRAC_REPO GRAC_DATA GRAC_WORK ANNOT THREADS (default 48) FORCE=1 (recompute profiles)
#           VARIANTS (default "primary dupkept")
#           RENOO_ARGS (extra args for `renoo2.py models`, e.g. "--rank-metric breadth_x_depth")
#           NO_DECILES=1 (run without the expression-decile model, e.g. while stage 04 is on
#           another annotation)
set -euo pipefail
source "$(dirname "$0")/../00_setup/lib.sh"

THREADS=${THREADS:-48}
FORCE=${FORCE:-0}
VARIANTS=${VARIANTS:-primary dupkept}
RENOO_ARGS=${RENOO_ARGS:-}
NO_DECILES=${NO_DECILES:-0}
PY=${PY:-$MICROMAMBA run -n annot python}

STAGE=$GRAC_REPO/09_methylome_models
RES=$STAGE/results
RNA=$GRAC_REPO/04_RNAseq_counts_isoforms/results/rna_counts.tsv
RNATAGF=$GRAC_REPO/04_RNAseq_counts_isoforms/results/annotation_tag.txt
TAG=$(basename "$(readlink -f "$ANNOT")")
LOGS=$GRAC_WORK/09/logs
mkdir -p "$RES" "$LOGS"
[[ -d $ANNOT/features ]] || die "missing $ANNOT/features"

# Retired labelling: MeDIP groups come from the sheet's `group` column (NCBI labels) only, since the
# VM/MV label item was closed on 2026-12-21. Delete any *_thesis* model table or figure an earlier
# run left in results/ or results/dupkept/ (whatever VARIANTS is), so none survives a re-run.
find "$RES" -type f \( -name '*_thesis.*' -o -name '*_thesis_*' \) -print -delete \
  | sed 's/^/[stage 09] removed stale thesis-labelled output: /' >&2

mapfile -t LIBS < <(sheet_rows MeDIP library)
[[ ${#LIBS[@]} -gt 0 ]] || die "no MeDIP libraries in $SHEET"
FEATSUM=$(cat "$ANNOT"/features/*.bed | md5sum | cut -d' ' -f1)

bwdir() { case $1 in primary) echo "$GRAC_WORK/08/bw" ;; dupkept) echo "$GRAC_WORK/08/bw_dupkept" ;;
                     *) die "unknown variant $1" ;; esac; }
outdir() { [[ $1 == primary ]] && echo "$RES" || echo "$RES/$1"; }

# expression deciles: only with RNA counts made on the same annotation
RNAARG=()
if [[ $NO_DECILES == 1 ]]; then
  log "NO_DECILES=1: expression-decile model skipped"
elif [[ -s $RNA ]]; then
  RNATAG=$(cat "$RNATAGF" 2>/dev/null || true)
  [[ $RNATAG == "$TAG" ]] || die "$RNA is for annotation '${RNATAG:-unknown}', current is '$TAG'; re-run stage 04 (or NO_DECILES=1)"
  RNAARG=(--rna-counts "$RNA")
else
  log "WARNING: $RNA missing, expression deciles skipped"
fi

# ---- CpG (genome + annotation only; shared by the variants)
CPGSTAMP=$(printf 'annotation\t%s\nfeatures_md5\t%s\ngenome\t%s\n' "$TAG" "$FEATSUM" \
           "$(stat -L -c '%s %Y' "$GENOME")")
CPID=
if [[ $FORCE == 1 || "$(cat "$RES/cpg_inputs.txt" 2>/dev/null)" != "$CPGSTAMP" \
      || ! -s $RES/cpg_oe.tsv.gz || ! -s $RES/cpg_oe.promoter34.tsv.gz || ! -s $RES/cpg_bin_sums.tsv ]]; then
  rm -f "$RES/cpg_inputs.txt"
  CT=$(( THREADS / 4 > 1 ? THREADS / 4 : 1 ))
  log "CpG o/e for annotation $TAG ($CT threads, in the background)"
  ( $PY "$STAGE/renoo2.py" cpg --features "$ANNOT/features" --genome "$GENOME" \
        --outdir "$RES" --threads "$CT" && printf '%s\n' "$CPGSTAMP" > "$RES/cpg_inputs.txt" ) \
    > "$LOGS/cpg.log" 2>&1 &
  CPID=$!
fi

# ---- profiles per variant: tied to annotation, features and the exact bigWigs used
for V in $VARIANTS; do
  BD=$(bwdir "$V"); OUT=$(outdir "$V"); mkdir -p "$OUT"
  BW=(); STAMP=$(printf 'variant\t%s\nannotation\t%s\nfeatures_md5\t%s' "$V" "$TAG" "$FEATSUM")
  for l in "${LIBS[@]}"; do
    f=$BD/$l.cpm.bw
    [[ -s $f ]] || die "missing $f (variant $V; re-run stage 08)"
    [[ -s $f.ext ]] || die "missing $f.ext (bigWig of unknown extension; re-run stage 08)"
    BW+=("$l=$f")
    STAMP+=$(printf '\n%s\t%s\t%s' "$l" "$(cat "$f.ext")" "$(stat -L -c '%s %Y' "$f")")
  done
  need=0
  [[ $FORCE == 1 || "$(cat "$OUT/profile_inputs.txt" 2>/dev/null)" != "$STAMP" ]] && need=1
  for l in "${LIBS[@]}"; do
    for x in depth.tsv.gz occurrence.tsv.gz promoter34.depth.tsv.gz promoter34.occurrence.tsv.gz \
             feature_stats.tsv.gz intron3p.tsv; do
      [[ -s $OUT/profile_$l.$x ]] || need=1
    done
  done
  if [[ $need == 1 ]]; then
    log "profiles [$V] for annotation $TAG (${#LIBS[@]} libraries, $THREADS threads)"
    rm -f "$OUT/profile_inputs.txt" "$OUT/annotation_tag.txt"
    $PY "$STAGE/renoo2.py" profile --features "$ANNOT/features" --bigwig "${BW[@]}" \
        --outdir "$OUT" --threads "$THREADS" 2>&1 | tee "$LOGS/profile_$V.log"
    printf '%s\n' "$STAMP" > "$OUT/profile_inputs.txt"
  else
    log "profiles [$V] for $TAG and current bigWigs present, skipping (FORCE=1 to redo)"
  fi
done
if [[ -n $CPID ]]; then wait "$CPID" || die "cpg failed, see $LOGS/cpg.log"; fi

# ---- models + figures: per variant, main (1 kb) and legacy (34 bp) promoter, in parallel.
# Written to .tmp dirs and swapped in, so no output of an earlier run survives.
for V in $VARIANTS; do
  OUT=$(outdir "$V")
  for P in promoter1k promoter34; do
    sfx=""; [[ $P == promoter34 ]] && sfx="_promoter34"
    mdir=$OUT/models$sfx
    fdir=$OUT/figures; [[ $P == promoter34 ]] && fdir=$OUT/figures/promoter34
    rm -rf "$mdir.tmp" "$fdir.tmp"
    ( $PY "$STAGE/renoo2.py" models --profiles "$OUT" --cpg-dir "$RES" --sample-sheet "$SHEET" \
          "${RNAARG[@]}" --outdir "$mdir.tmp" --promoter $P --variant "$V" $RENOO_ARGS \
      && $PY "$STAGE/renoo2.py" plot --models "$mdir.tmp" --figdir "$fdir.tmp" \
      && rm -rf "$mdir" && mv "$mdir.tmp" "$mdir" \
      && mkdir -p "$fdir" && rm -f "$fdir"/*.pdf && mv "$fdir.tmp"/*.pdf "$fdir"/ && rmdir "$fdir.tmp" ) \
      > "$LOGS/models_$V$sfx.log" 2>&1 &
  done
done
fail=0; for j in $(jobs -p); do wait "$j" || fail=1; done
cat "$LOGS"/models_*.log
[[ $fail == 0 ]] || die "models/plot failed"

# ---- primary vs duplicates-kept
if [[ " $VARIANTS " == *" primary "* && " $VARIANTS " == *" dupkept "* ]]; then
  $PY "$STAGE/renoo2.py" compare --primary "$RES" --dupkept "$RES/dupkept" --sample-sheet "$SHEET" \
      --outdir "$RES/models"
  { cat "$RES/models/library_depth_summary.tsv"; tail -n +2 "$RES/dupkept/models/library_depth_summary.tsv"; } \
    > "$RES/models/library_depth_summary.tsv.tmp"
  mv "$RES/models/library_depth_summary.tsv.tmp" "$RES/models/library_depth_summary.tsv"
fi

for V in $VARIANTS; do echo "$TAG" > "$(outdir "$V")/annotation_tag.txt"; done
$PY -c 'import sys, numpy, pandas, matplotlib, pyBigWig, pysam; print("python", sys.version.split()[0]); print("numpy", numpy.__version__); print("pandas", pandas.__version__); print("matplotlib", matplotlib.__version__); print("pyBigWig", pyBigWig.__version__ if hasattr(pyBigWig, "__version__") else "?"); print("pysam", pysam.__version__)' \
  > "$RES/versions.txt" 2>/dev/null || true
mkdir -p "$RES/logs" && cp "$LOGS"/*.log "$RES/logs/" 2>/dev/null || true
log "stage 09 done ($TAG; variants: $VARIANTS)"
