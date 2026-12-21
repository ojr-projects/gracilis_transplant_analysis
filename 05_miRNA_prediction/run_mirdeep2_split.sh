#!/usr/bin/env bash
# Stage 05, fast provisional route: miRDeep2 split by scaffold and run in parallel.
#
# Reuses run_mirdeep2.sh steps 1-4 (genome.mirdeep.fa, reads_collapsed.fa, reads_vs_genome.arf,
# refs/related_mature.fa) and leaves the unsplit run in $GRAC_WORK/05/mirdeep2 untouched.
#
# NOT the final route (2026-12-21): the result differs systematically from the unsplit run.
# prepare_signature.pl aligns reads to the excised precursors with bowtie --best --strata, so a
# read whose best-matching precursor is in another chunk is also counted at a worse-matching
# (paralogous) precursor in this chunk: 31% more read-to-precursor alignments, scores higher at
# 233 of 1,054 matched loci. Use it for a quick first look; run.sh curates the unsplit run.
#
# How per-scaffold chunks approximate the unsplit run (miRDeep2 v2.0.1.x source):
#   * excision, RNAfold, randfold and scoring are per precursor; the reads FASTA is
#     passed whole to every chunk because prepare_signature.pl re-aligns all reads to the
#     excised precursors (1 mismatch), not only the reads in the ARF (but see above).
#   * Run-global 1: excise_precursors_iterative_final.pl picks the lowest read-stack height z
#     (1..49) whose precursor count is < -g (50000) over the WHOLE genome. Per-chunk runs would
#     each pick a lower z. We pin z with miRDeep2.pl -a z, which calls excise_precursors.pl
#     -a z (same freq>=z / downstream-max / already-excised rule). z is read from the unsplit
#     run's tmp/precursors.fa_stack (written as soon as its excision step finishes) unless
#     STACK_MIN is set.
#   * Run-global 2: parse_mappings.pl -i 5 counts mappings per read inside the ARF it gets;
#     split_partition.py drops reads with >5 mappings in the FULL ARF first (no-op with bowtie -m 5).
#   * Run-global 3: survey (permuted controls -> false-positive estimates) is per run. We
#     concatenate every chunk's output.mrd and tmp/output_permuted.mrd (permutation k pooled
#     across chunks) and re-run survey.pl once, then split_merge.py rewrites the probability
#     column from it.
#   * Each chunk runs in its own dir (miRDeep2 writes mirdeep_runs/, result_<time>.csv to cwd).
#   * Precursor ids are <scaffold>_<counter>; the counter is genome-wide in the unsplit run, so
#     ids differ between runs: compare by coordinates (compare_split_vs_unsplit.py).
#
# Env: CHUNKS (40), JOBS (= CHUNKS), STACK_MIN (auto), STACK_WAIT_MIN (240), ALLOW_PARTIAL (0),
#      GRAC_REPO, GRAC_WORK.  Outputs in $GRAC_WORK/05/split/.  Resumable per chunk.
set -euo pipefail
export PATH=$HOME/bin:$PATH
export MAMBA_ROOT_PREFIX=${MAMBA_ROOT_PREFIX:-$HOME/mamba}
GRAC_REPO=${GRAC_REPO:-$HOME/gracilis_transplant_analysis}
GRAC_WORK=${GRAC_WORK:-$HOME/work}
CHUNKS=${CHUNKS:-40}
JOBS=${JOBS:-$CHUNKS}
STACK_WAIT_MIN=${STACK_WAIT_MIN:-240}
ALLOW_PARTIAL=${ALLOW_PARTIAL:-0}
HERE=$GRAC_REPO/05_miRNA_prediction
W=$GRAC_WORK/05
S=$W/split
RUN="micromamba run -n mirna"
mkdir -p "$S"
LOG=$S/run_split.log
log() { echo "[$(date -u +%FT%TZ)] $*" | tee -a "$LOG"; }

GENOME=$W/genome/genome.mirdeep.fa
READS=$W/reads/reads_collapsed.fa
ARF=$W/reads/reads_vs_genome.arf
REL=$W/refs/related_mature.fa

# 0. wait for inputs (run_mirdeep2.sh writes the ARF via .tmp + mv, so -s means complete)
until [[ -s $ARF && -s $READS && -s $GENOME && -s $REL ]]; do
  log "waiting for run_mirdeep2.sh steps 1-4 ($ARF)"; sleep 120
done

# 1. stack-height cutoff of the unsplit run
# A re-run after all chunks are DONE (e.g. to redo only the merge/survey) reuses the recorded
# cutoff, so it never waits on the unsplit run; steps 2-3 are then skipped per chunk and only
# step 4 (survey + merge, ~1 min) and step 5 run. The merge always re-runs.
if [[ -z ${STACK_MIN:-} && -s $S/stack_min.txt ]]; then
  STACK_MIN=$(tr -dc '0-9' < "$S/stack_min.txt"); log "stack-height cutoff from $S/stack_min.txt: $STACK_MIN"
fi
if [[ -z ${STACK_MIN:-} ]]; then
  t0=$(date +%s)
  while :; do
    f=$(ls -t "$W"/mirdeep2/mirdeep_runs/run_*/tmp/precursors.fa_stack 2>/dev/null | head -1 || true)
    if [[ -n $f && -s $f ]]; then STACK_MIN=$(tr -dc '0-9' < "$f"); break; fi
    if (( $(date +%s) - t0 > STACK_WAIT_MIN * 60 )); then
      log "ERROR: unsplit run has not written precursors.fa_stack; set STACK_MIN"; exit 1
    fi
    log "waiting for unsplit excision cutoff (precursors.fa_stack)"; sleep 60
  done
  log "stack-height cutoff from unsplit run: $STACK_MIN ($f)"
fi
[[ $STACK_MIN =~ ^[1-9][0-9]*$ ]] || { log "ERROR: bad STACK_MIN '$STACK_MIN'"; exit 1; }
echo "$STACK_MIN" > "$S/stack_min.txt"

# 2. partition (skipped when done). A new partition first removes every old chunk dir, so a
# re-partition with fewer CHUNKS cannot pick up stale higher-numbered chunks.
if [[ ! -s $S/partition_stats.tsv ]]; then
  log "partition into $CHUNKS chunks (removing old chunk dirs)"
  rm -rf "$S"/chunk_* "$S/partition.tsv"
  $RUN python3 "$HERE/split_partition.py" --genome "$GENOME" --arf "$ARF" --outdir "$S" \
    --chunks "$CHUNKS" 2>&1 | tee -a "$LOG"
  [[ -s $S/partition_stats.tsv ]] || { log "ERROR: partition failed"; exit 1; }
fi
# the chunk list always comes from the partition table, never from a directory glob
mapfile -t CHUNK_DIRS < <(awk -F'\t' -v s="$S" 'NR > 1 && $1 != "" {print s "/" $1}' "$S/partition_stats.tsv")
NCH=${#CHUNK_DIRS[@]}
(( NCH > 0 )) || { log "ERROR: no chunks in $S/partition_stats.tsv"; exit 1; }
(( NCH == CHUNKS )) || log "note: partition has $NCH chunks (CHUNKS=$CHUNKS applies only to a new partition)"
for d in "${CHUNK_DIRS[@]}"; do [[ -d $d ]] || { log "ERROR: $d listed in partition_stats.tsv but missing"; exit 1; }; done
for d in "$S"/chunk_*; do
  [[ " ${CHUNK_DIRS[*]} " == *" $d "* ]] || log "WARNING: $d is not in partition_stats.tsv; ignored"
done

# 3. per-chunk miRDeep2 (same options as the unsplit run, -g replaced by -a STACK_MIN)
run_chunk() {
  local d=$1
  cd "$d"
  [[ -e DONE || -e EMPTY ]] && return 0
  rm -rf mirdeep_runs result_*.csv result_*.html result_*.bed pdfs_* expression_* \
    mirna_results_* error_*.log FAILED
  # (no '-r': miRDeep2.pl accepts but never reads it; the Rfam step always runs, see rfam_check.py)
  if $RUN miRDeep2.pl "$READS" "$d/genome.fa" "$d/reads_vs_genome.arf" none "$REL" none \
      -P -d -a "$STACK_MIN" > mirdeep2.stdout 2> report.log \
      && ls result_*.csv >/dev/null 2>&1; then
    touch DONE
  elif grep -q 'No precursors excised' report.log; then
    touch EMPTY   # no read stack >= STACK_MIN on these scaffolds: nothing to report
  else
    touch FAILED; echo "chunk failed: $d (see $d/report.log)" >&2; return 1
  fi
}
export -f run_chunk
export READS REL STACK_MIN RUN
log "miRDeep2 on $NCH chunks, $JOBS concurrent, -a $STACK_MIN"
# failures are counted below from the markers, so a non-zero xargs exit is not fatal here
printf '%s\n' "${CHUNK_DIRS[@]}" | xargs -P "$JOBS" -I{} bash -c 'run_chunk "$1"' _ {} 2>&1 | tee -a "$LOG" || true

# every chunk must end DONE or EMPTY; a chunk killed without a marker (e.g. OOM SIGKILL) counts
# as missing, never silently left out of the merge
nd=0; ne=0; BAD=()
for d in "${CHUNK_DIRS[@]}"; do
  if [[ -e $d/DONE ]]; then nd=$((nd + 1))
  elif [[ -e $d/EMPTY ]]; then ne=$((ne + 1))
  else BAD+=("$d"); fi
done
log "chunks: $NCH in partition, done $nd, empty $ne, failed/unfinished ${#BAD[@]}"
if (( nd + ne != NCH )); then
  for d in "${BAD[@]}"; do
    log "NOT DONE $d ($([[ -e $d/FAILED ]] && echo FAILED || echo 'no marker')): $(tail -n 3 "$d/report.log" 2>/dev/null | tr '\n' ' ')"
  done
  (( ALLOW_PARTIAL == 1 )) || { log "not merging (rerun to retry, or ALLOW_PARTIAL=1)"; exit 1; }
  log "WARNING: ALLOW_PARTIAL=1: merging $nd of $NCH chunks"
fi
(( nd > 0 )) || { log "ERROR: no chunk produced a result"; exit 1; }

# 4. merged survey from pooled permuted controls, then merged result.csv
: > "$S/merged_output.mrd"; : > "$S/merged_output_permuted.mrd"; CSVS=()
for d in "${CHUNK_DIRS[@]}"; do
  [[ -e $d/DONE ]] || continue
  r=$(ls -td "$d"/mirdeep_runs/run_* | head -1)
  cat "$r/output.mrd" >> "$S/merged_output.mrd"
  cat "$r/tmp/output_permuted.mrd" >> "$S/merged_output_permuted.mrd"
  CSVS+=("$(ls -t "$d"/result_*.csv | head -1)")
done
# survey.pl only prints the 'novel miRNAs reported / estimated false positives / estimated true
# positives' (and known-miRNA) columns when given -b <this-species mature ref> -c <signature.arf>.
# miRDeep2.pl passes them only when a this-species reference is given; we run with 'none'
# (no A. gracilis miRNAs in miRBase), so its own survey lacks those columns too. With an empty
# reference (/dev/null) no hairpin counts as known, every hairpin is novel, and survey.pl prints
# the full table; the 'known miRNAs ...' columns are then meaningless (empty reference).
rm -f "$S/survey.csv"
$RUN survey.pl "$S/merged_output.mrd" -a "$S/merged_output_permuted.mrd" -b /dev/null -c /dev/null \
  -d "$STACK_MIN" > "$S/survey.csv.tmp" && mv "$S/survey.csv.tmp" "$S/survey.csv" || true
SURVEY_ARG=(--survey "$S/survey.csv")
[[ -s $S/survey.csv ]] && head -1 "$S/survey.csv" | grep -q 'novel miRNAs, estimated true positives' || { log "WARNING: survey.pl failed or table incomplete, summing per-chunk surveys"; SURVEY_ARG=(); }
$RUN python3 "$HERE/split_merge.py" --chunk-csv "${CSVS[@]}" "${SURVEY_ARG[@]}" \
  --out "$S/result.csv" --stats "$S/merge_stats.tsv" 2>&1 | tee -a "$LOG"
log "merged result: $S/result.csv"

# 5. comparison with the unsplit reference, when it exists
if [[ -e $W/mirdeep2/result.csv ]]; then
  $RUN python3 "$HERE/compare_split_vs_unsplit.py" --a "$S/result.csv" --b "$W/mirdeep2/result.csv" \
    --out-tsv "$S/compare_split_vs_unsplit.tsv" | tee "$S/compare_split_vs_unsplit.txt" | tee -a "$LOG"
else
  log "unsplit result not there yet; later run: python3 $HERE/compare_split_vs_unsplit.py --a $S/result.csv --b $W/mirdeep2/result.csv"
fi
