#!/usr/bin/env bash
# Stage 05 core: pooled collapsed reads -> bowtie (v1) genome mapping -> miRDeep2.
#
# Steps (each skipped when its output exists):
#   1. genome copy for miRDeep2: non-ACGTN -> N (miRDeep2's sanity check rejects IUPAC)
#   2. bowtie-build (v1), --threads $THREADS                         ~15-25 min
#   3. collapse_reads.py: 12 libraries -> tagged reads (s01..s12),
#      dropping sequences with pooled count < MIN_POOLED_COUNT (2)    ~3-5 min
#   4. bowtie mapping, same parameters as mapper.pl -c -j -l 18 -m -p -s -t -v:
#        bowtie -f -n 0 -e 80 -l 18 -a -m 5 --best --strata -p $THREADS
#      then convert_bowtie_output.pl -> .arf                         ~5-15 min
#   5. miRDeep2.pl reads.fa genome.fa reads.arf none related_mature.fa none
#        -P (miRBase >=18 5p/3p names) -d (no PDFs: big time saving) -g $MAX_PRECURSORS
#      miRDeep2's core (excision, RNAfold, randfold, scoring) is single-threaded and
#      cannot be split across processes. Expected 2-6 h for ~130 M pooled reads on a
#      589 Mb genome; randfold is the largest single cost and is kept (curation needs it).
#
# Env: THREADS (32), MIN_POOLED_COUNT (2), MAX_PRECURSORS (50000, miRDeep2 default),
#      GRAC_DATA, GRAC_WORK, GRAC_REPO.  Refs from get_references.sh in $GRAC_WORK/05/refs.
set -euo pipefail
GRAC_REPO=${GRAC_REPO:-$HOME/gracilis_transplant_analysis}
GRAC_DATA=${GRAC_DATA:-$HOME/data}
GRAC_WORK=${GRAC_WORK:-$HOME/work}
THREADS=${THREADS:-32}
MIN_POOLED_COUNT=${MIN_POOLED_COUNT:-2}
MAX_PRECURSORS=${MAX_PRECURSORS:-50000}
HERE=$GRAC_REPO/05_miRNA_prediction
W=$GRAC_WORK/05
RUN="micromamba run -n mirna"
mkdir -p "$W/genome" "$W/reads" "$W/mirdeep2"
LOG=$W/run_mirdeep2.log
log() { echo "[$(date -u +%FT%TZ)] $*" | tee -a "$LOG"; }

GENOME=$W/genome/genome.mirdeep.fa
IDX=$W/genome/genome
READS=$W/reads/reads_collapsed
ARF=$W/reads/reads_vs_genome.arf
REL=$W/refs/related_mature.fa
[[ -s $REL ]] || { echo "run get_references.sh first ($REL missing)" >&2; exit 1; }

# 1. genome
if [[ ! -s $GENOME ]]; then
  log "genome copy (IUPAC -> N)"
  awk '/^>/ {print $1; next} {s=toupper($0); gsub(/[^ACGTN]/,"N",s); print s}' \
    "$GRAC_DATA/genome/genome.fa" > "$GENOME.tmp" && mv "$GENOME.tmp" "$GENOME"
fi

# 2. bowtie index (runs in the background while reads are collapsed)
if [[ ! -s $IDX.1.ebwt && ! -s $IDX.1.ebwtl ]]; then
  log "bowtie-build"
  ( $RUN bowtie-build --threads "$THREADS" "$GENOME" "$IDX.tmp" > "$W/genome/bowtie-build.log" 2>&1 \
    && for f in "$IDX".tmp.*; do mv "$f" "${f/.tmp./.}"; done ) &
  BUILD_PID=$!
fi

# 3. collapse
if [[ ! -s $READS.fa ]]; then
  log "collapse reads (min pooled count $MIN_POOLED_COUNT)"
  $RUN python3 "$HERE/collapse_reads.py" --sample-sheet "$GRAC_REPO/00_setup/sample_sheet.tsv" \
    --reads-dir "$GRAC_DATA/reads/trim" --out "$READS" --min-pooled-count "$MIN_POOLED_COUNT" \
    --threads 12 2>&1 | tee -a "$LOG"
fi
if [[ -n ${BUILD_PID:-} ]]; then wait "$BUILD_PID"; log "bowtie-build done"; fi

# 4. map
if [[ ! -s $ARF ]]; then
  log "bowtie map"
  $RUN bowtie -p "$THREADS" -f -n 0 -e 80 -l 18 -a -m 5 --best --strata "$IDX" "$READS.fa" \
    > "$W/reads/reads_vs_genome.bwt" 2> "$W/reads/bowtie.log"
  $RUN convert_bowtie_output.pl "$W/reads/reads_vs_genome.bwt" > "$ARF.tmp" && mv "$ARF.tmp" "$ARF"
  rm -f "$W/reads/reads_vs_genome.bwt"
  cat "$W/reads/bowtie.log" | tee -a "$LOG"
fi

# 5. miRDeep2 (runs inside its own dir; writes result_<time>.csv etc.)
cd "$W/mirdeep2"
if ! ls result_*.csv >/dev/null 2>&1; then
  log "miRDeep2.pl start"
  $RUN miRDeep2.pl "$READS.fa" "$GENOME" "$ARF" none "$REL" none \
    -P -d -g "$MAX_PRECURSORS" -r gracilis > mirdeep2.stdout 2> report.log
  log "miRDeep2.pl done"
fi
RES=$(ls -t result_*.csv | head -1)
ln -sf "$RES" result.csv
log "result: $W/mirdeep2/$RES"
$RUN miRDeep2.pl 2>&1 | grep -m1 -i 'mirdeep2' | sed 's/^/version: /' >> "$LOG" || true
