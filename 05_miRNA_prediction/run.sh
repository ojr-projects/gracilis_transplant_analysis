#!/usr/bin/env bash
# Stage 05 end to end: references -> miRDeep2 -> Rfam check -> curation -> results/.
# Env: SOURCE (split | unsplit), THREADS (32), MIN_SCORE (4), RESCUE_MIN_SCORE (1), MIN_IDENTITY (0.75),
#      MIN_STAR_READS (5), FLANK (10), RFAM_POLICY (drop), plus those of run_mirdeep2.sh.
set -euo pipefail
GRAC_REPO=${GRAC_REPO:-$HOME/gracilis_transplant_analysis}
GRAC_DATA=${GRAC_DATA:-$HOME/data}
GRAC_WORK=${GRAC_WORK:-$HOME/work}
export GRAC_REPO GRAC_DATA GRAC_WORK
HERE=$GRAC_REPO/05_miRNA_prediction
RES=$HERE/results
W=$GRAC_WORK/05
mkdir -p "$RES" "$W"

# SOURCE picks the miRDeep2 result that is curated: split (default and final, decided 2026-12-21;
# $W/split, made beforehand by run_mirdeep2_split.sh) or unsplit (reference only; $W/mirdeep2,
# made here by run_mirdeep2.sh).
SOURCE=${SOURCE:-split}
MM="${MICROMAMBA:-$HOME/bin/micromamba}"
case "$SOURCE" in
  unsplit) D=$W/mirdeep2; bash "$HERE/get_references.sh"; bash "$HERE/run_mirdeep2.sh" ;;
  split)   D=$W/split;    [ -s "$D/result.csv" ] || { echo "[05] no $D/result.csv: run run_mirdeep2_split.sh first" >&2; exit 1; } ;;
  *) echo "[05] SOURCE must be unsplit or split" >&2; exit 1 ;;
esac
CSV=$D/result.csv

# explicit Rfam check of every candidate (miRDeep2's own alert needs two parts of a hairpin to hit)
RF=$W/rfam/rfam_hits.candidates.$SOURCE.tsv
"$MM" run -n mirna python3 "$HERE/rfam_check.py" --result-csv "$CSV" \
  --index "${MAMBA_ROOT_PREFIX:-$HOME/mamba}/envs/mirna/bin/indexes/Rfam_index" \
  --workdir "$W/rfam/$SOURCE" --out "$RF"

"$MM" run -n mirna python3 "$HERE/curate.py" \
  --result-csv "$CSV" --refs-dir "$W/refs" --genome "$GRAC_DATA/genome/genome.fa" \
  --flank "${FLANK:-10}" --rfam-hits "$RF" --rfam-policy "${RFAM_POLICY:-drop}" \
  --min-score "${MIN_SCORE:-4}" --rescue-min-score "${RESCUE_MIN_SCORE:-1}" \
  --min-identity "${MIN_IDENTITY:-0.75}" --min-star-reads "${MIN_STAR_READS:-5}" \
  --outdir "$RES" > "$RES/curate.log.tmp" 2>&1 || { cat "$RES/curate.log.tmp" >&2; exit 1; }
mv "$RES/curate.log.tmp" "$RES/curate.log"; cat "$RES/curate.log"
echo "$SOURCE" > "$RES/mirdeep2_source.txt"

# small provenance copies for the repo
gzip -c "$CSV" > "$RES/mirdeep2_result.csv.gz"
cp "$W/refs/manifest.tsv" "$RES/references_manifest.tsv"
cp "$W/reads/reads_collapsed.tags.tsv" "$RES/collapse_tags.tsv"
cp "$W/run_mirdeep2.log" "$RES/run_mirdeep2.log"
echo "[05] $(grep -c '^>' "$RES/mirnas.fa") curated miRNAs -> $RES"
