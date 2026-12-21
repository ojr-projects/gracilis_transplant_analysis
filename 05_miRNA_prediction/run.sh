#!/usr/bin/env bash
# Stage 05 end to end: references -> miRDeep2 -> curation -> results/.
# Env: THREADS (32), MIN_SCORE (4), RESCUE_MIN_SCORE (1), MIN_IDENTITY (0.75),
#      MIN_STAR_READS (5), plus those of run_mirdeep2.sh.
set -euo pipefail
GRAC_REPO=${GRAC_REPO:-$HOME/gracilis_transplant_analysis}
GRAC_DATA=${GRAC_DATA:-$HOME/data}
GRAC_WORK=${GRAC_WORK:-$HOME/work}
export GRAC_REPO GRAC_DATA GRAC_WORK
HERE=$GRAC_REPO/05_miRNA_prediction
RES=$HERE/results
W=$GRAC_WORK/05
mkdir -p "$RES" "$W"

bash "$HERE/get_references.sh"
bash "$HERE/run_mirdeep2.sh"

micromamba run -n mirna python3 "$HERE/curate.py" \
  --result-csv "$W/mirdeep2/result.csv" --refs-dir "$W/refs" --genome "$GRAC_DATA/genome/genome.fa" \
  --min-score "${MIN_SCORE:-4}" --rescue-min-score "${RESCUE_MIN_SCORE:-1}" \
  --min-identity "${MIN_IDENTITY:-0.75}" --min-star-reads "${MIN_STAR_READS:-5}" \
  --outdir "$RES" 2>&1 | tee "$RES/curate.log"

# small provenance copies for the repo
gzip -c "$W/mirdeep2/result.csv" > "$RES/mirdeep2_result.csv.gz"
cp "$W/refs/manifest.tsv" "$RES/references_manifest.tsv"
cp "$W/reads/reads_collapsed.tags.tsv" "$RES/collapse_tags.tsv"
cp "$W/run_mirdeep2.log" "$RES/run_mirdeep2.log"
echo "[05] $(grep -c '^>' "$RES/mirnas.fa") curated miRNAs -> $RES"
