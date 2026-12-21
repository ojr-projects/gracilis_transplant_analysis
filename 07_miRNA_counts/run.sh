#!/usr/bin/env bash
# Stage 07: per-library counts of the curated miRNAs (see count_mirnas.py for the rule).
# Inputs : 05_miRNA_prediction/results/{mirnas.fa,precursors.fa,mature_precursor_map.tsv}
#          $GRAC_DATA/reads/trim/{library}_R1.fastq.gz for assay == miRNA in the sample sheet
# Outputs: 07_miRNA_counts/results/{mirna_counts.tsv,assignment_summary.tsv,unassigned_top.tsv,
#          inputs.tsv (md5 of mirnas.fa / precursors.fa / mature_precursor_map.tsv + parameters),run.log}
# No skip guard on purpose: counting takes minutes and always recomputing means the counts can
# never be stale w.r.t. a regenerated miRNA set; inputs.tsv records which set they came from.
# Runtime: ~2-4 min (12 libraries in parallel, one process each).
# Env    : THREADS (12), UP (2), DOWN (5), MISMATCHES (1)
set -euo pipefail
source "$(dirname "$0")/../00_setup/lib.sh"
THREADS=${THREADS:-12}
P05=$GRAC_REPO/05_miRNA_prediction/results
HERE=$GRAC_REPO/07_miRNA_counts
RES=$HERE/results
mkdir -p "$RES"
for f in mirnas.fa precursors.fa mature_precursor_map.tsv; do
  [[ -s $P05/$f ]] || { echo "missing $P05/$f (run stage 05)" >&2; exit 1; }
done
wait_env mirna
mrun mirna python3 "$HERE/count_mirnas.py" \
  --mirnas "$P05/mirnas.fa" --precursors "$P05/precursors.fa" --map "$P05/mature_precursor_map.tsv" \
  --sample-sheet "$GRAC_REPO/00_setup/sample_sheet.tsv" --reads-dir "$GRAC_DATA/reads/trim" \
  --up "${UP:-2}" --down "${DOWN:-5}" --mismatches "${MISMATCHES:-1}" --threads "$THREADS" \
  --out-counts "$RES/mirna_counts.tsv" --out-summary "$RES/assignment_summary.tsv" \
  --out-unassigned "$RES/unassigned_top.tsv" --out-inputs "$RES/inputs.tsv" 2>&1 | tee "$RES/run.log"
