#!/usr/bin/env bash
# Stage 13: differential transcript usage between treatment groups, and the splicing hypothesis. Local run.
#
# Inputs : the salmon quantifications and tx2gene.tsv of the transfer archive (HANDOFF, default handoff/),
#          and results of stages 03, 04, 11 and 12.
# Outputs: 13_isoform_usage/results/ (see README).
#
# Everything is built in results.tmp.<pid> and renamed to results/ only after every step succeeded; a failure at any
# point leaves the earlier results/ as it was, also between the two renames of the swap.
#
# Env vars: HANDOFF, THREADS (default 6; a DEXSeq worker can take 1.3 GB), SEED (20261223, draws the mock labels), MOCKS (50), DEX_MOCKS (8),
#           ENV_PY (analysis), ENV_R (dtu_r)
set -euo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
source "$HERE/../00_setup/lib.sh"
HANDOFF=${HANDOFF:-$GRAC_REPO/handoff}
THREADS=${THREADS:-6}
SEED=${SEED:-20261223}
MOCKS=${MOCKS:-50}
DEX_MOCKS=${DEX_MOCKS:-8}
ENV_PY=${ENV_PY:-analysis}
ENV_R=${ENV_R:-dtu_r}
RES=$GRAC_REPO/13_isoform_usage/results
TMP=$RES.tmp.$$
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1

for e in "$ENV_PY" "$ENV_R"; do
  [ -e "$MAMBA_ROOT_PREFIX/envs/$e/.ready" ] || die "micromamba env '$e' not ready in $MAMBA_ROOT_PREFIX (see README)"
done
# On any exit: drop unfinished output; if the swap stopped half-way, put the earlier results back.
cleanup() {
  rm -rf "$TMP"
  if [ -d "$TMP.old" ]; then
    if [ -e "$RES" ]; then rm -rf "$TMP.old"; else mv "$TMP.old" "$RES"; fi
  fi
}
trap cleanup EXIT
# A kill -9 inside the swap leaves no chance to clean up: recover the earlier results now.
for o in "$RES".tmp.*.old; do
  if [ -d "$o" ] && [ ! -e "$RES" ]; then log "restoring results/ from $(basename "$o")"; mv "$o" "$RES"; fi
done
mkdir -p "$TMP"
START=$SECONDS

log "checking inputs"
mrun "$ENV_PY" python3 "$HERE/check_inputs.py" --repo "$GRAC_REPO" --handoff "$HANDOFF" --out "$TMP/inputs.tsv"
log "differential transcript usage and calibration"
mrun "$ENV_R" Rscript "$HERE/dtu.R" --quant "$HANDOFF/isoforms/salmon" --tx2gene "$HANDOFF/genome/tx2gene.tsv" \
  --sheet "$SHEET" --outdir "$TMP" --threads "$THREADS" --mocks "$MOCKS" --dex-mocks "$DEX_MOCKS" --seed "$SEED"
log "functional tests"
mrun "$ENV_PY" python3 "$HERE/enrich.py" --repo "$GRAC_REPO" --outdir "$TMP"

{ printf 'seed\t%s\tNA\nmocks\t%s\tNA\ndexseq_mocks\t%s\tNA\n' "$SEED" "$MOCKS" "$DEX_MOCKS"
  sed 's/$/\tNA/' "$TMP/_versions.txt"
  mrun "$ENV_PY" python3 -c 'import sys, numpy, pandas, scipy, statsmodels
print("python", sys.version.split()[0], "NA", sep="\t")
for m in (numpy, pandas, scipy, statsmodels): print(m.__name__, m.__version__, "NA", sep="\t")'
} >> "$TMP/inputs.tsv"
rm -f "$TMP"/_*
if [ -d "$RES" ]; then mv "$RES" "$TMP.old"; fi
mv "$TMP" "$RES"
rm -rf "$TMP.old"
log "done in $((SECONDS - START)) s"
