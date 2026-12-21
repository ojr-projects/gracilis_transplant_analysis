#!/usr/bin/env bash
# Stage 11: DESeq2 contrasts (RNA, miRNA) and fold-change-only MeDIP contrasts.
#
# Inputs : 04_RNAseq_counts_isoforms/results/rna_counts.tsv
#          07_miRNA_counts/results/mirna_counts.tsv
#          10_MeDIP_counts/results/medip_counts_{promoter,exon,intron,genebody}.tsv
# Outputs: 11_contrasts/results/ (see README). Any assay whose input is missing is skipped with a note.
#
# Env vars: GRAC_REPO THREADS (default 12) MIN_TOTAL (default 10) MEDIP_MIN_MEAN (10) MEDIP_MIN_LFC (1)
#           BASELINE_DIR (optional: earlier corrected deseq_v3 dir for compare_baselines.py)
#           MIRNA_MAP (optional: mirna -> old_id table for per-miRNA baseline comparison)
#           ENV_R (default r), ENV_PY (default annot)
set -euo pipefail
GRAC_REPO=${GRAC_REPO:-$HOME/gracilis_transplant_analysis}
THREADS=${THREADS:-12}
MIN_TOTAL=${MIN_TOTAL:-10}
MEDIP_MIN_MEAN=${MEDIP_MIN_MEAN:-10}
MEDIP_MIN_LFC=${MEDIP_MIN_LFC:-1}
ENV_R=${ENV_R:-r}
ENV_PY=${ENV_PY:-annot}
STAGE=$GRAC_REPO/11_contrasts
RES=$STAGE/results
SHEET=$GRAC_REPO/00_setup/sample_sheet.tsv
mkdir -p "$RES/logs"
mm() { micromamba run -n "$@"; }
log() { echo "[$(date '+%F %T')] $*"; }

RNA=$GRAC_REPO/04_RNAseq_counts_isoforms/results/rna_counts.tsv
MIR=$GRAC_REPO/07_miRNA_counts/results/mirna_counts.tsv
MED=$GRAC_REPO/10_MeDIP_counts/results

pids=()
for pair in "rna:$RNA" "mirna:$MIR"; do
  a=${pair%%:*}; f=${pair#*:}
  if [ -s "$f" ]; then
    log "DESeq2 $a ($f)"
    mm "$ENV_R" Rscript "$STAGE/deseq_contrasts.R" --counts "$f" --assay "$a" --sheet "$SHEET" \
       --outdir "$RES" --min-total "$MIN_TOTAL" --threads "$(( THREADS / 2 > 0 ? THREADS / 2 : 1 ))" \
       > "$RES/logs/deseq_$a.log" 2>&1 &
    pids+=($!)
  else
    log "skip $a: $f missing"; rm -f "$RES/summary_$a.tsv"
  fi
done

els=$(for e in promoter exon intron genebody; do [ -s "$MED/medip_counts_$e.tsv" ] && echo "$e"; done | paste -sd, || true)
if [ -n "$els" ]; then
  log "MeDIP fold changes ($els)"
  mm "$ENV_PY" python3 "$STAGE/medip_fold_change.py" --sheet "$SHEET" --counts-dir "$MED" --outdir "$RES" \
     --elements "$els" --min-mean "$MEDIP_MIN_MEAN" --min-lfc "$MEDIP_MIN_LFC" > "$RES/logs/medip_fc.log" 2>&1
else
  log "skip MeDIP: no $MED/medip_counts_*.tsv"; rm -f "$RES/summary_medip.tsv"
fi

fail=0
for p in "${pids[@]}"; do wait "$p" || fail=1; done
[ "$fail" = 0 ] || { echo "a DESeq2 run failed; see $RES/logs/" >&2; exit 1; }

# merge per-assay summaries into summary_counts.tsv
mm "$ENV_PY" python3 - "$RES" <<'PY'
import sys, os, glob, pandas as pd
res = sys.argv[1]
fs = [os.path.join(res, f"summary_{a}.tsv") for a in ("rna", "mirna", "medip")]
d = pd.concat([pd.read_csv(f, sep="\t") for f in fs if os.path.exists(f)], ignore_index=True)
d.to_csv(os.path.join(res, "summary_counts.tsv"), sep="\t", index=False, na_rep="NA")
print(d.drop(columns=["rows_after_prefilter"]).to_string(index=False))
PY

if [ -n "${BASELINE_DIR:-}" ] && [ -d "$BASELINE_DIR" ]; then
  mm "$ENV_PY" python3 "$STAGE/compare_baselines.py" --new "$RES" --baseline "$BASELINE_DIR" \
     ${MIRNA_MAP:+--mirna-map "$MIRNA_MAP"} --out "$RES/baseline_comparison.tsv"
fi
log "done"
