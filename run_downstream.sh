#!/usr/bin/env bash
# Run every stage that depends on the gene annotation, for the annotation that
# $GRAC_WORK/02/annotation/current points to (provisional or final).
#   bash run_downstream.sh            # counts, network, MeDIP counts, methylome models, contrasts, then isoforms
# Stages 04 (counts), 06 and 10 run side by side; 09 and 11 follow; salmon isoform
# quantification runs last because nothing else waits on it.
# Env: T04 T06 T09 T10 (threads per stage), SKIP_ISOFORMS=1 to leave salmon out.
set -uo pipefail
cd "$(dirname "$0")"
source 00_setup/lib.sh
export PATH="$HOME/bin:$PATH"
L="$GRAC_WORK/logs"; mkdir -p "$L"
TAG=$(basename "$(readlink -f "$ANNOT")")
log "downstream for annotation: $TAG"
run() { local name=$1; shift; log "start $name"; if "$@" > "$L/${name}_$TAG.log" 2>&1; then log "done  $name"; else log "FAILED $name (see $L/${name}_$TAG.log)"; return 1; fi; }

( run 04_counts env SKIP_SALMON=1 THREADS="${T04:-16}" bash 04_RNAseq_counts_isoforms/run.sh ) & p04=$!
( run 06_network env THREADS="${T06:-20}" bash 06_miRNA_targets_network/run.sh ) & p06=$!
( run 10_medip_counts env THREADS="${T10:-10}" bash 10_MeDIP_counts/run.sh ) & p10=$!
ok=1
wait $p04 || ok=0
wait $p10 || ok=0
if [ $ok = 1 ]; then
  ( run 09_methylome env THREADS="${T09:-16}" bash 09_methylome_models/run.sh ) & p09=$!
  run 11_contrasts bash 11_contrasts/run.sh || ok=0
  wait $p09 || ok=0
else
  log "skipping 09 and 11: stage 04 or 10 failed"
fi
wait $p06 || ok=0
if [ -z "${SKIP_ISOFORMS:-}" ] && [ $ok = 1 ]; then
  run 04_isoforms env THREADS="${T04:-16}" bash 04_RNAseq_counts_isoforms/run.sh || ok=0
fi
[ $ok = 1 ] && log "downstream complete for $TAG" || { log "downstream finished WITH FAILURES for $TAG"; exit 1; }
