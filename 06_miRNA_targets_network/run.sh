#!/usr/bin/env bash
# Stage 06: canonical seed sites on 3'UTRs -> miRanda support -> network -> shuffled-seed null.
# Inputs : 05_miRNA_prediction/results/mirnas.fa, $ANNOT/utr3.fa
#          optional $UTR5_FA, $CDS_FA (default $ANNOT/utr5.fa, $ANNOT/cds.fa if present)
# Outputs: 06_miRNA_targets_network/results/{sites.tsv.gz,network_edges.tsv,network_summary.tsv,
#          null_shuffled_seed_counts.tsv,null_shuffled_seed_controls.tsv.gz,
#          sites_other_regions.tsv.gz,network_edges_other_regions.tsv}
# Bulk   : $GRAC_WORK/06/ (raw scan, miRanda hits)
# Env    : INCLUDE_6MER (0), THREADS (48), MIRANDA_SC (140), MIRANDA_EN (-15), NULL_N (100), SKIP_MIRANDA (0)
set -euo pipefail
GRAC_REPO=${GRAC_REPO:-$HOME/gracilis_transplant_analysis}
GRAC_WORK=${GRAC_WORK:-$HOME/work}
ANNOT=${ANNOT:-$GRAC_WORK/02/annotation/current}
THREADS=${THREADS:-48}
NULL_N=${NULL_N:-100}
export THREADS

HERE=$GRAC_REPO/06_miRNA_targets_network
RES=$HERE/results
W=$GRAC_WORK/06
MIR=$GRAC_REPO/05_miRNA_prediction/results/mirnas.fa
UTR3=$ANNOT/utr3.fa
UTR5_FA=${UTR5_FA:-$ANNOT/utr5.fa}
CDS_FA=${CDS_FA:-$ANNOT/cds.fa}
PY="micromamba run -n mirna python3"
mkdir -p "$RES" "$W"
for f in "$MIR" "$UTR3"; do [[ -s $f ]] || { echo "missing input $f" >&2; exit 1; }; done
echo "[06] annotation: $(readlink -f "$ANNOT")" | tee "$W/run.log"

# 1. Exact seed scan (seconds). 6mers only with INCLUDE_6MER=1 (kept in sites, never edges;
#    off by default to keep the committed sites table small).
OTHER=()
[[ -s $UTR5_FA ]] && OTHER+=(--utr5 "$UTR5_FA")
[[ -s $CDS_FA ]] && OTHER+=(--cds "$CDS_FA")
(( ${#OTHER[@]} )) && OTHER+=(--out-other "$RES/sites_other_regions.tsv.gz")
[[ ${INCLUDE_6MER:-0} == 1 ]] && OTHER+=(--include-6mer)
if [[ ! -s $W/sites_raw.tsv.gz ]]; then
  $PY "$HERE/scan_seed_sites.py" --mirnas "$MIR" --utr3 "$UTR3" \
      --out "$W/sites_raw.tsv.gz" "${OTHER[@]}" 2>&1 | tee -a "$W/run.log"
fi

# 2. Shuffled-seed null, in the background while miRanda runs (single core, minutes).
if [[ ! -s $RES/null_shuffled_seed_counts.tsv ]]; then
  $PY "$HERE/null_shuffled_seeds.py" --mirnas "$MIR" --utr3 "$UTR3" --n "$NULL_N" \
      --out "$RES/null_shuffled_seed_counts.tsv" \
      --out-controls "$RES/null_shuffled_seed_controls.tsv.gz" > "$W/null.log" 2>&1 &
  NULL_PID=$!
fi

# 3. miRanda support (parallel over miRNA chunks)
MIRANDA_ARGS=()
if [[ ${SKIP_MIRANDA:-0} != 1 ]]; then
  bash "$HERE/run_miranda.sh" "$MIR" "$UTR3" "$W/miranda_hits.tsv.gz" 2>&1 | tee -a "$W/run.log"
  MIRANDA_ARGS=(--miranda "$W/miranda_hits.tsv.gz")
fi

# 4. Network
OTHER_NET=()
[[ -s $RES/sites_other_regions.tsv.gz ]] && \
  OTHER_NET=(--sites-other "$RES/sites_other_regions.tsv.gz" --out-other-edges "$RES/network_edges_other_regions.tsv")
$PY "$HERE/build_network.py" --sites "$W/sites_raw.tsv.gz" "${MIRANDA_ARGS[@]}" \
    --mirnas "$MIR" --utr3 "$UTR3" \
    --out-edges "$RES/network_edges.tsv" --out-sites "$RES/sites.tsv.gz" \
    --out-summary "$RES/network_summary.tsv" "${OTHER_NET[@]}" 2>&1 | tee -a "$W/run.log"

if [[ -n ${NULL_PID:-} ]]; then wait "$NULL_PID"; cat "$W/null.log" | tee -a "$W/run.log"; fi
cp "$W/run.log" "$RES/run.log"
echo "[06] done"
