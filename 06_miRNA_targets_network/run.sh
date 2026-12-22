#!/usr/bin/env bash
# Stage 06: canonical seed sites on 3'UTRs -> miRanda support -> network -> control-seed null.
# Inputs : 05_miRNA_prediction/results/{mirnas.fa,mirna_info.tsv}, $ANNOT/utr3.fa,
#          07_miRNA_counts/results/mirna_counts.tsv (must cover exactly the miRNAs of mirnas.fa)
#          optional $UTR5_FA, $CDS_FA (default $ANNOT/utr5.fa, $ANNOT/cds.fa if present)
# Outputs: 06_miRNA_targets_network/results/{inputs.tsv,sites.tsv.gz,network_edges.tsv.gz,
#          network_summary.tsv,network_summary_by_rule.tsv,network_edges_primary.tsv.gz,
#          network_summary_primary.tsv,network_edges_working.tsv.gz,network_summary_working.tsv,
#          mirna_classes.tsv,null_shuffled_seed_counts.tsv,null_shuffled_seed_by_rule.tsv,
#          null_shuffled_seed_by_rule_working.tsv,null_shuffled_seed_controls.tsv.gz,
#          control_networks.tsv.gz (working-set null networks as one long edge table; gitignored,
#          too big to commit), control_network_edge_counts.tsv,
#          network_enrichment_by_class.{tsv,png,pdf},
#          sites_other_regions.tsv.gz,network_edges_other_regions.tsv,run.log}
# Bulk   : $GRAC_WORK/06/<KEY>/ (raw scan, miRanda hits, null), where KEY = annotation tag
#          (basename of readlink -f $ANNOT) + md5 prefixes of mirnas.fa, utr3.fa and (if used)
#          utr5.fa/cds.fa. The pipeline runs first on the provisional annotation, then on the
#          final one, and the miRNA set may be regenerated: every skip guard lives inside the
#          keyed dir, so an intermediate is only reused for byte-identical inputs.
#          results/inputs.tsv records the tag, paths and full checksums of this run.
# Env    : INCLUDE_6MER (0), THREADS (48), MIRANDA_SC (140), MIRANDA_EN (-15), MIRANDA_EXTRA (""),
#          NULL_N (100), NULL_METHOD (seedperm | dinuc), SKIP_MIRANDA (0), REGISTER_TOL (1),
#          PRIMARY_RULE (8mer), MIN_CPM (0: working network = mature arms with mean CPM >= MIN_CPM,
#          0 = all mature arms), CLASS_CPM (10: expression split of the class table and figure only)
set -euo pipefail
source "$(dirname "$0")/../00_setup/lib.sh"
THREADS=${THREADS:-48}
NULL_N=${NULL_N:-100}
NULL_METHOD=${NULL_METHOD:-seedperm}
MIN_CPM=${MIN_CPM:-0}
CLASS_CPM=${CLASS_CPM:-10}
INCLUDE_6MER=${INCLUDE_6MER:-0}
export THREADS

HERE=$GRAC_REPO/06_miRNA_targets_network
RES=$HERE/results
MIR=$GRAC_REPO/05_miRNA_prediction/results/mirnas.fa
MIR_INFO=$GRAC_REPO/05_miRNA_prediction/results/mirna_info.tsv
MIR_COUNTS=$GRAC_REPO/07_miRNA_counts/results/mirna_counts.tsv
UTR3=$ANNOT/utr3.fa
UTR5_FA=${UTR5_FA:-$ANNOT/utr5.fa}
CDS_FA=${CDS_FA:-$ANNOT/cds.fa}
for f in "$MIR" "$UTR3" "$MIR_INFO"; do [[ -s $f ]] || die "missing input $f"; done
[[ -s $MIR_COUNTS ]] || die "missing stage 07 counts $MIR_COUNTS (run 07_miRNA_counts on the current miRNA set first)"
wait_env mirna
PY=(mrun mirna python3)

# ---- input key: annotation tag + checksums
TAG=$(basename "$(readlink -f "$ANNOT")")
md5() { md5sum "$1" | cut -d' ' -f1; }
MIR_MD5=$(md5 "$MIR"); UTR3_MD5=$(md5 "$UTR3")
OTHER=(); OTHER_MD5=""
[[ -s $UTR5_FA ]] && { OTHER+=(--utr5 "$UTR5_FA"); OTHER_MD5+="utr5:$(md5 "$UTR5_FA");"; }
[[ -s $CDS_FA ]] && { OTHER+=(--cds "$CDS_FA"); OTHER_MD5+="cds:$(md5 "$CDS_FA");"; }
KEY="${TAG}__mir${MIR_MD5:0:10}_utr${UTR3_MD5:0:10}"
[[ -n $OTHER_MD5 ]] && KEY+="_oth$(echo -n "$OTHER_MD5" | md5sum | cut -c1-10)"
W=$GRAC_WORK/06/$KEY
mkdir -p "$RES" "$W"
# never leave outputs of an earlier run (other annotation / miRNA set) in results/
rm -f "$RES"/{inputs.tsv,sites.tsv.gz,network_edges.tsv,network_edges.tsv.gz,network_summary.tsv} \
      "$RES"/{network_summary_by_rule.tsv,null_shuffled_seed_counts.tsv,null_shuffled_seed_by_rule.tsv} \
      "$RES"/{null_shuffled_seed_controls.tsv.gz,sites_other_regions.tsv.gz,network_edges_other_regions.tsv,run.log} \
      "$RES"/{network_edges_primary.tsv.gz,network_summary_primary.tsv} \
      "$RES"/{network_edges_working.tsv.gz,network_summary_working.tsv,null_shuffled_seed_by_rule_working.tsv} \
      "$RES"/{mirna_classes.tsv,network_enrichment_by_class.tsv,network_enrichment_by_class.png,network_enrichment_by_class.pdf}
rm -rf "$RES"/{control_networks,control_networks.tsv.gz,control_network_edge_counts.tsv}
LOGF=$W/run.$(date +%Y%m%d_%H%M%S).log
echo "[06] annotation: $(readlink -f "$ANNOT") (tag $TAG); work dir $W" | tee "$LOGF"

# 0. miRNA classes and the working-network set (fails unless 05 info and 07 counts cover
#    exactly the miRNAs of mirnas.fa)
"${PY[@]}" "$HERE/mirna_classes.py" --mirnas "$MIR" --info "$MIR_INFO" --counts "$MIR_COUNTS" \
    --min-cpm "$MIN_CPM" --class-cpm "$CLASS_CPM" --out "$RES/mirna_classes.tsv" --out-ids "$W/working_mirnas.txt" 2>&1 | tee -a "$LOGF"
[[ -s $RES/mirna_classes.tsv && -s $W/working_mirnas.txt ]] || die "mirna_classes.py failed (see above)"
WORK_MD5=$(md5 "$W/working_mirnas.txt")

# 1. Exact seed scan (seconds). 6mers only with INCLUDE_6MER=1 (kept in sites, never edges).
SITES=$W/sites_raw.6mer$INCLUDE_6MER.tsv.gz
SITES_OTHER=$W/sites_other_regions.6mer$INCLUDE_6MER.tsv.gz
(( ${#OTHER[@]} )) && OTHER+=(--out-other "$SITES_OTHER")
[[ $INCLUDE_6MER == 1 ]] && OTHER+=(--include-6mer)
if [[ ! -s $SITES ]] || { (( ${#OTHER[@]} )) && [[ -n $OTHER_MD5 && ! -s $SITES_OTHER ]]; }; then
  "${PY[@]}" "$HERE/scan_seed_sites.py" --mirnas "$MIR" --utr3 "$UTR3" \
      --out "$SITES" "${OTHER[@]}" 2>&1 | tee -a "$LOGF"
else
  echo "[06] reusing $SITES" | tee -a "$LOGF"
fi

# 2. Control-seed null, in the background while miRanda runs (single core, a few min); keyed on
#    method, N and the working set. Also writes the working-set null networks (8mer rule) as
#    one long edge table (control_networks.tsv.gz), failing unless each network's edge count
#    equals the null's.
NULLD=$W/null_${NULL_METHOD}_n${NULL_N}_w${WORK_MD5:0:10}
NULL_PID=""
if [[ ! -s $NULLD/by_rule.tsv || ! -s $NULLD/control_networks.tsv.gz || ! -s $NULLD/control_network_edge_counts.tsv ]]; then
  mkdir -p "$NULLD"
  rm -rf "$NULLD"/{control_networks,control_networks.tsv.gz,control_network_edge_counts.tsv}
  "${PY[@]}" "$HERE/null_shuffled_seeds.py" --mirnas "$MIR" --utr3 "$UTR3" --n "$NULL_N" \
      --null-method "$NULL_METHOD" --out "$NULLD/counts.tsv" --out-controls "$NULLD/controls.tsv.gz" \
      --subset "$W/working_mirnas.txt" --out-rules-subset "$NULLD/by_rule_working.tsv" \
      --out-control-networks "$NULLD/control_networks.tsv.gz" \
      --out-control-network-counts "$NULLD/control_network_edge_counts.tsv" \
      --out-rules "$NULLD/by_rule.tsv.tmp" > "$W/null.log" 2>&1 \
    && mv "$NULLD/by_rule.tsv.tmp" "$NULLD/by_rule.tsv" &
  NULL_PID=$!
  trap '[[ -n $NULL_PID ]] && kill "$NULL_PID" 2>/dev/null || true' EXIT
else
  echo "[06] reusing null $NULLD" | tee -a "$LOGF"
fi

# 3. miRanda support (parallel over miRNA chunks); file keyed on its parameters
MIRANDA_ARGS=()
MIRANDA_VERSION=NA
if [[ ${SKIP_MIRANDA:-0} != 1 ]]; then
  MPAR="sc${MIRANDA_SC:-140}_en${MIRANDA_EN:--15}"
  [[ -n ${MIRANDA_EXTRA:-} ]] && MPAR+="_x$(echo -n "$MIRANDA_EXTRA" | md5sum | cut -c1-8)"
  HITS=$W/miranda_hits.$MPAR.tsv.gz
  bash "$HERE/run_miranda.sh" "$MIR" "$UTR3" "$HITS" 2>&1 | tee -a "$LOGF"
  MIRANDA_ARGS=(--miranda "$HITS")
  MIRANDA_VERSION=$("$MICROMAMBA" list -n mirna 2>/dev/null | awk '$1 == "miranda" {print $2}' || true)
  MIRANDA_VERSION=${MIRANDA_VERSION:-NA}
fi

# wait for the null before building (the network summary by rule joins it)
if [[ -n $NULL_PID ]]; then
  if ! wait "$NULL_PID"; then NULL_PID=""; cat "$W/null.log" >&2; die "null_shuffled_seeds.py failed"; fi
  NULL_PID=""
  tee -a "$LOGF" < "$W/null.log"
fi

# 4. Network
OTHER_NET=()
[[ -n $OTHER_MD5 && -s $SITES_OTHER ]] && \
  OTHER_NET=(--sites-other "$SITES_OTHER" --out-other-edges "$RES/network_edges_other_regions.tsv")
"${PY[@]}" "$HERE/build_network.py" --sites "$SITES" "${MIRANDA_ARGS[@]}" \
    --mirnas "$MIR" --utr3 "$UTR3" --register-tol "${REGISTER_TOL:-1}" --null-rules "$NULLD/by_rule.tsv" \
    --out-edges "$RES/network_edges.tsv.gz" --out-sites "$RES/sites.tsv.gz" \
    --out-summary "$RES/network_summary.tsv" --out-rules "$RES/network_summary_by_rule.tsv" \
    --primary-rule "${PRIMARY_RULE:-8mer}" --out-primary-edges "$RES/network_edges_primary.tsv.gz" \
    --out-primary-summary "$RES/network_summary_primary.tsv" \
    --working-mirnas "$W/working_mirnas.txt" --null-rules-working "$NULLD/by_rule_working.tsv" \
    --working-description "mature arm, mean CPM >= $MIN_CPM" \
    --out-working-edges "$RES/network_edges_working.tsv.gz" --out-working-summary "$RES/network_summary_working.tsv" \
    "${OTHER_NET[@]}" 2>&1 | tee -a "$LOGF"

cp "$NULLD/counts.tsv" "$RES/null_shuffled_seed_counts.tsv"
cp "$NULLD/by_rule.tsv" "$RES/null_shuffled_seed_by_rule.tsv"
cp "$NULLD/controls.tsv.gz" "$RES/null_shuffled_seed_controls.tsv.gz"
cp "$NULLD/by_rule_working.tsv" "$RES/null_shuffled_seed_by_rule_working.tsv"
cp "$NULLD/control_networks.tsv.gz" "$RES/control_networks.tsv.gz"
cp "$NULLD/control_network_edge_counts.tsv" "$RES/control_network_edge_counts.tsv"

# 4b. Hard check of the control networks, independent of the Python one, from the files: rows
#     sorted by network, mirna, gene_id; per network, the rows equal control_network_edge_counts
#     and the null's count, and the miRNAs are exactly the working set; the mean over networks
#     equals null_edges_mean of the working summary.
CN=$RES/control_networks.tsv.gz
CNC=$RES/control_network_edge_counts.tsv
CN_STATS=$W/control_networks.check.tsv
N_WORK=$(grep -c . "$W/working_mirnas.txt")
zcat "$CN" | LC_ALL=C awk -F'\t' 'NR == FNR {w[$1] = 1; next} FNR == 1 {next}
    { if (!($2 in w)) out++; k = $1 + 0; cur = $2 "\t" $3
      if (k < pk || (k == pk && cur <= prev)) uns++
      pk = k; prev = cur; n[k]++; if (!seen[k "\t" $2]++) m[k]++ }
    END { for (k in n) print k "\t" n[k] "\t" m[k]; print "outside\t" out + 0 "\t" uns + 0 }' \
    "$W/working_mirnas.txt" - > "$CN_STATS"
read -r _ CN_OUT CN_UNS < <(grep '^outside' "$CN_STATS")
[[ $CN_OUT == 0 && $CN_UNS == 0 ]] || die "control networks: $CN_OUT rows outside the working set, $CN_UNS rows out of order"
[[ $(grep -vc '^outside' "$CN_STATS") == "$NULL_N" ]] || die "control networks: expected $NULL_N networks in $CN"
CN_SUM=0
while IFS=$'\t' read -r k e _ _ ne _; do
  [[ $k == network ]] && continue
  read -r _ rows nm < <(awk -F'\t' -v k="$k" '$1 == k' "$CN_STATS")
  [[ $rows == "$e" && $e == "$ne" ]] || die "control network $k: $rows rows, edge counts $e, null $ne"
  [[ $nm == "$N_WORK" ]] || die "control network $k: $nm miRNAs, working set has $N_WORK"
  CN_SUM=$((CN_SUM + e))
done < "$CNC"
WANT_MEAN=$(awk -F'\t' '$1 == "null" && $2 == "null_edges_mean" {print $3}' "$RES/network_summary_working.tsv")
awk -v s="$CN_SUM" -v n="$NULL_N" -v w="$WANT_MEAN" 'BEGIN {d = s / n - w; exit !(d < 0.006 && d > -0.006)}' \
  || die "control networks: mean edges $CN_SUM/$NULL_N != null_edges_mean $WANT_MEAN"
echo "[06] control networks: $NULL_N networks, $CN_SUM edges in all, mean $(awk -v s="$CN_SUM" -v n="$NULL_N" 'BEGIN {printf "%.2f", s / n}') = null_edges_mean $WANT_MEAN; every network has the $N_WORK working miRNAs" | tee -a "$LOGF"

# 5. Real/null excess by miRNA class (table + supplementary-figure candidate; matplotlib from 'annot')
wait_env annot
mrun annot python3 "$HERE/enrichment_by_class.py" --counts "$RES/null_shuffled_seed_counts.tsv" \
    --controls "$RES/null_shuffled_seed_controls.tsv.gz" --classes "$RES/mirna_classes.tsv" \
    --n "$NULL_N" --min-cpm "$MIN_CPM" --class-cpm "$CLASS_CPM" --out "$RES/network_enrichment_by_class.tsv" \
    --plot "$RES/network_enrichment_by_class" 2>&1 | tee -a "$LOGF"
[[ -s $RES/network_enrichment_by_class.png ]] || die "enrichment_by_class.py failed"
[[ -n $OTHER_MD5 && -s $SITES_OTHER ]] && cp "$SITES_OTHER" "$RES/sites_other_regions.tsv.gz"

{
  printf 'key\tvalue\n'
  printf 'annotation_path\t%s\n' "$(readlink -f "$ANNOT")"
  printf 'annotation_tag\t%s\n' "$TAG"
  printf 'mirnas_fa_md5\t%s\n' "$MIR_MD5"
  printf 'n_mirnas\t%s\n' "$(grep -c '^>' "$MIR")"
  printf 'utr3_fa_md5\t%s\n' "$UTR3_MD5"
  printf 'utr3_n\t%s\n' "$(grep -c '^>' "$UTR3")"
  printf 'other_regions_md5\t%s\n' "${OTHER_MD5:-none}"
  printf 'work_dir\t%s\n' "$W"
  printf 'include_6mer\t%s\n' "$INCLUDE_6MER"
  printf 'miranda\t%s\n' "$([[ ${SKIP_MIRANDA:-0} == 1 ]] && echo skipped || echo "v$MIRANDA_VERSION sc=${MIRANDA_SC:-140} en=${MIRANDA_EN:--15} extra='${MIRANDA_EXTRA:-}'")"
  printf 'miranda_register_tol\t%s\n' "${REGISTER_TOL:-1}"
  printf 'null_n\t%s\n' "$NULL_N"
  printf 'null_method\t%s\n' "$NULL_METHOD"
  printf 'mirna_info_md5\t%s\n' "$(md5 "$MIR_INFO")"
  printf 'mirna_counts_md5\t%s\n' "$(md5 "$MIR_COUNTS")"
  printf 'working_min_cpm\t%s\n' "$MIN_CPM"
  printf 'class_cpm\t%s\n' "$CLASS_CPM"
  printf 'working_n_mirnas\t%s\n' "$(grep -c . "$W/working_mirnas.txt")"
  printf 'working_mirnas_md5\t%s\n' "$WORK_MD5"
  printf 'primary_rule\t%s\n' "${PRIMARY_RULE:-8mer}"
  printf 'control_networks\t%s\n' "$NULL_N networks, $CN_SUM edges, control_networks.tsv.gz md5 $(md5 "$CN")"
} > "$RES/inputs.tsv"
cp "$LOGF" "$RES/run.log"
echo "[06] done ($KEY)"
