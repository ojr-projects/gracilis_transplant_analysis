#!/usr/bin/env bash
# Stage 11: DESeq2 contrasts (RNA, miRNA) and fold-change-only MeDIP contrasts.
#
# Inputs : 04_RNAseq_counts_isoforms/results/rna_counts.tsv (+ annotation_tag.txt)
#          07_miRNA_counts/results/mirna_counts.tsv
#          10_MeDIP_counts/results/medip_counts_{promoter,exon,intron,genebody}.tsv (+ annotation_tag.txt)
#          10_MeDIP_counts/results/dupkept/medip_counts_{element}.tsv (optional: duplicates-kept variant)
#          10_MeDIP_counts/results/{,dupkept/}input_region_flags.tsv (optional: input artefact-region flags)
# Outputs: 11_contrasts/results/ (see README); MeDIP duplicates-kept variant in results/dupkept/;
#          MeDIP input-filtered sensitivity set in results/{,dupkept/}input_filtered/ and
#          results/medip_input_filter_comparison.tsv (skipped with a note if the flag table is absent
#          or carries another annotation tag).
#          Any assay whose input is missing is skipped with a note.
#
# Every run starts from an empty results/ (nothing is reused), so tables from an earlier run, another
# annotation or a now-missing assay cannot survive; this includes the retired thesis-labelled MeDIP
# tables (medip_fc_*_thesis.tsv, all variants and input_filtered sets), which are no longer written:
# MeDIP libraries carry the NCBI labels (sheet `group`) only (label item closed 2026-12-21). results/annotation_tag.txt (the stage 04/10
# annotation tag the RNA and MeDIP tables were built on) is written last, only after every step
# succeeded; results/input_tags.tsv records the tag of each input.
#
# Env vars: GRAC_REPO THREADS (default 12) MIN_TOTAL (default 10) MEDIP_MIN_MEAN (10) MEDIP_MIN_LFC (1)
#           BASELINE_DIR (optional: earlier corrected deseq_v3 dir for compare_baselines.py)
#           MIRNA_MAP (optional: mirna -> old_id table for per-miRNA baseline comparison)
#           ENV_R (default r), ENV_PY (default annot)
#           ALLOW_MIXED_TAGS=1 to run although stages 04 and 10 were built on different annotations
set -euo pipefail
source "$(dirname "$0")/../00_setup/lib.sh"   # GRAC_REPO SHEET mrun log
THREADS=${THREADS:-12}
MIN_TOTAL=${MIN_TOTAL:-10}
MEDIP_MIN_MEAN=${MEDIP_MIN_MEAN:-10}
MEDIP_MIN_LFC=${MEDIP_MIN_LFC:-1}
ENV_R=${ENV_R:-r}
ENV_PY=${ENV_PY:-annot}
STAGE=$GRAC_REPO/11_contrasts
RES=$STAGE/results
mm() { mrun "$@"; }

RNA=$GRAC_REPO/04_RNAseq_counts_isoforms/results/rna_counts.tsv
MIR=$GRAC_REPO/07_miRNA_counts/results/mirna_counts.tsv
MED=$GRAC_REPO/10_MeDIP_counts/results
ELEMENTS="promoter exon intron genebody"

# ------------------------------------------------------------ annotation tags of the inputs
tag_of() { cat "$1" 2>/dev/null || true; }
RNA_TAG=""; MED_TAG=""
if [ -s "$RNA" ]; then
  RNA_TAG=$(tag_of "$GRAC_REPO/04_RNAseq_counts_isoforms/results/annotation_tag.txt")
  [ -n "$RNA_TAG" ] || die "rna_counts.tsv present but stage 04 annotation_tag.txt missing: stage 04 incomplete"
fi
have_med=0; for e in $ELEMENTS; do [ -s "$MED/medip_counts_$e.tsv" ] && have_med=1; done
if [ "$have_med" = 1 ]; then
  MED_TAG=$(tag_of "$MED/annotation_tag.txt")
  [ -n "$MED_TAG" ] || die "MeDIP count tables present but stage 10 annotation_tag.txt missing: stage 10 incomplete"
fi
# the duplicates-kept MeDIP tables must carry the same tag as the primary ones
have_dk=0; for e in $ELEMENTS; do [ -s "$MED/dupkept/medip_counts_$e.tsv" ] && have_dk=1; done
if [ "$have_dk" = 1 ]; then
  DK_TAG=$(tag_of "$MED/dupkept/annotation_tag.txt")
  [ -n "$DK_TAG" ] || die "MeDIP dupkept tables present but $MED/dupkept/annotation_tag.txt missing: stage 10 incomplete"
  [ -z "$MED_TAG" ] || [ "$DK_TAG" = "$MED_TAG" ] \
    || die "stage 10 dupkept tables are on annotation '$DK_TAG' but the primary ones on '$MED_TAG': re-run stage 10"
  MED_TAG=${MED_TAG:-$DK_TAG}
fi
if [ -n "$RNA_TAG" ] && [ -n "$MED_TAG" ] && [ "$RNA_TAG" != "$MED_TAG" ] && [ "${ALLOW_MIXED_TAGS:-0}" != 1 ]; then
  die "stage 04 is on annotation '$RNA_TAG' but stage 10 on '$MED_TAG' (set ALLOW_MIXED_TAGS=1 to override)"
fi
TAG=${RNA_TAG:-${MED_TAG:-none}}
[ -z "$RNA_TAG" ] || [ -z "$MED_TAG" ] || [ "$RNA_TAG" = "$MED_TAG" ] || TAG="mixed:rna=$RNA_TAG,medip=$MED_TAG"
log "annotation tag: rna=${RNA_TAG:-NA} medip=${MED_TAG:-NA}"

# ------------------------------------------------------------ fresh results/
rm -rf "$RES"
mkdir -p "$RES/logs"
printf 'input\ttag\nrna\t%s\nmedip\t%s\nmirna\tNA (annotation-independent)\n' "${RNA_TAG:-NA}" "${MED_TAG:-NA}" > "$RES/input_tags.tsv"

# background DESeq2 jobs are killed if anything below fails
trap 'jobs -p | xargs -r kill 2>/dev/null || true' EXIT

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
    log "skip $a: $f missing"
  fi
done

# MeDIP: primary (duplicates excluded) -> results/, duplicates-kept variant -> results/dupkept/
# Each variant also writes an input-filtered set (features flagged in stage 10's
# input_region_flags.tsv of the same variant dropped) to <outdir>/input_filtered/, if that table
# exists and carries the MeDIP annotation tag; otherwise medip_fold_change.py skips it with a note.
medip_variant() {  # <variant> <counts dir> <outdir>
  local v=$1 d=$2 o=$3 els
  els=$(for e in $ELEMENTS; do [ -s "$d/medip_counts_$e.tsv" ] && echo "$e"; done | paste -sd, || true)
  if [ -z "$els" ]; then log "skip MeDIP $v: no $d/medip_counts_*.tsv"; return 0; fi
  log "MeDIP fold changes, $v ($els)"
  mkdir -p "$o"
  mm "$ENV_PY" python3 "$STAGE/medip_fold_change.py" --sheet "$SHEET" --counts-dir "$d" --outdir "$o" \
     --elements "$els" --min-mean "$MEDIP_MIN_MEAN" --min-lfc "$MEDIP_MIN_LFC" --variant "$v" \
     --flags "$d/input_region_flags.tsv" --expect-tag "$MED_TAG" --filtered-outdir "$o/input_filtered" \
     > "$RES/logs/medip_fc_$v.log" 2>&1 || die "medip_fold_change.py ($v) failed; see $RES/logs/medip_fc_$v.log"
  grep '^NOTE' "$RES/logs/medip_fc_$v.log" >&2 || true
}
medip_variant primary "$MED" "$RES"
medip_variant dupkept "$MED/dupkept" "$RES/dupkept"

fail=0
for p in "${pids[@]}"; do wait "$p" || fail=1; done
[ "$fail" = 0 ] || die "a DESeq2 run failed; see $RES/logs/"

# ------------------------------------------------------------ merge summaries (strict TSV, fixed columns)
mm "$ENV_PY" python3 - "$RES" <<'PY'
import sys, os, pandas as pd
res = sys.argv[1]
fs = [os.path.join(res, f"summary_{a}.tsv") for a in ("rna", "mirna", "medip")] + [os.path.join(res, "dupkept", "summary_medip.tsv")]
fs = [f for f in fs if os.path.exists(f)]
if not fs:
    sys.exit("no assay produced a summary: all inputs missing?")
d = pd.concat([pd.read_csv(f, sep="\t") for f in fs], ignore_index=True)
cols = ["assay", "contrast", "fit", "element", "labelling", "variant", "rows_after_prefilter", "tested", "p05",
        "hit_rule", "hits", "hits_up", "hits_down", "discordant", "pair_spearman"]
for c in cols:
    if c not in d:
        d[c] = pd.NA
d = d[cols]
for c in ["rows_after_prefilter", "tested", "p05", "hits", "hits_up", "hits_down", "discordant"]:
    d[c] = d[c].astype("Int64")  # integers stay integers next to NA
for c in d.columns:
    if d[c].dtype == object:
        assert not d[c].dropna().astype(str).str.contains(r"\s").any(), f"whitespace in column {c}"
d.to_csv(os.path.join(res, "summary_counts.tsv.tmp"), sep="\t", index=False, na_rep="NA")
os.replace(os.path.join(res, "summary_counts.tsv.tmp"), os.path.join(res, "summary_counts.tsv"))
# one pair-correlation table with both MeDIP variants
pc = [os.path.join(res, p, "medip_pair_correlation.tsv") for p in ("", "dupkept")]
pc = [pd.read_csv(f, sep="\t") for f in pc if os.path.exists(f)]
if pc:
    pd.concat(pc, ignore_index=True).to_csv(os.path.join(res, "medip_pair_correlation.tsv.tmp"), sep="\t", index=False, na_rep="NA")
    os.replace(os.path.join(res, "medip_pair_correlation.tsv.tmp"), os.path.join(res, "medip_pair_correlation.tsv"))
# one input-filter comparison table with both MeDIP variants (side by side: unfiltered vs filtered)
fc = [os.path.join(res, p, "medip_input_filter_comparison.tsv") for p in ("", "dupkept")]
fc = [pd.read_csv(f, sep="\t") for f in fc if os.path.exists(f)]
if fc:
    pd.concat(fc, ignore_index=True).to_csv(os.path.join(res, "medip_input_filter_comparison.tsv.tmp"), sep="\t", index=False, na_rep="NA")
    os.replace(os.path.join(res, "medip_input_filter_comparison.tsv.tmp"), os.path.join(res, "medip_input_filter_comparison.tsv"))
print(d.drop(columns=["rows_after_prefilter"]).to_string(index=False))
PY

if [ -n "${BASELINE_DIR:-}" ] && [ -d "$BASELINE_DIR" ]; then
  mm "$ENV_PY" python3 "$STAGE/compare_baselines.py" --new "$RES" --baseline "$BASELINE_DIR" \
     ${MIRNA_MAP:+--mirna-map "$MIRNA_MAP"} --out "$RES/baseline_comparison.tsv"
fi
echo "$TAG" > "$RES/annotation_tag.txt"
log "done (annotation tag $TAG)"
