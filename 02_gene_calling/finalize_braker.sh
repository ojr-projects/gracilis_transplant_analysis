#!/usr/bin/env bash
# Stage 02c: BRAKER3 models + StringTie UTRs/isoforms -> final annotation, checks, summary.
#
#   bash 02_gene_calling/finalize_braker.sh [old_models.gtf]
#
#   1. attach_utrs.py       braker.gtf + stringtie/merged.gtf -> $GRAC_WORK/02/final_models.gtf
#   2. finalize_annotation  --prefix AgraG -> $GRAC_WORK/02/annotation/final, current -> final
#      RESCUE=1 (default): the BRAKER-based set is built as annotation/final_braker_only; then
#      rescue_provisional.py select adds the provisional (AgraP) genes it misses (rule in that
#      script) -> final_models_rescued.gtf; finalize_annotation numbers them after the BRAKER-based
#      genes -> annotation/final; rescue_provisional.py verify dies unless every BRAKER-based id,
#      model and protein is unchanged, and writes results/rescued_genes.tsv.
#      RESCUE=0 reproduces the BRAKER-only final annotation.
#   3. BUSCO metazoa on final proteins (and on final_braker_only with RESCUE=1)
#   4. optional: compare with old models (e.g. the 2018 MAKER GTF, same GenBank genome)
#   5. results/annotation_summary.tsv (provisional vs final), results/*_stats.tsv
#
# Needs: provisional.sh (stringtie/merged.gtf; annotation/provisional for RESCUE=1) and braker3.sh.
# FORCE=1 rebuilds final_models.gtf and the final annotation directory even if they exist;
# BUSCO re-runs whenever proteins.faa changed (busco_proteins.sh checks an input stamp).
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$HERE/../00_setup/lib.sh"

OLD_GTF=${1:-${OLD_GTF:-}}
THREADS=${THREADS:-48}
W="$GRAC_WORK/02"
ANN="$W/annotation"
RES="$HERE/results"
GENOME_FA="$GRAC_DATA/genome/genome.fa"
BRAKER_GTF="$W/braker/braker.gtf"
ST_GTF="$W/stringtie/merged.gtf"
RESCUE=${RESCUE:-1}
PROV_GTF="$ANN/provisional/genes.gtf"
BO="$ANN/final_braker_only"
mkdir -p "$RES"
[ -s "$BRAKER_GTF" ] || die "missing $BRAKER_GTF (run braker3.sh)"
[ -s "$ST_GTF" ] || die "missing $ST_GTF (run provisional.sh)"

wait_env annot
use_env annot

F=""; [ "${FORCE:-0}" = 1 ] && F=--force
if [ ! -s "$W/final_models.gtf" ] || [ "${FORCE:-0}" = 1 ]; then
  log "attach_utrs"
  python3 "$HERE/attach_utrs.py" --braker "$BRAKER_GTF" --stringtie "$ST_GTF" --genome "$GENOME_FA" \
    --out "$W/final_models.gtf" --stats "$RES/attach_utrs_stats.tsv" --max-utr3 5000 --max-utr5 5000
  F=--force   # new models: never keep an annotation directory built from older ones
fi

if [ "$RESCUE" = 1 ]; then
  [ -s "$PROV_GTF" ] || die "missing $PROV_GTF (run provisional.sh, or RESCUE=0)"
  # BRAKER-only set: an existing BRAKER-only 'final' is moved here, never deleted
  if [ ! -d "$BO" ] && [ -d "$ANN/final" ] && [ ! -e "$ANN/final/rescue_stats.tsv" ] && [ -z "$F" ]; then
    log "moving the BRAKER-only annotation $ANN/final -> $BO"
    mv "$ANN/final" "$BO"
  fi
  python3 "$HERE/finalize_annotation.py" --gtf "$W/final_models.gtf" --genome "$GENOME_FA" \
    --outdir "$BO" --prefix AgraG --source BRAKER3_StringTie $F
  RG="$W/final_models_rescued.gtf"
  if [ ! -s "$RG" ] || [ -n "$F" ] || [ "$W/final_models.gtf" -nt "$RG" ] || [ "$PROV_GTF" -nt "$RG" ] \
     || [ ! -e "$ANN/final/rescue_stats.tsv" ]; then
    log "rescue_provisional select"
    python3 "$HERE/rescue_provisional.py" select --final-models "$W/final_models.gtf" \
      --provisional "$PROV_GTF" --out "$RG" --stats "$RES/rescue_stats.tsv"
    F=--force
  fi
  python3 "$HERE/finalize_annotation.py" --gtf "$RG" --genome "$GENOME_FA" \
    --outdir "$ANN/final" --prefix AgraG --source BRAKER3_StringTie \
    --source2 StringTie_TransDecoder_rescue --link-current $F
  NRESC=$(awk -F'\t' '$1=="rescued_genes"{print $2}' "$RES/rescue_stats.tsv")
  # rescue_stats.tsv is rewritten from its select part so the verify rows are never duplicated
  grep -v '^check_\|^braker_genes_utr3\|^final_genes\|^final_transcripts' "$RES/rescue_stats.tsv" \
    > "$RES/rescue_stats.tsv.tmp" && mv "$RES/rescue_stats.tsv.tmp" "$RES/rescue_stats.tsv"
  log "rescue_provisional verify (id stability against $BO)"
  python3 "$HERE/rescue_provisional.py" verify --before "$BO" --after "$ANN/final" \
    --expect-rescued "$NRESC" --table "$RES/rescued_genes.tsv" --stats "$RES/rescue_stats.tsv"
  cp "$RES/rescue_stats.tsv" "$ANN/final/rescue_stats.tsv"   # marks 'final' as the rescued set
  cp "$BO/stats.tsv" "$RES/final_braker_only_stats.tsv"
  THREADS=$THREADS bash "$HERE/busco_proteins.sh" "$BO/proteins.faa" final_braker_only
else
  [ -e "$ANN/final/rescue_stats.tsv" ] && F=--force   # never keep a rescued 'final' with RESCUE=0
  python3 "$HERE/finalize_annotation.py" --gtf "$W/final_models.gtf" --genome "$GENOME_FA" \
    --outdir "$ANN/final" --prefix AgraG --source BRAKER3_StringTie --link-current $F
  rm -f "$RES/rescue_stats.tsv" "$RES/rescued_genes.tsv" "$RES/final_braker_only_stats.tsv" \
        "$RES/busco_final_braker_only.tsv" "$RES/busco_final_braker_only_short_summary.txt"
fi
cp "$ANN/final/stats.tsv" "$RES/final_stats.tsv"
cp "$W/braker_version.txt" "$RES/braker_version.txt" 2>/dev/null || true

THREADS=$THREADS bash "$HERE/busco_proteins.sh" "$ANN/final/proteins.faa" final

if [ -n "$OLD_GTF" ]; then
  log "comparing with old models: $OLD_GTF"
  python3 "$HERE/compare_models.py" --old "$OLD_GTF" --new "$ANN/final/genes.gtf" \
    --out "$RES/compare_old_models.tsv"
fi

python3 - "$RES" <<'EOF'
import os, sys
res = sys.argv[1]
def kv(path):
    d = {}
    if os.path.exists(path):
        for line in list(open(path))[1:]:
            k, v = line.rstrip("\n").split("\t")[:2]
            d[k] = v
    return d
def busco(name):
    p = os.path.join(res, "busco_%s.tsv" % name)
    if not os.path.exists(p):
        return ""
    rows = [l.rstrip("\n").split("\t") for l in open(p)]
    return "%s (%s)" % (rows[1][3], rows[1][1])
cols = []
for name in ("provisional", "final_braker_only", "final"):
    s = kv(os.path.join(res, "%s_stats.tsv" % name))
    if not s:
        continue
    g = int(s.get("genes", 0)) or 1
    num = lambda k: int(s.get(k, 0))
    cols.append((name, [
        ("genes", num("genes")),
        ("transcripts", num("transcripts")),
        ("coding_transcripts", num("transcripts_coding")),
        ("noncoding_isoforms", num("transcripts_noncoding")),
        ("genes_with_more_than_one_transcript", num("genes_multi_isoform")),
        ("mean_rep_cds_len", round(num("rep_cds_len_sum") / g)),
        ("frac_utr3_evidence", round(num("utr3_evidence") / g, 4)),
        ("frac_utr3_inferred", round(num("utr3_inferred") / g, 4)),
        ("frac_utr3_none", round(num("utr3_none") / g, 4)),
        ("frac_utr5_evidence", round(num("utr5_evidence") / g, 4)),
        ("rep_proteins_internal_stop", num("rep_protein_internal_stop")),
        ("rep_cds_without_stop", num("rep_cds_no_stop")),
        ("busco", busco(name)),
        ("genes_rescued_from_provisional", num("genes_id_block2")),
    ]))
out = os.path.join(res, "annotation_summary.tsv")
with open(out + ".tmp", "w") as fh:
    fh.write("metric\t" + "\t".join(n for n, _ in cols) + "\n")
    for i, (k, _) in enumerate(cols[0][1]):
        fh.write(k + "\t" + "\t".join(str(c[1][i][1]) for c in cols) + "\n")
os.replace(out + ".tmp", out)
print(open(os.path.join(res, "annotation_summary.tsv")).read())
EOF
log "02 final done: $ANN/final (current -> $(readlink "$ANN/current"))"
log "downstream stages 04, 06, 09, 10, 11 should now be re-run against the final annotation"
