#!/usr/bin/env bash
# Stage 02c: BRAKER3 models + StringTie UTRs/isoforms -> final annotation, checks, summary.
#
#   bash 02_gene_calling/finalize_braker.sh [old_models.gtf]
#
#   1. attach_utrs.py       braker.gtf + stringtie/merged.gtf -> $GRAC_WORK/02/final_models.gtf
#   2. finalize_annotation  --prefix AgraG -> $GRAC_WORK/02/annotation/final, current -> final
#   3. BUSCO metazoa on final proteins
#   4. optional: compare with old models (e.g. the 2018 MAKER GTF, same GenBank genome)
#   5. results/annotation_summary.tsv (provisional vs final), results/*_stats.tsv
#
# Needs: provisional.sh (for stringtie/merged.gtf) and braker3.sh finished.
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

python3 "$HERE/finalize_annotation.py" --gtf "$W/final_models.gtf" --genome "$GENOME_FA" \
  --outdir "$ANN/final" --prefix AgraG --source BRAKER3_StringTie --link-current $F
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
for name in ("provisional", "final"):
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
