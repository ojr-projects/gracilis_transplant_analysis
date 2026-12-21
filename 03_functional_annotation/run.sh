#!/usr/bin/env bash
# Stage 03: functional annotation of the final proteome with a local eggNOG-mapper run.
#
#   bash 03_functional_annotation/setup.sh     # once: env + database download
#   bash 03_functional_annotation/run.sh
#
# Input : $ANNOT/proteins.faa (one protein per gene; header's first word is the gene_id)
# Output: results/<PREFIX>.emapper.annotations.gz, results/<PREFIX>.emapper.seed_orthologs.gz,
#         results/run_metadata.tsv; full output stays in $GRAC_WORK/03/<tag>/
#
# eggNOG-mapper 2.1 with the eggNOG 5.0.2 database, as on the web server. Settings are its
# defaults, the same as the web server form: DIAMOND search, taxonomic scope auto-adjusted
# per query, annotation transferred from all orthologs, non-electronic GO terms only.
# (The 3.0 beta that bioconda installs by default was tried and not used: see README.)
# Env: THREADS (default 32), ALLOW_PROVISIONAL=1 to run on the provisional annotation,
#      EMAPPER_ENV (default eggnog2), EGGNOG_DATA (default $GRAC_WORK/03/eggnog5_data).
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$HERE/../00_setup/lib.sh"

THREADS=${THREADS:-32}
ENVN=${EMAPPER_ENV:-eggnog2}
DATA=${EGGNOG_DATA:-$GRAC_WORK/03/eggnog5_data}
TAG=$(basename "$(readlink -f "$ANNOT")")
PROT="$ANNOT/proteins.faa"
OUT="$GRAC_WORK/03/$TAG"
RES="$HERE/results"

[ -s "$PROT" ] || die "missing $PROT"
if [ "$TAG" != final ] && [ "${ALLOW_PROVISIONAL:-0}" != 1 ]; then
  die "annotation is '$TAG', not final (set ALLOW_PROVISIONAL=1 to run anyway)"
fi
[ -s "$DATA/eggnog.db" ] || die "missing $DATA/eggnog.db (run setup.sh)"
ls "$DATA"/*.dmnd >/dev/null 2>&1 || die "no DIAMOND database in $DATA (run setup.sh)"
[ -e "$DATA/.download_ok" ] || die "database download not marked complete (run setup.sh)"
[ -x "$MAMBA_ROOT_PREFIX/envs/$ENVN/bin/emapper.py" ] || die "env '$ENVN' missing (run setup.sh)"

PREFIX=AgraG; [ "$TAG" = final ] || PREFIX=AgraP
mkdir -p "$OUT/tmp" "$RES"
log "emapper on $PROT ($(grep -c '^>' "$PROT") proteins), $THREADS threads"
mrun "$ENVN" emapper.py -i "$PROT" --itype proteins -m diamond \
  --data_dir "$DATA" --cpu "$THREADS" \
  -o "$PREFIX" --output_dir "$OUT" --temp_dir "$OUT/tmp" --override \
  > "$OUT/emapper.log" 2>&1 || { tail -20 "$OUT/emapper.log" >&2; die "emapper failed (see $OUT/emapper.log)"; }

ANN="$OUT/$PREFIX.emapper.annotations"
[ -s "$ANN" ] || die "no annotation file produced"
gzip -c "$ANN" > "$RES/$PREFIX.emapper.annotations.gz"
gzip -c "$OUT/$PREFIX.emapper.seed_orthologs" > "$RES/$PREFIX.emapper.seed_orthologs.gz"

# Every annotated query must be a gene_id of this annotation.
n_sub=$(grep -c '^>' "$PROT")
n_ann=$(grep -vc '^#' "$ANN" || true)
n_bad=$(comm -23 <(grep -v '^#' "$ANN" | cut -f1 | sort -u) <(grep '^>' "$PROT" | sed 's/^>//; s/[ \t].*//' | sort -u) | wc -l)
[ "$n_bad" -eq 0 ] || die "$n_bad annotated queries are not gene_ids in $PROT"
n_dup=$(grep -v '^#' "$ANN" | cut -f1 | sort | uniq -d | wc -l)
[ "$n_dup" -eq 0 ] || die "$n_dup gene_ids have more than one annotation row"

col() { # col <header name>: count rows where that column is neither empty nor "-"
  awk -F'\t' -v name="$1" '
    /^#query/ { for (i = 1; i <= NF; i++) if ($i == name) c = i; next }
    /^#/ { next }
    c && $c != "-" && $c != "" { n++ }
    END { print n + 0 }' "$ANN"
}
{
  printf 'item\tvalue\n'
  printf 'date_utc\t%s\n' "$(date -u '+%F %T')"
  printf 'annotation\t%s\n' "$TAG"
  printf 'proteins_md5\t%s\n' "$(md5sum < "$PROT" | cut -d' ' -f1)"
  printf 'emapper_version\t%s\n' "$(grep -m1 '^## emapper-' "$ANN" | sed 's/^## //')"
  printf 'versions\t%s\n' "$(mrun "$ENVN" emapper.py --data_dir "$DATA" --version 2>/dev/null | tail -1)"
  printf 'command\t%s\n' "$(grep -m1 '^## .*emapper.py' "$ANN" | sed 's/^## //' | sed "s#$HOME#\$HOME#g")"
  printf 'genes_submitted\t%s\n' "$n_sub"
  printf 'genes_annotated\t%s\n' "$n_ann"
  printf 'genes_with_GO\t%s\n' "$(col GOs)"
  printf 'genes_with_KEGG_ko\t%s\n' "$(col KEGG_ko)"
  printf 'genes_with_COG_category\t%s\n' "$(col COG_category)"
  printf 'genes_with_PFAM\t%s\n' "$(col PFAMs)"
  printf 'genes_with_description\t%s\n' "$(col Description)"
} > "$RES/run_metadata.tsv"
cat "$RES/run_metadata.tsv" >&2
log "03 done: $RES/$PREFIX.emapper.annotations.gz"
