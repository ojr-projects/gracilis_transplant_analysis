#!/usr/bin/env bash
# Stage 03: functional annotation of the final proteome with a local eggNOG-mapper run.
#
#   bash 03_functional_annotation/setup.sh     # once: env + database download and md5 check
#   bash 03_functional_annotation/run.sh
#
# Input : $ANNOT/proteins.faa (one protein per gene; header's first word is the gene_id)
# Output: results/<PREFIX>.emapper.annotations.gz, results/<PREFIX>.emapper.seed_orthologs.gz,
#         results/run_metadata.tsv; full output stays in $GRAC_WORK/03/<tag>/
#
# eggNOG-mapper 2.1.15 with the eggNOG 5.0.2 database, at its command-line defaults. These
# match the web server form in search tool (DIAMOND), taxonomic scope (auto, per query),
# orthologs (all) and GO evidence (non-electronic), passed explicitly below. They do NOT match
# its search thresholds: the CLI applies only e-value 0.001, while the web form pre-fills
# bit score 60, identity 40%, query and subject coverage 20%. Set MIN_SCORE, MIN_PIDENT,
# MIN_QCOV, MIN_SCOV to apply those (unset = CLI default, no filter; keeping the CLI defaults
# was decided by Oliver on 2026-12-22). See README.
# Env: THREADS (default 32), ALLOW_PROVISIONAL=1 to run on the provisional annotation,
#      EMAPPER_ENV (default eggnog2), EGGNOG_DATA (default $GRAC_WORK/03/eggnog5_data).
#
# Nothing in results/ is replaced until every check has passed. The old results of this
# prefix are removed at the start, so a failed run leaves none that look current.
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
PREFIX=AgraG OTHER=AgraP; [ "$TAG" = final ] || { PREFIX=AgraP; OTHER=AgraG; }

# --- guards ---
[ -s "$PROT" ] || die "missing $PROT"
if [ "$TAG" != final ] && [ "${ALLOW_PROVISIONAL:-0}" != 1 ]; then
  die "annotation is '$TAG', not final (set ALLOW_PROVISIONAL=1 to run anyway)"
fi
n_off=$(grep '^>' "$PROT" | grep -vc "^>$PREFIX" || true)
[ "$n_off" -eq 0 ] || die "$n_off protein ids in $PROT do not start with $PREFIX"
for f in eggnog.db eggnog_proteins.dmnd eggnog.taxa.db eggnog.taxa.db.traverse.pkl; do
  [ -s "$DATA/$f" ] || die "missing or empty $DATA/$f (run setup.sh)"
done
[ -e "$DATA/.download_ok" ] || die "database not verified (run setup.sh)"
[ -e "$MAMBA_ROOT_PREFIX/envs/$ENVN/.ready" ] || die "env '$ENVN' not ready (run setup.sh)"
VERSIONS=$(mrun "$ENVN" emapper.py --data_dir "$DATA" --version 2>/dev/null | tail -1)
[[ $VERSIONS == emapper-2.1.* ]] || die "env '$ENVN' is not eggNOG-mapper 2.1: '$VERSIONS'"
[[ $VERSIONS == *"Diamond version found: diamond version"* ]] || die "no DIAMOND in env '$ENVN'"
ls "$RES/$OTHER".emapper.* >/dev/null 2>&1 && die "results/ holds $OTHER output; move it aside first"

SEARCH=()   # optional search thresholds, e.g. MIN_SCORE=60 -> --score 60
for opt in score=MIN_SCORE pident=MIN_PIDENT query_cover=MIN_QCOV subject_cover=MIN_SCOV; do
  var=${opt#*=}; [ -z "${!var:-}" ] || SEARCH+=("--${opt%=*}" "${!var}")
done

# --- run, after clearing stale output ---
mkdir -p "$OUT" "$RES"
rm -rf "$OUT/$PREFIX".emapper.* "$OUT/tmp" "$RES/$PREFIX".emapper.*.gz "$RES/run_metadata.tsv"
mkdir -p "$OUT/tmp"
trap 'rm -f "$RES"/.*.tmp' EXIT
log "emapper on $PROT ($(grep -c '^>' "$PROT") proteins), $THREADS threads, thresholds: ${SEARCH[*]:-CLI defaults}"
mrun "$ENVN" emapper.py -i "$PROT" --itype proteins -m diamond \
  --tax_scope auto --target_orthologs all --go_evidence non-electronic "${SEARCH[@]}" \
  --data_dir "$DATA" --cpu "$THREADS" \
  -o "$PREFIX" --output_dir "$OUT" --temp_dir "$OUT/tmp" --override \
  > "$OUT/emapper.log" 2>&1 || { tail -20 "$OUT/emapper.log" >&2; die "emapper failed (see $OUT/emapper.log)"; }

# --- checks, on $OUT only ---
ANN="$OUT/$PREFIX.emapper.annotations"
SEED="$OUT/$PREFIX.emapper.seed_orthologs"
[ -s "$ANN" ] && [ -s "$SEED" ] || die "annotation or seed_orthologs file missing or empty"
ids() { { grep -v '^#' "$1" || true; } | cut -f1 | sort; }
n_sub=$(grep -c '^>' "$PROT")
n_ann=$(ids "$ANN" | wc -l)
[ "$n_ann" -gt 0 ] || die "no protein was annotated"
n_dup=$(ids "$ANN" | uniq -d | wc -l)
[ "$n_dup" -eq 0 ] || die "$n_dup gene_ids have more than one annotation row"
cmp -s <(ids "$ANN") <(ids "$SEED") || die "seed_orthologs and annotations differ in their query set"
n_bad=$(comm -23 <(ids "$ANN") <(grep '^>' "$PROT" | sed 's/^>//; s/[[:space:]].*//' | sort -u) | wc -l)
[ "$n_bad" -eq 0 ] || die "$n_bad annotated queries are not gene_ids in $PROT"

col() { # col <header name>: rows where that column is neither empty nor "-"; fails if no such column
  awk -F'\t' -v name="$1" '
    /^#query/ { for (i = 1; i <= NF; i++) if ($i == name) c = i; next }
    /^#/ { next }
    c && $c != "-" && $c != "" { n++ }
    END { if (!c) exit 1; print n + 0 }' "$ANN" || die "no column '$1' in $ANN"
}
n_go=$(col GOs); n_ko=$(col KEGG_ko); n_cog=$(col COG_category)
n_pfam=$(col PFAMs); n_desc=$(col Description)
ver_line=$(grep -m1 '^## emapper-' "$ANN" | sed 's/^## //')
cmd_line=$(grep -m1 '^## .*emapper.py' "$ANN" | sed 's/^## //' | sed "s#$HOME#\$HOME#g")

# --- publish: temp files, then rename ---
{
  printf 'item\tvalue\n'
  printf 'date_utc\t%s\n' "$(date -u '+%F %T')"
  printf 'annotation\t%s\n' "$TAG"
  printf 'prefix\t%s\n' "$PREFIX"
  printf 'proteins_md5\t%s\n' "$(md5sum < "$PROT" | cut -d' ' -f1)"
  printf 'emapper_version\t%s\n' "$ver_line"
  printf 'versions\t%s\n' "$VERSIONS"
  printf 'command\t%s\n' "$cmd_line"
  printf 'evalue\t0.001 (CLI default)\n'
  for var in MIN_SCORE MIN_PIDENT MIN_QCOV MIN_SCOV; do
    printf '%s\t%s\n' "${var,,}" "${!var:-none (CLI default)}"
  done
  printf 'genes_submitted\t%s\n' "$n_sub"
  printf 'genes_annotated\t%s\n' "$n_ann"
  printf 'genes_with_GO\t%s\n' "$n_go"
  printf 'genes_with_KEGG_ko\t%s\n' "$n_ko"
  printf 'genes_with_COG_category\t%s\n' "$n_cog"
  printf 'genes_with_PFAM\t%s\n' "$n_pfam"
  printf 'genes_with_description\t%s\n' "$n_desc"
} > "$RES/.run_metadata.tsv.tmp"
gzip -c "$ANN" > "$RES/.ann.gz.tmp"
gzip -c "$SEED" > "$RES/.seed.gz.tmp"
mv "$RES/.ann.gz.tmp" "$RES/$PREFIX.emapper.annotations.gz"
mv "$RES/.seed.gz.tmp" "$RES/$PREFIX.emapper.seed_orthologs.gz"
mv "$RES/.run_metadata.tsv.tmp" "$RES/run_metadata.tsv"
cat "$RES/run_metadata.tsv" >&2
log "03 done: $RES/$PREFIX.emapper.annotations.gz"
