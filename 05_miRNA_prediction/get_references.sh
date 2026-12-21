#!/usr/bin/env bash
# Fetch reference miRNAs for miRDeep2 (related-species matures) and for family naming.
# URLs verified 2026-12-21:
#   MirGeneDB 3.x per-species FASTA: https://mirgenedb.org/fasta/<code>?mat=1 (matures)
#                                     https://mirgenedb.org/fasta/<code>?pre=1 (precursors)
#     codes (lower case): efe Eisenia fetida, cte Capitella teleta, ofu Owenia fusiformis,
#     pdu Platynereis dumerilii, plus the other annelids snu Sipunculus nudus and
#     dgr Dimorphilus gyrociliatus; ALL = every species.
#     NOTE: MirGeneDB 'Agr' is the chiton Acanthopleura granulata, not Amynthas gracilis.
#     Our own IDs also start 'Agra-' (INTERFACES); the chiton entries stay in the 'all'
#     reference set under their MirGeneDB names and only matter as family evidence.
#   miRBase: https://www.mirbase.org/download/mature.fa and hairpin.fa (U alphabet).
#     The organisms.txt taxonomy file is no longer served, so metazoan prefixes are parsed
#     from the Metazoa branch of https://www.mirbase.org/browse/ (organism=<prefix> links).
#     If that parse finds < 50 prefixes the script aborts (ALLOW_ALL_MIRBASE=1: use the full
#     mature.fa with a warning instead).
#
# Output ($GRAC_WORK/05/refs): every FASTA is U->T, upper case, header = first word with
# characters outside [A-Za-z0-9_.*-] replaced by '_' (miRDeep2 rejects whitespace).
#   mirgenedb_<code>_{mature,pre}.fa, mirgenedb_annelid_{mature,pre}.fa,
#   mirgenedb_all_mature.fa, mirbase_metazoa_mature.fa, mirbase_metazoa_hairpin.fa,
#   related_mature.fa  (miRDeep2 'other species' set = MirGeneDB all + miRBase metazoa,
#                       unique headers), manifest.tsv (url, md5, n_seqs, date)
set -euo pipefail
GRAC_WORK=${GRAC_WORK:-$HOME/work}
OUT=${REFS_DIR:-$GRAC_WORK/05/refs}
ANNELIDS=${ANNELIDS:-"efe cte ofu pdu snu dgr"}
MGDB=${MGDB_URL:-https://mirgenedb.org/fasta}
MIRBASE=${MIRBASE_URL:-https://www.mirbase.org/download}
mkdir -p "$OUT/raw"
cd "$OUT"

fetch() {  # url dest
  [[ -s $2 ]] && return 0
  curl -fsSL --retry 3 --max-time 300 "$1" -o "$2.tmp"
  [[ -s $2.tmp ]] || { echo "empty download: $1" >&2; exit 1; }
  mv "$2.tmp" "$2"
  printf '%s\t%s\t%s\t%s\t%s\n' "$(basename "$2")" "$1" "$(md5sum < "$2" | cut -c1-32)" \
    "$(grep -c '^>' "$2" || true)" "$(date -u +%F)" >> raw/manifest.tsv
}

clean() {  # in.fa > out.fa ; U->T, uppercase, safe unique-ish headers
  awk '/^>/ {h=$1; sub(/^>/,"",h); gsub(/[^A-Za-z0-9_.*-]/,"_",h); print ">" h; next}
       {s=toupper($0); gsub(/U/,"T",s); gsub(/[^ACGTN]/,"N",s); print s}' "$1"
}

dedupe_headers() {  # keep first record per header
  awk '/^>/ {keep = !($0 in seen); seen[$0]=1} keep' "$@"
}

[[ -f raw/manifest.tsv ]] || printf 'file\turl\tmd5\tn_seqs\tdate\n' > raw/manifest.tsv

# MirGeneDB
for sp in $ANNELIDS; do
  fetch "$MGDB/$sp?mat=1" "raw/mirgenedb_${sp}_mature.fa"
  fetch "$MGDB/$sp?pre=1" "raw/mirgenedb_${sp}_pre.fa"
  clean "raw/mirgenedb_${sp}_mature.fa" > "mirgenedb_${sp}_mature.fa"
  clean "raw/mirgenedb_${sp}_pre.fa" > "mirgenedb_${sp}_pre.fa"
done
dedupe_headers $(for sp in $ANNELIDS; do echo "mirgenedb_${sp}_mature.fa"; done) > mirgenedb_annelid_mature.fa
dedupe_headers $(for sp in $ANNELIDS; do echo "mirgenedb_${sp}_pre.fa"; done) > mirgenedb_annelid_pre.fa
fetch "$MGDB/ALL?mat=1" raw/mirgenedb_all_mature.fa
clean raw/mirgenedb_all_mature.fa > mirgenedb_all_mature.fa

# miRBase, restricted to metazoan prefixes
fetch "$MIRBASE/mature.fa" raw/mirbase_mature.fa
fetch "$MIRBASE/hairpin.fa" raw/mirbase_hairpin.fa
fetch "https://www.mirbase.org/browse/" raw/mirbase_browse.html
python3 - raw/mirbase_browse.html > mirbase_metazoa_prefixes.txt <<'PY'
import re, sys
t = open(sys.argv[1], errors="ignore").read()
m = re.search(r'class="caret">Metazoa<', t)
if not m:
    sys.exit(0)
rest = t[m.end():]
# the next top-level kingdom after Metazoa (Mycetozoa / Viridiplantae / Viruses ...)
nxt = re.search(r'class="caret">(Mycetozoa|Viridiplantae|Viruses|Rhodophyta)<', rest)
block = rest[:nxt.start()] if nxt else rest
for p in sorted(set(re.findall(r'organism=([A-Za-z0-9]+)', block))):
    print(p)
PY
NPREF=$(wc -l < mirbase_metazoa_prefixes.txt)
if (( NPREF >= 50 )); then
  for kind in mature hairpin; do
    awk 'NR==FNR {ok[$1]=1; next}
         /^>/ {split(substr($1,2),a,"-"); keep = (a[1] in ok)} keep' \
      mirbase_metazoa_prefixes.txt "raw/mirbase_${kind}.fa" > "raw/mirbase_metazoa_${kind}.fa"
  done
else
  # the browse page layout changed: refuse to silently mix plant/viral miRNAs into the references
  if [[ ${ALLOW_ALL_MIRBASE:-0} != 1 ]]; then
    echo "ERROR: parsed only $NPREF metazoan prefixes from the miRBase browse page; fix the parser or set ALLOW_ALL_MIRBASE=1 to use all of miRBase" >&2
    exit 1
  fi
  echo "WARNING: parsed only $NPREF metazoan prefixes from miRBase browse page; using all of miRBase (ALLOW_ALL_MIRBASE=1)" >&2
  cp raw/mirbase_mature.fa raw/mirbase_metazoa_mature.fa
  cp raw/mirbase_hairpin.fa raw/mirbase_metazoa_hairpin.fa
fi
clean raw/mirbase_metazoa_mature.fa > mirbase_metazoa_mature.fa
clean raw/mirbase_metazoa_hairpin.fa > mirbase_metazoa_hairpin.fa

# miRDeep2 related-species set
dedupe_headers mirgenedb_annelid_mature.fa mirgenedb_all_mature.fa mirbase_metazoa_mature.fa > related_mature.fa

cp raw/manifest.tsv manifest.tsv
for f in mirgenedb_annelid_mature.fa mirgenedb_annelid_pre.fa mirgenedb_all_mature.fa \
         mirbase_metazoa_mature.fa related_mature.fa; do
  printf '%s\t%s sequences\n' "$f" "$(grep -c '^>' "$f")"
done | tee refs_counts.txt
echo "metazoan miRBase prefixes: $NPREF" | tee -a refs_counts.txt
