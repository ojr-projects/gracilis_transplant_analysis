#!/usr/bin/env bash
# Tests for run.sh's checks and publishing, with a stub emapper.py. Needs only bash and coreutils.
#   bash 03_functional_annotation/tests/test_run.sh
# run.sh and lib.sh are copied into a temp tree, so the real results/ is never touched.
set -uo pipefail
SRC="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
T=$(mktemp -d); trap 'rm -rf "$T"' EXIT
mkdir -p "$T/repo/00_setup" "$T/repo/03_functional_annotation" "$T/bin" "$T/annot/final" \
         "$T/mamba/envs/eggnog2" "$T/data" "$T/work"
cp "$SRC/00_setup/lib.sh" "$T/repo/00_setup/"
cp "$SRC/03_functional_annotation/run.sh" "$T/repo/03_functional_annotation/"
RES="$T/repo/03_functional_annotation/results"
touch "$T/mamba/envs/eggnog2/.ready" "$T/data/.download_ok"
for f in eggnog.db eggnog_proteins.dmnd eggnog.taxa.db eggnog.taxa.db.traverse.pkl; do echo x > "$T/data/$f"; done
printf '>AgraG000001 x\nMK\n>AgraG000002\nMK\n>AgraG000003\nMK\n' > "$T/annot/final/proteins.faa"

# micromamba stub: "run -n <env> cmd..." -> cmd...
printf '#!/usr/bin/env bash\n[ "$1" = run ] && shift 3\nexec "$@"\n' > "$T/bin/micromamba"
# emapper.py stub; STUB = good | dup | nohdr | zero | seedmiss
cat > "$T/bin/emapper.py" <<'EOF'
#!/usr/bin/env bash
for a in "$@"; do [ "$a" = --version ] && { echo "emapper-2.1.15 / Expected eggNOG DB version: 5.0.2 / Diamond version found: diamond version 2.0.15"; exit 0; }; done
echo "$*" > "$STUB_ARGS"
while [ $# -gt 0 ]; do case $1 in -o) p=$2; shift ;; --output_dir) d=$2; shift ;; esac; shift; done
hdr='#query	seed_ortholog	evalue	score	eggNOG_OGs	max_annot_lvl	COG_category	Description	Preferred_name	GOs	EC	KEGG_ko	KEGG_Pathway	KEGG_Module	KEGG_Reaction	KEGG_rclass	BRITE	KEGG_TC	CAZy	BiGG_Reaction	PFAMs'
row() { printf '%s\ts\t1e-10\t100\tOG\t33208|Metazoa\tS\tdesc\t-\t%s\t-\tko:K1\t-\t-\t-\t-\t-\t-\t-\t-\tPF1\n' "$1" "$2"; }
q=(AgraG000001 AgraG000002)
{ echo "## emapper-2.1.15"; echo "## $0 $p"
  [ "$STUB" = nohdr ] && echo "${hdr/	GOs/}" || echo "$hdr"
  if [ "$STUB" != zero ]; then row AgraG000001 GO:1; row AgraG000002 -; fi
  [ "$STUB" = dup ] && row AgraG000002 -
  true; } > "$d/$p.emapper.annotations"
{ echo '#qseqid	sseqid	evalue	bitscore	qstart	qend	sstart	send	pident	qcov	scov'
  [ "$STUB" = zero ] || for x in "${q[@]}"; do [ "$STUB" = seedmiss ] && [ $x = AgraG000002 ] && continue
    printf '%s\ts\t1e-10\t100\t1\t2\t1\t2\t50\t90\t90\n' "$x"; done; true; } > "$d/$p.emapper.seed_orthologs"
EOF
chmod +x "$T/bin/micromamba" "$T/bin/emapper.py"

export PATH="$T/bin:$PATH" MICROMAMBA="$T/bin/micromamba" MAMBA_ROOT_PREFIX="$T/mamba" \
       GRAC_WORK="$T/work" ANNOT="$T/annot/final" EGGNOG_DATA="$T/data" THREADS=1 STUB_ARGS="$T/args"
fails=0
ok()  { echo "ok   - $1"; }
bad() { echo "FAIL - $1"; fails=$((fails + 1)); }
run() { env STUB="$1" "${@:2}" bash "$T/repo/03_functional_annotation/run.sh" < /dev/null > "$T/log" 2>&1; }
meta() { awk -F'\t' -v k="$1" '$1 == k { print $2 }' "$RES/run_metadata.tsv"; }
published() { ls "$RES"/AgraG.emapper.*.gz "$RES/run_metadata.tsv" >/dev/null 2>&1; }
nothing_published() { ! ls "$RES"/AgraG.emapper.*.gz "$RES/run_metadata.tsv" "$RES"/.*.tmp >/dev/null 2>&1; }

if run good && published && [ "$(meta genes_annotated)" = 2 ] && [ "$(meta genes_with_GO)" = 1 ] \
   && [ "$(meta min_score)" = "none (CLI default)" ] && ! grep -q -- --score "$T/args"; then
  ok "good run publishes"; else bad "good run publishes"; cat "$T/log"; fi

if run good MIN_SCORE=60 MIN_QCOV=20 && [ "$(meta min_score)" = 60 ] && [ "$(meta min_qcov)" = 20 ] \
   && grep -q -- '--score 60 --query_cover 20' "$T/args"; then
  ok "thresholds passed through and recorded"; else bad "thresholds passed through and recorded"; fi

# stub mode | case | expected error
while IFS='|' read -r mode name msg; do
  run good                                          # leave valid old results in place first
  if ! run "$mode" && grep -q "ERROR: .*$msg" "$T/log" && nothing_published; then
    ok "$name -> fails, nothing published"; else bad "$name -> fails, nothing published"; cat "$T/log"; fi
done <<'CASES'
dup|duplicate query|more than one annotation row
nohdr|missing header column|no column 'GOs'
zero|0 hits|no protein was annotated
seedmiss|seed/annotation query sets differ|differ in their query set
CASES

run good; mkdir -p "$T/annot/prov"; cp "$T/annot/final/proteins.faa" "$T/annot/prov/"
if ! run good ANNOT="$T/annot/prov" ALLOW_PROVISIONAL=1 && grep -q 'do not start with AgraP' "$T/log"; then
  ok "provisional run refuses AgraG ids"; else bad "provisional run refuses AgraG ids"; fi
sed -i 's/AgraG/AgraP/' "$T/annot/prov/proteins.faa"
if ! run good ANNOT="$T/annot/prov" ALLOW_PROVISIONAL=1 && grep -q 'holds AgraG output' "$T/log"; then
  ok "AgraP run refuses to mix with AgraG results"; else bad "AgraP run refuses to mix with AgraG results"; fi

echo "$fails failed"; [ $fails -eq 0 ]
