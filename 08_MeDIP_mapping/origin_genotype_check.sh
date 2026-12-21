#!/usr/bin/env bash
# Optional check of the MeDIP VM/MV labels (WORK_PLAN section 3): do the pooled MeDIP
# libraries carry the allele frequencies of the RNA-seq group they are labelled as?
#     bash 08_MeDIP_mapping/origin_genotype_check.sh      (after stages 01 and 08 run.sh)
# Env: THREADS (default 48; parallel bcftools jobs), CHUNKS (genome chunks, default 48;
#      recorded in chunks/done: if it or genome.fa.fai changes, all chunk outputs and the
#      site/call files derived from them are cleared and redone), plus the genotype_check.py
#      knobs MIN_LIB_DP MIN_RANGE ORIGIN_DIFF MIN_SUM_DP TOP_N SEED DP_CAP N_BOOT.
# Sample order: BAMs are passed to bcftools as -b lists in sample-sheet order, and the
# sample names bcftools reports (`bcftools query -l`) are checked against that order before
# any calling: RNA BAMs carry @RG SM = library; the MeDIP BAMs have no read groups, so
# bcftools names those samples by BAM path, which is checked instead.
# bcftools stderr: $GRAC_WORK/08/genotype/logs/{rna,medip}_cNNN.log.
# 1. bcftools mpileup (AD, MAPQ>=20, BQ>=20, no BAQ) + call -mv on the 12 RNA BAMs, per chunk
#    -> biallelic SNPs, QUAL>=30; RNA-called, so exonic/intragenic where MeDIP piles up
# 2. genotype_check.py select: well-covered, polymorphic, library-variable sites
# 3. bcftools mpileup -a AD of the 4 MeDIP IP libraries + input at those sites (MAPQ>=10,
#    duplicates skipped by default; any depth, even 1 read)
# 4. genotype_check.py score: pooled allele-frequency similarity of every MeDIP library to each
#    RNA library / group pool / origin pool, RNA-vs-RNA calibration, origin-allele fractions,
#    all per MeDIP-depth stratum.
# Outputs: $GRAC_WORK/08/genotype/; 08_MeDIP_mapping/results/genotype_check.tsv,
#          genotype_check_origin.tsv, genotype_check_verdict.txt
set -euo pipefail
source "$(dirname "$0")/../00_setup/lib.sh"
THREADS=${THREADS:-48}
W="$GRAC_WORK/08/genotype"
HERE="$GRAC_REPO/08_MeDIP_mapping"
RES="$HERE/results"
CHUNKS=${CHUNKS:-48}
mkdir -p "$W/chunks" "$W/rna" "$W/medip" "$W/logs" "$RES"
wait_env map
use_env map
export W
mapfile -t RLIBS < <(sheet_rows RNA library)
mapfile -t MLIBS < <(sheet_rows MeDIP library)
[ ${#RLIBS[@]} -gt 0 ] || die "no RNA libraries in $SHEET"
[ ${#MLIBS[@]} -gt 0 ] || die "no MeDIP libraries in $SHEET"
RB=(); for l in "${RLIBS[@]}"; do RB+=("$GRAC_WORK/01/bam/$l.bam"); done
MB=(); for l in "${MLIBS[@]}"; do MB+=("$GRAC_WORK/08/bam/$l.bam"); done
for b in "${RB[@]}" "${MB[@]}"; do [ -s "$b" ] && [ -s "$b.bai" ] || die "missing $b(.bai)"; done
printf '%s\n' "${RB[@]}" > "$W/rna_bams.txt"
printf '%s\n' "${MB[@]}" > "$W/medip_bams.txt"
[ -s "$GENOME.fai" ] || samtools faidx "$GENOME"

# sample order check: bcftools sample i must be library i of the sheet (SM tag) or BAM i (no RG)
check_samples() {   # check_samples <bam list> <tag> <libs...>
  local list=$1 tag=$2; shift 2
  local libs=("$@") bams got i reg
  mapfile -t bams < "$list"
  reg="$(head -1 "$GENOME.fai" | cut -f1):1-1"
  mapfile -t got < <(bcftools mpileup -f "$GENOME" -b "$list" -r "$reg" -Ou 2> "$W/logs/samples_$tag.log" \
                     | bcftools query -l -)
  [ ${#got[@]} -eq ${#libs[@]} ] || die "$tag: bcftools reports ${#got[@]} samples for ${#libs[@]} libraries (see $W/logs/samples_$tag.log)"
  for i in "${!libs[@]}"; do
    [ "${got[$i]}" = "${libs[$i]}" ] || [ "${got[$i]}" = "${bams[$i]}" ] \
      || die "$tag: bcftools sample $((i + 1)) is '${got[$i]}', expected ${libs[$i]} or ${bams[$i]}"
  done
  printf '%s\n' "${libs[@]}" > "$W/${tag}_libs.txt"   # confirmed column order, read by genotype_check.py
  log "$tag: bcftools sample order matches the sample sheet (${#libs[@]} samples)"
}
check_samples "$W/rna_bams.txt" rna "${RLIBS[@]}"
check_samples "$W/medip_bams.txt" medip "${MLIBS[@]}"

# genome chunks balanced by length (largest first, to the currently smallest chunk), BED.
# chunks/done records the chunking; if it differs, every chunk output and everything built
# from them is stale and removed (so old and new chunk sets can never be mixed).
sig="chunks=$CHUNKS fai_md5=$(md5sum < "$GENOME.fai" | cut -d' ' -f1)"
if [ "$(cat "$W/chunks/done" 2>/dev/null)" != "$sig" ]; then
  log "chunking genome into $CHUNKS chunks (clearing any earlier chunk outputs)"
  rm -f "$W"/chunks/*.bed "$W/chunks/done" "$W"/rna/*.tsv* "$W"/medip/*.tsv* \
        "$W/rna_calls.tsv" "$W/sites.tsv" "$W/sites_alleles.tsv" "$W/rna_counts.npz" "$W/medip_calls.tsv"
  sort -k2,2nr "$GENOME.fai" | awk -v n="$CHUNKS" -v d="$W/chunks" '
    { b = 0; for (i = 1; i < n; i++) if (s[i] < s[b]) b = i
      s[b] += $2; printf "%s\t0\t%s\n", $1, $2 > sprintf("%s/c%03d.bed", d, b) }'
  echo "$sig" > "$W/chunks/done.tmp" && mv "$W/chunks/done.tmp" "$W/chunks/done"
fi
mapfile -t CH < <(ls "$W"/chunks/*.bed)
[ ${#CH[@]} -gt 0 ] || die "no genome chunks"
# concatenate exactly the outputs of the current chunk set (die if one is missing)
cat_chunks() {   # cat_chunks <rna|medip>
  local c o
  for c in "${CH[@]}"; do
    o="$W/$1/$(basename "$c" .bed).tsv"
    [ -e "$o" ] || die "missing chunk output $o"
    cat "$o"
  done
}

# 1. RNA SNP calls -----------------------------------------------------------------
rna_chunk() {
  local c=$1 o="$W/rna/$(basename "$1" .bed).tsv"
  local lg="$W/logs/rna_$(basename "$1" .bed).log"
  [ -e "$o" ] && return 0
  bcftools mpileup -f "$GENOME" -R "$c" -b "$W/rna_bams.txt" -B -q 20 -Q 20 -d 1000 --skip-indels \
      -a AD,DP -Ou 2> "$lg" \
    | bcftools call -mv -Ou 2>> "$lg" \
    | bcftools view -m2 -M2 -v snps -i 'QUAL>=30' -Ou 2>> "$lg" \
    | bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%AD]\n' > "$o.tmp"
  mv "$o.tmp" "$o"
}
export -f rna_chunk
# select writes sites.tsv, rna_counts.npz, then sites_alleles.tsv (each temp + rename)
if [ ! -s "$W/sites_alleles.tsv" ] || [ ! -s "$W/rna_counts.npz" ] || [ ! -s "$W/sites.tsv" ]; then
  rm -f "$W/medip_calls.tsv"   # built on the old site list
  log "RNA SNP calling on ${#CH[@]} chunks"
  printf '%s\n' "${CH[@]}" | xargs -r -P "$THREADS" -I{} bash -c 'set -euo pipefail; rna_chunk "$1"' _ {}
  cat_chunks rna > "$W/rna_calls.tsv.tmp"
  mv "$W/rna_calls.tsv.tmp" "$W/rna_calls.tsv"
  python -I "$HERE/genotype_check.py" select "$W/rna_calls.tsv" "$SHEET" "$W" | tee "$W/select.log"
fi
[ -s "$W/sites.tsv" ] || die "no informative SNP sites selected; see $W/select.log"

# 3. MeDIP allelic depths at the sites -------------------------------------------------
medip_chunk() {
  local c=$1 o="$W/medip/$(basename "$1" .bed).tsv"
  local lg="$W/logs/medip_$(basename "$1" .bed).log"
  [ -e "$o" ] && return 0
  bcftools mpileup -f "$GENOME" -R "$c" -T "$W/sites.tsv" -b "$W/medip_bams.txt" -B -q 10 -Q 20 \
      -d 100000 --skip-indels -a AD -Ou 2> "$lg" \
    | bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%AD]\n' > "$o.tmp"
  mv "$o.tmp" "$o"
}
export -f medip_chunk
if [ ! -s "$W/medip_calls.tsv" ] || [ "$W/medip_calls.tsv" -ot "$W/sites_alleles.tsv" ]; then
  # chunk outputs older than the current site list belong to an earlier one; newer ones are
  # kept (resume after an interruption)
  find "$W/medip" -name 'c*.tsv*' ! -newer "$W/sites_alleles.tsv" -delete
  log "MeDIP allele counts at $(wc -l < "$W/sites.tsv") sites"
  printf '%s\n' "${CH[@]}" | xargs -r -P "$THREADS" -I{} bash -c 'set -euo pipefail; medip_chunk "$1"' _ {}
  cat_chunks medip > "$W/medip_calls.tsv.tmp"
  mv "$W/medip_calls.tsv.tmp" "$W/medip_calls.tsv"
fi

# 4. score
python -I "$HERE/genotype_check.py" score "$W" "$W/medip_calls.tsv" "$SHEET" "$RES"
cp "$W/select.log" "$RES/genotype_check_select.log" 2> /dev/null || true
{
  echo "# origin_genotype_check run metadata, written $(date '+%F %T')"
  { bcftools --version || true; } | head -1
  python -c 'import sys, numpy; print("python", sys.version.split()[0], "numpy", numpy.__version__)' || true
  echo "THREADS $THREADS"; echo "$(cat "$W/chunks/done")"
  for v in MIN_LIB_DP MIN_RANGE ORIGIN_DIFF MIN_SUM_DP TOP_N SEED DP_CAP N_BOOT; do echo "$v ${!v:-default}"; done
  echo "rna: mpileup -B -q 20 -Q 20 -d 1000 --skip-indels -a AD,DP | call -mv | view -m2 -M2 -v snps -i QUAL>=30"
  echo "medip: mpileup -B -q 10 -Q 20 -d 100000 --skip-indels -a AD at the selected sites (duplicates skipped)"
} > "$RES/genotype_check_metadata.txt.tmp"
mv "$RES/genotype_check_metadata.txt.tmp" "$RES/genotype_check_metadata.txt"
log "genotype check done: $RES/genotype_check_verdict.txt"
