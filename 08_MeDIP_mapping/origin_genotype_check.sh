#!/usr/bin/env bash
# Optional check of the MeDIP VM/MV labels (WORK_PLAN section 3): do the pooled MeDIP
# libraries carry the allele frequencies of the RNA-seq group they are labelled as?
#     bash 08_MeDIP_mapping/origin_genotype_check.sh      (after stages 01 and 08 run.sh)
# Env: THREADS (default 48; one bcftools job per genome chunk), plus the genotype_check.py
#      knobs MIN_LIB_DP MIN_RANGE ORIGIN_DIFF MIN_SUM_DP TOP_N SEED.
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
mkdir -p "$W/chunks" "$W/rna" "$W/medip" "$RES"
wait_env map
use_env map
export W
mapfile -t RLIBS < <(sheet_rows RNA library)
mapfile -t MLIBS < <(sheet_rows MeDIP library)
RB=(); for l in "${RLIBS[@]}"; do RB+=("$GRAC_WORK/01/bam/$l.bam"); done
MB=(); for l in "${MLIBS[@]}"; do MB+=("$GRAC_WORK/08/bam/$l.bam"); done
for b in "${RB[@]}" "${MB[@]}"; do [ -s "$b.bai" ] || die "missing $b(.bai)"; done
printf '%s\n' "${RB[@]}" > "$W/rna_bams.txt"
printf '%s\n' "${MB[@]}" > "$W/medip_bams.txt"
[ -s "$GENOME.fai" ] || samtools faidx "$GENOME"

# genome chunks balanced by length (largest first, to the currently smallest chunk), BED
if [ ! -s "$W/chunks/done" ]; then
  rm -f "$W"/chunks/*.bed
  sort -k2,2nr "$GENOME.fai" | awk -v n="$THREADS" -v d="$W/chunks" '
    { b = 0; for (i = 1; i < n; i++) if (s[i] < s[b]) b = i
      s[b] += $2; printf "%s\t0\t%s\n", $1, $2 > sprintf("%s/c%03d.bed", d, b) }'
  touch "$W/chunks/done"
fi

# 1. RNA SNP calls -----------------------------------------------------------------
rna_chunk() {
  local c=$1 o="$W/rna/$(basename "$1" .bed).tsv"
  [ -e "$o" ] && return 0
  bcftools mpileup -f "$GENOME" -R "$c" -b "$W/rna_bams.txt" -B -q 20 -Q 20 -d 1000 --skip-indels \
      -a AD,DP -Ou 2> /dev/null \
    | bcftools call -mv -Ou 2> /dev/null \
    | bcftools view -m2 -M2 -v snps -i 'QUAL>=30' -Ou \
    | bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%AD]\n' > "$o.tmp"
  mv "$o.tmp" "$o"
}
export -f rna_chunk
if [ ! -s "$W/sites_alleles.tsv" ]; then
  log "RNA SNP calling on $(ls "$W"/chunks/*.bed | wc -l) chunks"
  ls "$W"/chunks/*.bed | xargs -r -P "$THREADS" -I{} bash -c 'set -euo pipefail; rna_chunk "$1"' _ {}
  cat "$W"/rna/*.tsv > "$W/rna_calls.tsv"
  python -I "$HERE/genotype_check.py" select "$W/rna_calls.tsv" "$SHEET" "$W" | tee "$W/select.log"
fi
[ -s "$W/sites.tsv" ] || die "no informative SNP sites selected; see $W/select.log"

# 3. MeDIP allelic depths at the sites -------------------------------------------------
medip_chunk() {
  local c=$1 o="$W/medip/$(basename "$1" .bed).tsv"
  [ -e "$o" ] && return 0
  bcftools mpileup -f "$GENOME" -R "$c" -T "$W/sites.tsv" -b "$W/medip_bams.txt" -B -q 10 -Q 20 \
      -d 100000 --skip-indels -a AD -Ou 2> /dev/null \
    | bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%AD]\n' > "$o.tmp"
  mv "$o.tmp" "$o"
}
export -f medip_chunk
if [ ! -s "$W/medip_calls.tsv" ]; then
  log "MeDIP allele counts at $(wc -l < "$W/sites.tsv") sites"
  ls "$W"/chunks/*.bed | xargs -r -P "$THREADS" -I{} bash -c 'set -euo pipefail; medip_chunk "$1"' _ {}
  cat "$W"/medip/*.tsv > "$W/medip_calls.tsv.tmp" && mv "$W/medip_calls.tsv.tmp" "$W/medip_calls.tsv"
fi

# 4. score
python -I "$HERE/genotype_check.py" score "$W" "$W/medip_calls.tsv" "$SHEET" "$RES"
cp "$W/select.log" "$RES/genotype_check_select.log" 2> /dev/null || true
log "genotype check done: $RES/genotype_check_verdict.txt"
