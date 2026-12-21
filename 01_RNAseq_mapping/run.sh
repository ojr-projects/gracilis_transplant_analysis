#!/usr/bin/env bash
# STAR pooled two-pass alignment of the RNA-seq libraries (unstranded, paired).
#     bash 01_RNAseq_mapping/run.sh
# Env: THREADS (total, default 64: leaves room for the miRNA and MeDIP tracks),
#      JOBS (libraries aligned at once, default 4; threads per job = THREADS / JOBS).
# Steps (each skipped when its output exists):
#   1. STAR index, no annotation, --genomeSAindexNbases 13      $GRAC_WORK/01/star_index
#   2. pass 1 per library, junctions only                        $GRAC_WORK/01/pass1/
#   3. pooled junctions: canonical, >= 3 unique reads in >= 2 libraries  $GRAC_WORK/01/sj_pass1.tab
#   4. pass 2 per library with the pooled junctions inserted; XS strand tag from the intron
#      motif (StringTie needs it for unstranded data), non-canonical unannotated junctions removed
#        $GRAC_WORK/01/bam/{library}.bam (+.bai), logs in $GRAC_WORK/01/star/
#   5. $GRAC_WORK/01/merged.bam (+.bai) for gene calling
#   6. 01_RNAseq_mapping/results/mapping_summary.tsv, sj_pass1_count.txt, run_metadata.txt
# Re-running after everything is complete does no alignment work: it only rewrites the
# summary, the copied STAR logs and run_metadata.txt.
set -euo pipefail
source "$(dirname "$0")/../00_setup/lib.sh"
THREADS=${THREADS:-64}
JOBS=${JOBS:-4}
TPJ=$(( THREADS / JOBS > 0 ? THREADS / JOBS : 1 ))
W="$GRAC_WORK/01"
IDX="$W/star_index"
RES="$GRAC_REPO/01_RNAseq_mapping/results"
mkdir -p "$W/pass1" "$W/star" "$W/bam" "$RES"
wait_env map
use_env map
raise_nofile
export W IDX TPJ
[ -s "$GENOME" ] || die "no $GENOME (run 00_setup/download.sh)"
mapfile -t LIBS < <(sheet_rows RNA library)
[ ${#LIBS[@]} -gt 0 ] || die "no RNA libraries in $SHEET"
lib_done() { [ -s "$W/bam/$1.bam" ] && [ -s "$W/bam/$1.bam.bai" ]; }
export -f lib_done
for l in "${LIBS[@]}"; do
  lib_done "$l" && continue   # reads only needed for libraries still to align
  for r in R1 R2; do
    [ -s "$TRIM/${l}_$r.fastq.gz" ] || die "missing $TRIM/${l}_$r.fastq.gz (run 00_setup/trim.sh RNA)"
  done
done

# 1. index ----------------------------------------------------------------------------
if [ ! -s "$IDX/SA" ] || [ ! -s "$IDX/genomeParameters.txt" ]; then
  log "STAR index"
  rm -rf "$IDX" "$IDX.tmp"; mkdir -p "$IDX.tmp"
  # genomeSAindexNbases = min(14, log2(589e6)/2 - 1) = 13; 14 risks a segfault
  STAR --runMode genomeGenerate --runThreadN "$THREADS" --genomeDir "$IDX.tmp" \
       --genomeFastaFiles "$GENOME" --genomeSAindexNbases "${SA_NBASES:-13}" \
       --outFileNamePrefix "$W/index_" > "$W/index.log" 2>&1
  mv "$IDX.tmp" "$IDX"
fi

# 2. pass 1 ----------------------------------------------------------------------------
pass1() {
  local l=$1 p="$W/pass1/${1}_"
  [ -s "${p}SJ.out.tab" ] && [ -s "${p}Log.final.out" ] && return 0
  rm -rf "${p}"*
  STAR --runThreadN "$TPJ" --genomeDir "$IDX" --readFilesCommand zcat \
       --readFilesIn "$TRIM/${l}_R1.fastq.gz" "$TRIM/${l}_R2.fastq.gz" \
       --outSAMtype None --outFileNamePrefix "$p" > /dev/null
  rm -rf "${p}_STARtmp" "${p}_STARgenome"
  log "pass 1 $l"
}
export -f pass1
if [ ! -s "$W/sj_pass1.tab" ]; then   # pass 1 only feeds the pooled junction list
  log "pass 1: ${#LIBS[@]} libraries, $JOBS x $TPJ threads"
  printf '%s\n' "${LIBS[@]}" | xargs -r -P "$JOBS" -I{} bash -c 'set -euo pipefail; pass1 "$1"' _ {}
fi

# 3. pooled junctions --------------------------------------------------------------------
# no annotation, so: canonical/semi-canonical motif, >= 3 uniquely mapped reads in >= 2
# libraries (2 of 3 replicates suffices for a group; removes one-off noise)
# pooled over the sample-sheet libraries only (no glob: a stray SJ.out.tab must not leak in)
if [ ! -s "$W/sj_pass1.tab" ]; then
  for l in "${LIBS[@]}"; do
    [ -s "$W/pass1/${l}_SJ.out.tab" ] || die "missing $W/pass1/${l}_SJ.out.tab"
    cat "$W/pass1/${l}_SJ.out.tab"
  done | awk -F'\t' -v OFS='\t' '
    $5 > 0 && $7 >= 3 { k = $1 OFS $2 OFS $3 OFS ($4 == 1 ? "+" : "-"); n[k]++ }
    END { for (k in n) if (n[k] >= 2) print k }' | sort -k1,1 -k2,2n > "$W/sj_pass1.tab.tmp"
  [ -s "$W/sj_pass1.tab.tmp" ] || die "no pass-1 junctions passed the filter"
  mv "$W/sj_pass1.tab.tmp" "$W/sj_pass1.tab"
fi
echo "junctions inserted for pass 2: $(wc -l < "$W/sj_pass1.tab")" | tee "$RES/sj_pass1_count.txt"

# 4. pass 2 ----------------------------------------------------------------------------
pass2() {
  local l=$1 p="$W/star/${1}_"
  lib_done "$l" && return 0
  rm -rf "${p}"*
  STAR --runThreadN "$TPJ" --genomeDir "$IDX" --readFilesCommand zcat \
       --readFilesIn "$TRIM/${l}_R1.fastq.gz" "$TRIM/${l}_R2.fastq.gz" \
       --sjdbFileChrStartEnd "$W/sj_pass1.tab" --sjdbOverhang 100 \
       --outSAMstrandField intronMotif --outFilterIntronMotifs RemoveNoncanonicalUnannotated \
       --outSAMattributes NH HI AS nM NM XS --outSAMunmapped None \
       --outSAMattrRGline ID:"$l" SM:"$l" \
       --outSAMtype BAM SortedByCoordinate --limitBAMsortRAM 12000000000 \
       --outFileNamePrefix "$p" > /dev/null
  mv "${p}Aligned.sortedByCoord.out.bam" "$W/bam/$l.bam"
  samtools index -@ 4 "$W/bam/$l.bam" "$W/bam/$l.bam.bai.tmp"
  mv "$W/bam/$l.bam.bai.tmp" "$W/bam/$l.bam.bai"
  rm -rf "${p}_STARtmp" "${p}_STARgenome" "${p}_STARpass1"
  log "pass 2 $l"
}
export -f pass2
log "pass 2: ${#LIBS[@]} libraries, $JOBS x $TPJ threads"
printf '%s\n' "${LIBS[@]}" | xargs -r -P "$JOBS" -I{} bash -c 'set -euo pipefail; pass2 "$1"' _ {}

# 5. merged BAM for gene calling ----------------------------------------------------------
if [ ! -s "$W/merged.bam" ] || [ ! -s "$W/merged.bam.bai" ]; then
  log "merging"
  bams=(); for l in "${LIBS[@]}"; do bams+=("$W/bam/$l.bam"); done
  samtools merge -f -@ "$THREADS" -o "$W/merged.tmp.bam" "${bams[@]}"
  mv "$W/merged.tmp.bam" "$W/merged.bam"
  samtools index -@ "$THREADS" "$W/merged.bam" "$W/merged.bam.bai.tmp"
  mv "$W/merged.bam.bai.tmp" "$W/merged.bam.bai"
fi

# 6. summary ---------------------------------------------------------------------------
# STAR's Log.final.out: from $W/star/, or the copy in results/logs/ if $W/star/ was cleaned
mkdir -p "$RES/logs"
final_log() {
  if [ -s "$W/star/${1}_Log.final.out" ]; then echo "$W/star/${1}_Log.final.out"
  elif [ -s "$RES/logs/${1}.Log.final.out" ]; then echo "$RES/logs/${1}.Log.final.out"
  else die "no Log.final.out for $1"; fi
}
for l in "${LIBS[@]}"; do final_log "$l" > /dev/null; done
{
  printf 'library\tinput_pairs\tunique_pct\tmulti_pct\ttoo_many_loci_pct\tunmapped_mismatches_pct\tunmapped_short_pct\tunmapped_other_pct\tsplices_total\tmismatch_rate_pct\tmean_mapped_len\n'
  for l in "${LIBS[@]}"; do
    awk -F'\t' -v l="$l" '
      { gsub(/^ +/, "", $1); sub(/ \|$/, "", $1); gsub(/%/, "", $2); x[$1] = $2 }
      END { print l "\t" x["Number of input reads"] "\t" x["Uniquely mapped reads %"] "\t" \
            x["% of reads mapped to multiple loci"] "\t" x["% of reads mapped to too many loci"] "\t" \
            x["% of reads unmapped: too many mismatches"] "\t" \
            x["% of reads unmapped: too short"] "\t" x["% of reads unmapped: other"] "\t" \
            x["Number of splices: Total"] "\t" x["Mismatch rate per base, %"] "\t" x["Average mapped length"] }' \
      "$(final_log "$l")"
  done
} > "$RES/mapping_summary.tsv.tmp"
mv "$RES/mapping_summary.tsv.tmp" "$RES/mapping_summary.tsv"
for l in "${LIBS[@]}"; do
  f=$(final_log "$l"); [ "$f" = "$RES/logs/${l}.Log.final.out" ] || cp "$f" "$RES/logs/${l}.Log.final.out"
done
{
  echo "# 01_RNAseq_mapping run metadata, written $(date '+%F %T')"
  echo "STAR $(STAR --version)"
  { samtools --version || true; } | head -1
  echo "THREADS $THREADS"; echo "JOBS $JOBS"; echo "threads_per_job $TPJ"
  echo "SA_NBASES ${SA_NBASES:-13}"
  echo "pass1_junction_filter canonical (col5>0), >=3 unique reads in >=2 libraries"
  echo "pass2_params --sjdbOverhang 100 --outSAMstrandField intronMotif --outFilterIntronMotifs RemoveNoncanonicalUnannotated --outSAMattributes NH HI AS nM NM XS --outSAMunmapped None --limitBAMsortRAM 12000000000 (STAR defaults otherwise, incl. --genomeChrBinNbits 18, --alignIntronMax 0)"
  echo "index_genomeParameters $(grep -E '^versionGenome|^genomeChrBinNbits|^genomeSAindexNbases' "$IDX/genomeParameters.txt" 2>/dev/null | tr '\t\n' ' ')"
  echo "libraries ${LIBS[*]}"
} > "$RES/run_metadata.txt.tmp"
mv "$RES/run_metadata.txt.tmp" "$RES/run_metadata.txt"
column -t "$RES/mapping_summary.tsv" >&2 || true
log "01 done: $W/bam/*.bam, $W/merged.bam"
