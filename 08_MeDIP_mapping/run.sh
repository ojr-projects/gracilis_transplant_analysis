#!/usr/bin/env bash
# bowtie2 mapping of the MeDIP IP libraries and the gDNA input (single-end ~49 bp).
#     bash 08_MeDIP_mapping/run.sh
# Env: THREADS (total, default 40), JOBS (libraries at once, default 5),
#      BW_BINSIZE (bamCoverage bin, default 1 bp: stage 09 bins can be ~2 bp),
#      FRAGLEN (force the extension length; default: median IP estimate, fallback 200;
#      applied on every run: bigWigs made with another extension or bin size are remade).
# Steps (each skipped when its output exists):
#   1. bowtie2 index of genome.fa                                  $GRAC_WORK/08/bt2/genome
#   2. per library: bowtie2 --end-to-end (default sensitivity), MAPQ >= 10, sort,
#      samtools markdup (marks, does not remove)                   $GRAC_WORK/08/bam/{library}.bam(.bai)
#   3. strand cross-correlation fragment length per library (fraglen.py; cached per library in
#      $GRAC_WORK/08/logs/{library}.fraglen, recomputed if made by an older fraglen.py)
#        -> $GRAC_WORK/08/fragment_length.tsv; ONE common extension length (median of the
#           IP libraries' "ok" estimates; even count: mean of the two middle ones, rounded;
#           none ok: 200; FRAGLEN overrides) for every library, columns extend_source, extend_used.
#           The input library is the sheet row with group == Input.
#   4. CPM bigWig of reads extended to that length, duplicates excluded
#        $GRAC_WORK/08/bw/{library}.cpm.bw (+ .cpm.bw.ext: "extension binsize" it was made with)
#   5. 08_MeDIP_mapping/results/mapping_summary.tsv, fragment_length.tsv (copy), cc curves,
#      run_metadata.txt (tool versions, parameters)
set -euo pipefail
source "$(dirname "$0")/../00_setup/lib.sh"
THREADS=${THREADS:-40}
JOBS=${JOBS:-5}
TPJ=$(( THREADS / JOBS > 0 ? THREADS / JOBS : 1 ))
BW_BINSIZE=${BW_BINSIZE:-1}
W="$GRAC_WORK/08"
RES="$GRAC_REPO/08_MeDIP_mapping/results"
HERE="$GRAC_REPO/08_MeDIP_mapping"
mkdir -p "$W/bt2" "$W/bam" "$W/bw" "$W/logs" "$RES/cc"
wait_env map
use_env map
export W TPJ BW_BINSIZE HERE
[ -s "$GENOME" ] || die "no $GENOME"
[ -s "$GENOME.fai" ] || samtools faidx "$GENOME"
mapfile -t LIBS < <(sheet_rows MeDIP library)
[ ${#LIBS[@]} -gt 0 ] || die "no MeDIP libraries in $SHEET"
mapfile -t INPUTS < <(sheet_rows MeDIP library,group | awk -F'\t' '$2 == "Input" {print $1}')
is_input() { local x; for x in "${INPUTS[@]}"; do [ "$x" = "$1" ] && return 0; done; return 1; }
map_done() { [ -s "$W/bam/$1.bam" ] && [ -s "$W/bam/$1.bam.bai" ] && [ -s "$W/logs/$1.flagstat.txt" ]; }
export -f map_done
for l in "${LIBS[@]}"; do
  map_done "$l" && continue   # reads only needed for libraries still to map
  [ -s "$TRIM/${l}_R1.fastq.gz" ] || die "missing $TRIM/${l}_R1.fastq.gz (00_setup/trim.sh MeDIP)"
done

# 1. index (files renamed from tmp_genome.*, genome.rev.2.* last: the guard checks that one)
if [ ! -s "$W/bt2/genome.rev.2.bt2" ] && [ ! -s "$W/bt2/genome.rev.2.bt2l" ]; then
  log "bowtie2-build ($THREADS threads)"
  rm -f "$W"/bt2/genome.* "$W"/bt2/tmp_genome.*
  bowtie2-build --threads "$THREADS" "$GENOME" "$W/bt2/tmp_genome" > "$W/logs/bt2_build.log" 2>&1
  for f in "$W"/bt2/tmp_genome.*; do
    case $f in *.rev.2.bt2|*.rev.2.bt2l) continue ;; esac
    mv "$f" "${f/tmp_genome/genome}"
  done
  for f in "$W"/bt2/tmp_genome.rev.2.bt2*; do mv "$f" "${f/tmp_genome/genome}"; done
fi

# 2. map, filter, sort, mark duplicates
# done = bam + bai + flagstat; the .bai is moved into place last
map_one() {
  local l=$1 b="$W/bam/$1.bam"
  map_done "$l" && return 0
  rm -f "$W/bam/$l.sorttmp"* "$b.tmp.bam" "$b.bai.tmp" "$b.bai"
  bowtie2 --end-to-end -p "$TPJ" -x "$W/bt2/genome" -U "$TRIM/${l}_R1.fastq.gz" 2> "$W/logs/$l.bowtie2.log" \
    | samtools view -u -q 10 -F 0x904 - \
    | samtools sort -@ 4 -m 2G -T "$W/bam/$l.sorttmp" -u - \
    | samtools markdup -@ 4 -s -f "$W/logs/$l.markdup.txt" - "$b.tmp.bam"
  samtools index "$b.tmp.bam" "$b.bai.tmp"
  samtools flagstat "$b.tmp.bam" > "$W/logs/$l.flagstat.txt.tmp"
  mv "$b.tmp.bam" "$b"
  mv "$W/logs/$l.flagstat.txt.tmp" "$W/logs/$l.flagstat.txt"
  mv "$b.bai.tmp" "$b.bai"
  rm -f "$W/bam/$l.sorttmp"*
  log "mapped $l"
}
export -f map_one
log "mapping ${#LIBS[@]} libraries, $JOBS x $TPJ threads"
printf '%s\n' "${LIBS[@]}" | xargs -r -P "$JOBS" -I{} bash -c 'set -euo pipefail; map_one "$1"' _ {}

# 3. fragment length. Per-library estimate cached in logs/{library}.fraglen; a cache with the
# wrong number of fields (older fraglen.py: 10) or no curve is recomputed. The table and the
# extension length are rebuilt on every run, so FRAGLEN always takes effect.
FL="$W/fragment_length.tsv"
FL_NF=12   # fields printed by the current fraglen.py
fl_one() {
  local l=$1 f="$W/logs/$1.fraglen"
  if [ -s "$f" ] && [ "$(awk -F'\t' '{print NF; exit}' "$f")" = "$FL_NF" ] && [ -s "$W/logs/$l.cc.tsv" ]; then return 0; fi
  CC_CURVE="$W/logs/$l.cc.tsv.tmp" python -I "$HERE/fraglen.py" "$W/bam/$l.bam" > "$f.tmp"
  mv "$W/logs/$l.cc.tsv.tmp" "$W/logs/$l.cc.tsv"
  mv "$f.tmp" "$f"
  log "fragment length $l: $(cut -f2,10 "$f" | tr '\t' ' ')"
}
export -f fl_one
export FL_NF
log "strand cross-correlation (cached where current)"
printf '%s\n' "${LIBS[@]}" | xargs -r -P "$JOBS" -I{} bash -c 'set -euo pipefail; fl_one "$1"' _ {}
med=$(for l in "${LIBS[@]}"; do is_input "$l" || cat "$W/logs/$l.fraglen"; done \
      | awk -F'\t' '$10 == "ok" {print $2}' | sort -n \
      | awk '{a[NR] = $1} END {if (!NR) print "";
                                else if (NR % 2) print a[(NR + 1) / 2];
                                else printf "%d\n", (a[NR / 2] + a[NR / 2 + 1]) / 2 + 0.5}')
if [ -n "${FRAGLEN:-}" ]; then EXT=$FRAGLEN; src=FRAGLEN_override
elif [ -n "$med" ]; then EXT=$med; src=median_ok_IP_estimates
else EXT=200; src=fallback_no_ok_estimate; fi
{ printf 'library\tfraglen_est\tphantom_peak\tcc_frag\tcc_phantom\tcc_min\tnsc\trsc\treads\tflag\tpeak_z\tprom_z\tis_input\textend_source\textend_used\n'
  for l in "${LIBS[@]}"; do
    printf '%s\t%s\t%s\t%s\n' "$(cat "$W/logs/$l.fraglen")" "$(is_input "$l" && echo yes || echo no)" "$src" "$EXT"
  done; } > "$FL.tmp"
mv "$FL.tmp" "$FL"
cp "$FL" "$RES/fragment_length.tsv.tmp" && mv "$RES/fragment_length.tsv.tmp" "$RES/fragment_length.tsv"
for l in "${LIBS[@]}"; do
  if [ -s "$W/logs/$l.cc.tsv" ]; then gzip -c "$W/logs/$l.cc.tsv" > "$RES/cc/$l.cc.tsv.gz"; fi
done
export EXT
log "extending reads to $EXT bp ($src)"

# 4. CPM bigWigs
bw_one() {   # remade when missing or made with another extension / bin size (.ext file)
  local l=$1 o="$W/bw/$1.cpm.bw"
  [ -s "$o" ] && [ "$(cat "$o.ext" 2>/dev/null)" = "$EXT $BW_BINSIZE" ] && return 0
  rm -f "$o.ext"
  bamCoverage -b "$W/bam/$l.bam" -o "$o.tmp.bw" -p "$TPJ" --binSize "$BW_BINSIZE" \
    --normalizeUsing CPM --extendReads "$EXT" --samFlagExclude 1024 --minMappingQuality 10 \
    > "$W/logs/$l.bamCoverage.log" 2>&1
  mv "$o.tmp.bw" "$o"
  echo "$EXT $BW_BINSIZE" > "$o.ext"
  log "bigwig $l (extend $EXT, bin $BW_BINSIZE)"
}
export -f bw_one
printf '%s\n' "${LIBS[@]}" | xargs -r -P "$JOBS" -I{} bash -c 'set -euo pipefail; bw_one "$1"' _ {}

# 4b. sensitivity variant (stage 09/10 "dupkept"): identical CPM bigWigs with duplicates KEPT
#     (no --samFlagExclude 1024), same MAPQ, extension and bin size, same .ext regeneration rule
#        $GRAC_WORK/08/bw_dupkept/{library}.cpm.bw (+ .cpm.bw.ext)
mkdir -p "$W/bw_dupkept"
bw_dk_one() {
  local l=$1 o="$W/bw_dupkept/$1.cpm.bw"
  [ -s "$o" ] && [ "$(cat "$o.ext" 2>/dev/null)" = "$EXT $BW_BINSIZE" ] && return 0
  rm -f "$o.ext"
  bamCoverage -b "$W/bam/$l.bam" -o "$o.tmp.bw" -p "$TPJ" --binSize "$BW_BINSIZE" \
    --normalizeUsing CPM --extendReads "$EXT" --minMappingQuality 10 \
    > "$W/logs/$l.bamCoverage_dupkept.log" 2>&1
  mv "$o.tmp.bw" "$o"
  echo "$EXT $BW_BINSIZE" > "$o.ext"
  log "bigwig (duplicates kept) $l (extend $EXT, bin $BW_BINSIZE)"
}
export -f bw_dk_one
printf '%s\n' "${LIBS[@]}" | xargs -r -P "$JOBS" -I{} bash -c 'set -euo pipefail; bw_dk_one "$1"' _ {}

# 5. summary
{
  printf 'library\tinput_reads\toverall_alignment_pct\tmapq10_reads\tduplicates\tdup_pct\tnondup_reads\n'
  for l in "${LIBS[@]}"; do
    inp=$(awk '/reads; of these/ {print $1; exit}' "$W/logs/$l.bowtie2.log")
    ov=$(awk '/overall alignment rate/ {sub(/%/, "", $1); print $1}' "$W/logs/$l.bowtie2.log")
    tot=$(awk '/in total/ {print $1; exit}' "$W/logs/$l.flagstat.txt")
    dup=$(awk '/duplicates/ && !/primary/ {print $1; exit}' "$W/logs/$l.flagstat.txt")
    awk -v l="$l" -v i="$inp" -v o="$ov" -v t="$tot" -v d="$dup" \
      'BEGIN {printf "%s\t%s\t%s\t%s\t%s\t%.2f\t%s\n", l, i, o, t, d, (t ? 100 * d / t : 0), t - d}'
  done
} > "$RES/mapping_summary.tsv.tmp"
mv "$RES/mapping_summary.tsv.tmp" "$RES/mapping_summary.tsv"
{
  echo "# 08_MeDIP_mapping run metadata, written $(date '+%F %T')"
  bowtie2 --version 2>/dev/null | head -1 || true
  { samtools --version || true; } | head -1
  { bamCoverage --version 2>&1 || true; } | tail -1
  echo "python $(python -c 'import sys, numpy, pysam; print(sys.version.split()[0], "numpy", numpy.__version__, "pysam", pysam.__version__)')"
  echo "THREADS $THREADS"; echo "JOBS $JOBS"; echo "threads_per_job $TPJ"
  echo "mapping bowtie2 --end-to-end (default sensitivity); samtools view -q 10 -F 0x904; samtools markdup -s (mark only); no read groups"
  echo "fraglen max_shift 1500 MIN_FRAG ${MIN_FRAG:-80} SEARCH_MAX ${SEARCH_MAX:-600} BG_FROM ${BG_FROM:-1000} MIN_NSC ${MIN_NSC:-1.02} MIN_PROM ${MIN_PROM:-0.10} MIN_PROM_Z ${MIN_PROM_Z:-8} MIN_Z ${MIN_Z:-5} MIN_MAPQ ${MIN_MAPQ:-10}"
  echo "FRAGLEN ${FRAGLEN:-unset}"; echo "extend_used $EXT ($src)"
  echo "bamCoverage --binSize $BW_BINSIZE --normalizeUsing CPM --extendReads $EXT --samFlagExclude 1024 --minMappingQuality 10"
  echo "input_libraries ${INPUTS[*]:-none}"
  echo "libraries ${LIBS[*]}"
} > "$RES/run_metadata.txt.tmp"
mv "$RES/run_metadata.txt.tmp" "$RES/run_metadata.txt"
column -t "$RES/mapping_summary.tsv" >&2 || true
log "08 done: $W/bam, $W/bw, $FL"
