#!/usr/bin/env bash
# bowtie2 mapping of the MeDIP IP libraries and the gDNA input (single-end ~49 bp).
#     bash 08_MeDIP_mapping/run.sh
# Env: THREADS (total, default 40), JOBS (libraries at once, default 5),
#      BW_BINSIZE (bamCoverage bin, default 1 bp: stage 09 bins can be ~2 bp),
#      FRAGLEN (force the extension length; default: median IP estimate, fallback 200).
# Steps (each skipped when its output exists):
#   1. bowtie2 index of genome.fa                                  $GRAC_WORK/08/bt2/genome
#   2. per library: bowtie2 --end-to-end (default sensitivity), MAPQ >= 10, sort,
#      samtools markdup (marks, does not remove)                   $GRAC_WORK/08/bam/{library}.bam(.bai)
#   3. strand cross-correlation fragment length per library (fraglen.py)
#        -> $GRAC_WORK/08/fragment_length.tsv; ONE common extension length (median of the
#           IP libraries' "ok" estimates, else 200) is used for every library, column extend_used
#   4. CPM bigWig of reads extended to that length, duplicates excluded
#        $GRAC_WORK/08/bw/{library}.cpm.bw
#   5. 08_MeDIP_mapping/results/mapping_summary.tsv, fragment_length.tsv (copy), cc curves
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
for l in "${LIBS[@]}"; do [ -s "$TRIM/${l}_R1.fastq.gz" ] || die "missing $TRIM/${l}_R1.fastq.gz (00_setup/trim.sh MeDIP)"; done

# 1. index
if [ ! -s "$W/bt2/genome.1.bt2" ] && [ ! -s "$W/bt2/genome.1.bt2l" ]; then
  log "bowtie2-build ($THREADS threads)"
  bowtie2-build --threads "$THREADS" "$GENOME" "$W/bt2/tmp_genome" > "$W/logs/bt2_build.log" 2>&1
  for f in "$W"/bt2/tmp_genome.*; do mv "$f" "${f/tmp_genome/genome}"; done
fi

# 2. map, filter, sort, mark duplicates
map_one() {
  local l=$1 b="$W/bam/$1.bam"
  [ -s "$b.bai" ] && return 0
  bowtie2 --end-to-end -p "$TPJ" -x "$W/bt2/genome" -U "$TRIM/${l}_R1.fastq.gz" 2> "$W/logs/$l.bowtie2.log" \
    | samtools view -u -q 10 -F 0x904 - \
    | samtools sort -@ 4 -m 2G -T "$W/bam/$l.sorttmp" -u - \
    | samtools markdup -@ 4 -s -f "$W/logs/$l.markdup.txt" - "$b.tmp.bam"
  mv "$b.tmp.bam" "$b"
  samtools index "$b"
  samtools flagstat "$b" > "$W/logs/$l.flagstat.txt"
  log "mapped $l"
}
export -f map_one
log "mapping ${#LIBS[@]} libraries, $JOBS x $TPJ threads"
printf '%s\n' "${LIBS[@]}" | xargs -r -P "$JOBS" -I{} bash -c 'set -euo pipefail; map_one "$1"' _ {}

# 3. fragment length
FL="$W/fragment_length.tsv"
if [ ! -s "$FL" ]; then
  log "strand cross-correlation"
  printf '%s\n' "${LIBS[@]}" | xargs -r -P "$JOBS" -I{} bash -c \
    'CC_CURVE="$W/logs/$1.cc.tsv" python -I "$HERE/fraglen.py" "$W/bam/$1.bam" > "$W/logs/$1.fraglen"' _ {}
  med=$(for l in "${LIBS[@]}"; do [ "$l" = MeDIP_Input ] || cat "$W/logs/$l.fraglen"; done \
        | awk '$10 == "ok" {print $2}' | sort -n | awk '{a[NR] = $1} END {if (NR) print a[int((NR + 1) / 2)]; else print 200}')
  ext=${FRAGLEN:-$med}
  { printf 'library\tfraglen_est\tphantom_peak\tcc_frag\tcc_phantom\tcc_min\tnsc\trsc\treads\tflag\textend_used\n'
    for l in "${LIBS[@]}"; do printf '%s\t%s\n' "$(cat "$W/logs/$l.fraglen")" "$ext"; done; } > "$FL.tmp"
  mv "$FL.tmp" "$FL"
fi
cp "$FL" "$RES/fragment_length.tsv"
for l in "${LIBS[@]}"; do [ -s "$W/logs/$l.cc.tsv" ] && gzip -c "$W/logs/$l.cc.tsv" > "$RES/cc/$l.cc.tsv.gz"; done
EXT=$(awk -F'\t' 'NR == 2 {print $NF}' "$FL")
export EXT
log "extending reads to $EXT bp"

# 4. CPM bigWigs
bw_one() {
  local l=$1 o="$W/bw/$1.cpm.bw"
  [ -s "$o" ] && return 0
  bamCoverage -b "$W/bam/$l.bam" -o "$o.tmp.bw" -p "$TPJ" --binSize "$BW_BINSIZE" \
    --normalizeUsing CPM --extendReads "$EXT" --samFlagExclude 1024 --minMappingQuality 10 \
    > "$W/logs/$l.bamCoverage.log" 2>&1
  mv "$o.tmp.bw" "$o"
  log "bigwig $l"
}
export -f bw_one
printf '%s\n' "${LIBS[@]}" | xargs -r -P "$JOBS" -I{} bash -c 'set -euo pipefail; bw_one "$1"' _ {}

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
} > "$RES/mapping_summary.tsv"
column -t "$RES/mapping_summary.tsv" >&2
log "08 done: $W/bam, $W/bw, $FL"
