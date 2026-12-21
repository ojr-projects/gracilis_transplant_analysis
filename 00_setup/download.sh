#!/usr/bin/env bash
# Genome (NCBI) and reads (ENA, HTTPS) for the whole project.
#     bash 00_setup/download.sh               # genome + all reads
#     bash 00_setup/download.sh genome RNA    # any of: genome RNA miRNA MeDIP
# Env: JOBS (parallel downloads, default 8; ENA drops connections at 16).
# Outputs (docs/INTERFACES.md):
#   $GRAC_DATA/genome/genome.fa(.fai)  headers cut to the accession
#   $GRAC_DATA/reads/raw/{run}_1.fastq.gz, {run}_2.fastq.gz (paired) or {run}.fastq.gz (MeDIP)
#   miRNA: read 1 only (_2 is never downloaded).
# Every file is MD5-checked against the sample sheet's fastq_md5 column; a verified file
# gets a marker in reads/raw/.md5ok/ (a "<file>.ok" next to it also counts) and is skipped on re-runs. Partial files resume (curl -C -);
# a .part that is already complete (MD5 matches) is moved into place without contacting ENA.
# Genome: MD5-checked against NCBI's md5checksums.txt (same FTP directory) and gzip -t before
# it is moved into place. If genome.sm.fa is absent and genome.fa is already soft-masked
# (>= 10% lower case; the GenBank assembly is, ~38%), genome.sm.fa is made a symlink to
# genome.fa and the provenance written to 00_setup/results/mask_summary.txt; otherwise
# genome.sm.fa is left for mask.sh (Red).
# Needs only curl/md5sum/awk; the faidx step waits for the `map` env if bootstrap is still running.
set -euo pipefail
source "$(dirname "$0")/lib.sh"
JOBS=${JOBS:-8}   # ENA drops connections at 16
GENOME_URL=https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/056/882/515/GCA_056882515.1_AgraXX_Gv1_190317/GCA_056882515.1_AgraXX_Gv1_190317_genomic.fna.gz
WHAT=("$@"); [ ${#WHAT[@]} -eq 0 ] && WHAT=(genome RNA miRNA MeDIP)
mkdir -p "$GRAC_DATA/genome" "$RAW/.md5ok" "$GRAC_WORK/logs"
jobs_file=$(mktemp "$GRAC_WORK/logs/download_jobs.XXXXXX.tsv")
trap 'rm -f "$jobs_file"' EXIT

fetch() {   # fetch <url> <md5> <dest>: resumable download + MD5 check, 2 full tries
  local url=$1 md5=$2 dest=$3 ok try a
  local mark="$(dirname "$dest")/.md5ok/$(basename "$dest")"
  # done if verified before: our marker, or a "<file>.ok" marker from the manual first download
  { [ -e "$mark" ] || [ -e "$dest.ok" ]; } && [ -s "$dest" ] && return 0
  # a complete .part from an interrupted run: curl -C - would get HTTP 416 and loop on retries
  if [ -s "$dest.part" ] && [ "$(md5sum < "$dest.part" | cut -d' ' -f1)" = "$md5" ]; then
    mv "$dest.part" "$dest"; touch "$mark"; log "ok   $(basename "$dest") (complete .part)"; return 0
  fi
  for try in 1 2; do
    ok=0
    for a in 1 2 3 4 5 6 7 8; do   # ENA drops connections mid-file (curl 56); resume
      if curl -fsS -L -C - --retry 3 --retry-delay 5 --connect-timeout 30 -o "$dest.part" "$url"; then ok=1; break; fi
      sleep $((a * 5))
    done
    if [ $ok -eq 1 ] && [ "$(md5sum < "$dest.part" | cut -d' ' -f1)" = "$md5" ]; then
      mv "$dest.part" "$dest"; touch "$mark"; log "ok   $(basename "$dest")"; return 0
    fi
    log "retry $(basename "$dest") (download failed or MD5 mismatch)"; rm -f "$dest.part"
  done
  log "FAIL $(basename "$dest")"; return 1
}
export -f fetch

for w in "${WHAT[@]}"; do
  case $w in
    genome)
      if [ ! -s "$GENOME" ]; then
        log "genome"
        gz="$GRAC_DATA/genome/genomic.fna.gz"
        if [ ! -s "$gz" ]; then
          want=$(curl -fsS -L --retry 5 "${GENOME_URL%/*}/md5checksums.txt" \
                 | awk -v f="${GENOME_URL##*/}" '{sub(/^\.\//, "", $2)} $2 == f {print $1}')
          [ -n "$want" ] || die "no MD5 for ${GENOME_URL##*/} in NCBI md5checksums.txt"
          if ! { [ -s "$gz.part" ] && [ "$(md5sum < "$gz.part" | cut -d' ' -f1)" = "$want" ]; }; then
            curl -fsS -L --retry 5 -C - -o "$gz.part" "$GENOME_URL" \
              || { rm -f "$gz.part"; die "genome download failed; re-run"; }
          fi
          got=$(md5sum < "$gz.part" | cut -d' ' -f1)
          if [ "$got" != "$want" ] || ! gzip -t "$gz.part"; then
            rm -f "$gz.part"; die "genome download corrupt (MD5 $got, NCBI $want); .part removed, re-run"
          fi
          mv "$gz.part" "$gz"
        fi
        # ">JBTVQG010000001.1 Amynthas gracilis ..." -> ">JBTVQG010000001.1"
        zcat "$gz" | awk '/^>/ {print $1; next} {print}' > "$GENOME.tmp"
        mv "$GENOME.tmp" "$GENOME"
      fi
      # soft-masked genome: reuse the submitter's masking when genome.fa already carries it
      SM="$GRAC_DATA/genome/genome.sm.fa"
      if [ -s "$GENOME" ] && [ ! -e "$SM" ] && [ ! -L "$SM" ]; then
        # (all stdout here would land in the job file: keep it silent)
        nall=$(grep -v '^>' "$GENOME" | tr -d '\n' | wc -c)
        nlow=$(grep -v '^>' "$GENOME" | tr -cd 'acgtn' | wc -c)
        frac=$(awk -v l="$nlow" -v a="$nall" 'BEGIN {printf "%.4f", (a > 0 ? l / a : 0)}')
        if awk -v f="$frac" 'BEGIN {exit !(f >= 0.10)}'; then
          ln -s genome.fa "$SM"
          mkdir -p "$GRAC_REPO/00_setup/results"
          printf 'genome.sm.fa -> genome.fa: soft-masking from the GenBank submitter used as is (Red not run)\nsoft-masked fraction\t%s\t(lower-case acgtn / all bases, %s / %s)\n' \
            "$frac" "$nlow" "$nall" > "$GRAC_REPO/00_setup/results/mask_summary.txt.tmp"
          mv "$GRAC_REPO/00_setup/results/mask_summary.txt.tmp" "$GRAC_REPO/00_setup/results/mask_summary.txt"
          log "genome.fa is soft-masked ($frac lower case): genome.sm.fa -> genome.fa"
        else
          log "genome.fa has $frac lower case: run 00_setup/mask.sh to make genome.sm.fa"
        fi
      fi ;;
    RNA|miRNA|MeDIP)
      # one job line per file: url md5 dest
      sheet_rows "$w" assay,fastq_urls,fastq_md5 | while IFS=$'\t' read -r assay urls md5s; do
        IFS=';' read -ra U <<< "$urls"; IFS=';' read -ra M <<< "$md5s"
        [ ${#U[@]} -eq ${#M[@]} ] || die "url/md5 count mismatch: $urls"
        for i in "${!U[@]}"; do
          f=$(basename "${U[$i]}")
          [ "$assay" = miRNA ] && [[ $f == *_2.fastq.gz ]] && continue
          printf '%s\t%s\t%s\n' "${U[$i]}" "${M[$i]}" "$RAW/$f"
        done
      done ;;
    *) die "unknown target '$w' (genome RNA miRNA MeDIP)" ;;
  esac
done > "$jobs_file"

n=$(wc -l < "$jobs_file")
if [ "$n" -gt 0 ]; then
  log "downloading $n read files, $JOBS at a time"
  # shellcheck disable=SC2016
  tr '\t' '\n' < "$jobs_file" \
    | xargs -r -d '\n' -n 3 -P "$JOBS" bash -c 'set -euo pipefail; fetch "$1" "$2" "$3"' _ \
    || die "some downloads failed; re-run to resume"
fi

if [ -s "$GENOME" ] && [ ! -s "$GENOME.fai" ]; then
  wait_env map
  mrun map samtools faidx "$GENOME"
  log "genome: $(wc -l < "$GENOME.fai") sequences, $(awk '{s+=$2} END {print s}' "$GENOME.fai") bp"
fi
log "download done"
