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
# gets a marker in reads/raw/.md5ok/ (a "<file>.ok" next to it also counts) and is skipped on re-runs. Partial files resume (curl -C -).
# Needs only curl/md5sum/awk; the faidx step waits for the `map` env if bootstrap is still running.
set -euo pipefail
source "$(dirname "$0")/lib.sh"
JOBS=${JOBS:-8}   # ENA drops connections at 16
GENOME_URL=https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/056/882/515/GCA_056882515.1_AgraXX_Gv1_190317/GCA_056882515.1_AgraXX_Gv1_190317_genomic.fna.gz
WHAT=("$@"); [ ${#WHAT[@]} -eq 0 ] && WHAT=(genome RNA miRNA MeDIP)
mkdir -p "$GRAC_DATA/genome" "$RAW/.md5ok" "$GRAC_WORK/logs"

fetch() {   # fetch <url> <md5> <dest>: resumable download + MD5 check, 2 full tries
  local url=$1 md5=$2 dest=$3 ok try a
  local mark="$(dirname "$dest")/.md5ok/$(basename "$dest")"
  # done if verified before: our marker, or a "<file>.ok" marker from the manual first download
  { [ -e "$mark" ] || [ -e "$dest.ok" ]; } && [ -s "$dest" ] && return 0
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
        curl -fsS -L --retry 5 -C - -o "$GRAC_DATA/genome/genomic.fna.gz.part" "$GENOME_URL"
        mv "$GRAC_DATA/genome/genomic.fna.gz.part" "$GRAC_DATA/genome/genomic.fna.gz"
        gzip -t "$GRAC_DATA/genome/genomic.fna.gz"
        # ">JBTVQG010000001.1 Amynthas gracilis ..." -> ">JBTVQG010000001.1"
        zcat "$GRAC_DATA/genome/genomic.fna.gz" | awk '/^>/ {print $1; next} {print}' > "$GENOME.tmp"
        mv "$GENOME.tmp" "$GENOME"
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
done > "$GRAC_WORK/logs/download_jobs.tsv"

n=$(wc -l < "$GRAC_WORK/logs/download_jobs.tsv")
if [ "$n" -gt 0 ]; then
  log "downloading $n read files, $JOBS at a time"
  # shellcheck disable=SC2016
  tr '\t' '\n' < "$GRAC_WORK/logs/download_jobs.tsv" \
    | xargs -r -d '\n' -n 3 -P "$JOBS" bash -c 'set -euo pipefail; fetch "$1" "$2" "$3"' _ \
    || die "some downloads failed; re-run to resume"
fi

if [ -s "$GENOME" ] && [ ! -s "$GENOME.fai" ]; then
  wait_env map
  mrun map samtools faidx "$GENOME"
  log "genome: $(wc -l < "$GENOME.fai") sequences, $(awk '{s+=$2} END {print s}' "$GENOME.fai") bp"
fi
log "download done"
