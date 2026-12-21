#!/usr/bin/env bash
# Stage 02b: BRAKER3 (GeneMark-ETP + AUGUSTUS, RNA-seq + protein evidence) in Docker.
#
#   bash 02_gene_calling/braker3.sh fetch   # protein evidence only (start this early: ~12 GB download)
#   bash 02_gene_calling/braker3.sh         # fetch if needed, then run BRAKER3
#   bash 02_gene_calling/braker3.sh verify  # only check the downloaded Ensembl proteomes against
#                                           # Ensembl's md5sum.txt (exit 1 on mismatch); changes nothing
#
# Launch in tmux (BRAKER3 takes hours):
#   tmux new -d -s braker 'bash ~/gracilis_transplant_analysis/02_gene_calling/braker3.sh 2>&1 | tee -a ~/work/logs/02_braker3.log'
#
# Inputs:  $GRAC_DATA/genome/genome.sm.fa (soft-masked), $GRAC_WORK/01/merged.bam (STAR, XS tags)
# Output:  $GRAC_WORK/02/braker/braker.gtf (+ braker.aa, braker.codingseq, braker.log)
#
# Re-launchable: downloads resume (curl -C -) and are checked (Ensembl: md5 against the
# directory's md5sum.txt, required unless ALLOW_NO_MD5=1; OrthoDB: gzip -t); protein file
# built once.
# BRAKER3 itself cannot resume a half-finished run, so if braker.gtf is missing and no
# container is running, the old working dir is moved to braker.failed.<time> and the
# run starts again. If braker.gtf exists the script does nothing.
#
# Docker gotchas handled here:
#   - AUGUSTUS config must be writable: copied out of the image to $W/augustus_config and
#     passed via AUGUSTUS_CONFIG_PATH + --AUGUSTUS_CONFIG_PATH.
#   - Runs as the calling user (--user uid:gid) so outputs are not root-owned; HOME is set
#     to a writable dir inside the mount. (On the Ubuntu AMI uid 1000 = the image's jovyan.)
#   - GeneMark-ETP in the braker3 image needs no licence key; if the image carries a
#     legacy ~/.gm_key it is copied into the new HOME anyway.
#   - Only paths under the mounts are visible: the soft-masked genome is copied into $W/in,
#     the BAM directory is mounted at /in/bam (symlinks are resolved first).
#   - `docker` falls back to `sudo docker` until the docker group membership is active.
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$HERE/../00_setup/lib.sh"

MODE=${1:-run}
BRAKER_THREADS=${BRAKER_THREADS:-${THREADS:-48}}
IMAGE=${BRAKER_IMAGE:-teambraker/braker3:latest}
SPECIES=${BRAKER_SPECIES:-Amynthas_gracilis_grac02}
W="$GRAC_WORK/02"
P="$W/proteins"
mkdir -p "$P" "$W/in" "$W/home" "$GRAC_WORK/logs"

# ---- protein evidence -------------------------------------------------------------------
# OrthoDB v12 Metazoa partition, as prepared by the BRAKER authors. Verified 2026-12-21:
# https://bioinf.uni-greifswald.de/bioinf/partitioned_odb12/Metazoa.fa.gz (12.3 GB gzipped).
# (The /bbr/partitioned_odb12/ path in older notes returns 404.)
ODB_URL=${ODB_URL:-https://bioinf.uni-greifswald.de/bioinf/partitioned_odb12/Metazoa.fa.gz}
ENS=https://ftp.ensembl.org/pub/rapid-release/species
LRUB_URL=${LRUB_URL:-$ENS/Lumbricus_rubellus/GCA_945859605.1/ensembl/geneset/2023_03/Lumbricus_rubellus-GCA_945859605.1-2023_03-pep.fa.gz}
LTER_URL=${LTER_URL:-$ENS/Lumbricus_terrestris/GCA_949752735.1/ensembl/geneset/2023_11/Lumbricus_terrestris-GCA_949752735.1-2023_11-pep.fa.gz}

fetch() {  # fetch <url> <dest>: resumable, with retries
  local url=$1 dest=$2
  [ -s "$dest" ] && [ ! -e "$dest.partial" ] && return 0
  touch "$dest.partial"
  if ! curl -fL --retry 10 --retry-delay 10 --retry-all-errors -C - -o "$dest" "$url"; then
    # resuming a file that is already complete fails (HTTP 416): accept it if it is a valid
    # gzip, otherwise start once more from scratch
    if [ -s "$dest" ] && gzip -t "$dest" 2> /dev/null; then
      log "resume of $(basename "$dest") failed but the file is complete"
    else
      log "resume of $(basename "$dest") failed; downloading again from scratch"
      rm -f "$dest"
      curl -fL --retry 10 --retry-delay 10 --retry-all-errors -o "$dest" "$url"
    fi
  fi
  rm -f "$dest.partial"
}

ensembl_md5() {  # ensembl_md5 <url> <file> [verify]: check against the md5sum.txt of the URL's dir
  # The checksum file lists the REMOTE file name (basename of the URL), not our local name.
  # Without 'verify' a mismatching file is deleted so a re-run fetches it again.
  local url=$1 f=$2 mode=${3:-} dir n sums want got
  dir=${url%/*}; n=$(basename "$url")
  sums=$(curl -fsL --retry 5 "$dir/md5sum.txt" || true)
  want=$(awk -v n="$n" '$2 == n || $NF == n {print $1}' <<< "$sums" | head -1)
  if [ -z "$want" ]; then
    [ "${ALLOW_NO_MD5:-0}" = 1 ] || die "no md5 for $n in $dir/md5sum.txt (set ALLOW_NO_MD5=1 to accept gzip -t only)"
    log "no md5 listed for $n; ALLOW_NO_MD5=1: gzip test only"; gzip -t "$f"; return
  fi
  got=$(md5sum "$f" | cut -d' ' -f1)
  if [ "$want" = "$got" ]; then
    log "md5 OK: $(basename "$f") = $n ($got)"
    return 0
  fi
  [ "$mode" = verify ] && die "md5 MISMATCH: $f (have $got, Ensembl lists $want for $n)"
  rm -f "$f"; die "md5 mismatch for $f (deleted; re-run)"
}

if [ "$MODE" = verify ]; then
  for pair in "$LRUB_URL|$P/Lrub.pep.fa.gz" "$LTER_URL|$P/Lter.pep.fa.gz"; do
    [ -s "${pair#*|}" ] || die "missing ${pair#*|}"
    ensembl_md5 "${pair%%|*}" "${pair#*|}" verify
  done
  [ -s "$P/proteins.fa" ] && log "proteins.fa: md5 $(md5sum "$P/proteins.fa" | cut -d' ' -f1), $(grep -c '^>' "$P/proteins.fa") sequences"
  log "verify: Ensembl proteomes match Ensembl's checksums"
  exit 0
fi

build_proteins() {
  [ -s "$P/proteins.fa" ] && return 0
  log "fetching protein evidence into $P"
  fetch "$LRUB_URL" "$P/Lrub.pep.fa.gz" & a=$!
  fetch "$LTER_URL" "$P/Lter.pep.fa.gz" & b=$!
  # never leave the background downloads running if anything below fails
  trap 'pkill -P $a 2> /dev/null; pkill -P $b 2> /dev/null; kill $a $b 2> /dev/null || true' EXIT
  fetch "$ODB_URL" "$P/odb12_Metazoa.fa.gz"
  wait $a || die "download of $LRUB_URL failed"
  wait $b || die "download of $LTER_URL failed"
  trap - EXIT
  ensembl_md5 "$LRUB_URL" "$P/Lrub.pep.fa.gz"
  ensembl_md5 "$LTER_URL" "$P/Lter.pep.fa.gz"
  local Z=gzip; command -v pigz > /dev/null && Z=pigz
  log "testing OrthoDB archive"
  $Z -t "$P/odb12_Metazoa.fa.gz" || { rm -f "$P/odb12_Metazoa.fa.gz"; die "OrthoDB download corrupt (deleted; re-run)"; }
  log "building $P/proteins.fa"
  {
    $Z -dc "$P/odb12_Metazoa.fa.gz"
    # Ensembl: keep the protein id only (prefixed by species), drop stop '*' and '.'
    for sp in Lrub Lter; do
      $Z -dc "$P/$sp.pep.fa.gz" | awk -v sp="$sp" '
        /^>/ { split(substr($1, 2), a, " "); print ">" sp "_" a[1]; next }
        { gsub(/[*.]/, ""); print }'
    done
  } > "$P/proteins.tmp.fa"
  mv "$P/proteins.tmp.fa" "$P/proteins.fa"
  log "proteins.fa: $(grep -c '^>' "$P/proteins.fa") sequences"
  # the 12 GB archive is no longer needed (set KEEP_ODB=1 to keep it)
  [ "${KEEP_ODB:-0}" = 1 ] || rm -f "$P/odb12_Metazoa.fa.gz"
}

build_proteins
[ "$MODE" = fetch ] && { log "protein evidence ready"; exit 0; }

# ---- BRAKER3 ------------------------------------------------------------------------------
if [ -s "$W/braker/braker.gtf" ]; then
  log "BRAKER3 already finished: $W/braker/braker.gtf"; exit 0
fi

DOCKER="docker"
docker info > /dev/null 2>&1 || DOCKER="sudo docker"
$DOCKER image inspect "$IMAGE" > /dev/null 2>&1 || { log "pulling $IMAGE"; $DOCKER pull "$IMAGE"; }
if [ -n "$($DOCKER ps -q -f name=^braker3_grac$)" ]; then
  die "a braker3_grac container is already running (docker logs -f braker3_grac)"
fi

SM="$GRAC_DATA/genome/genome.sm.fa"
BAM="$(readlink -f "$GRAC_WORK/01/merged.bam")"
[ -s "$SM" ] || die "missing $SM"
[ -s "$BAM" ] || die "missing $GRAC_WORK/01/merged.bam"
[ -s "$BAM.bai" ] || [ -s "${BAM%.bam}.bai" ] || log "warning: no index next to $BAM"
# (re)copy the genome when missing or different from $SM (a replaced genome is picked up)
if [ ! -s "$W/in/genome.sm.fa" ] || ! cmp -s "$SM" "$W/in/genome.sm.fa"; then
  cp "$SM" "$W/in/genome.sm.tmp.fa"; mv "$W/in/genome.sm.tmp.fa" "$W/in/genome.sm.fa"
fi

if [ -e "$W/braker" ]; then
  old="$W/braker.failed.$(date +%Y%m%d_%H%M%S)"
  log "previous unfinished run found; moving it to $old and restarting"
  mv "$W/braker" "$old"
fi
# fresh writable AUGUSTUS config from the image (also drops a half-trained species)
rm -rf "$W/augustus_config"
$DOCKER run --rm --user "$(id -u):$(id -g)" -v "$W":/work "$IMAGE" \
  bash -c 'cp -r "${AUGUSTUS_CONFIG_PATH:-/opt/Augustus/config}" /work/augustus_config'
[ -d "$W/augustus_config/species" ] || die "could not copy AUGUSTUS config out of $IMAGE"

{
  echo "image: $IMAGE $($DOCKER image inspect --format '{{.Id}}' "$IMAGE")"
  $DOCKER run --rm "$IMAGE" braker.pl --version 2>&1 | tail -1 | sed 's/^/braker.pl: /'
} | tee "$W/braker_version.txt"

log "starting BRAKER3: $BRAKER_THREADS threads, species $SPECIES"
start=$(date +%s)
$DOCKER run --rm --name braker3_grac --user "$(id -u):$(id -g)" \
  -v "$W":/work -v "$(dirname "$BAM")":/in/bam \
  -e HOME=/work/home -e AUGUSTUS_CONFIG_PATH=/work/augustus_config -w /work \
  "$IMAGE" bash -c "
    set -e
    for k in /home/jovyan/.gm_key /root/.gm_key; do [ -r \$k ] && cp \$k \$HOME/ || true; done
    braker.pl --genome=/work/in/genome.sm.fa --softmasking \
      --bam=/in/bam/$(basename "$BAM") --prot_seq=/work/proteins/proteins.fa \
      --species=$SPECIES --AUGUSTUS_CONFIG_PATH=/work/augustus_config \
      --threads=$BRAKER_THREADS --workingdir=/work/braker
  " > "$W/braker3.docker.log" 2>&1 || die "BRAKER3 failed; see $W/braker3.docker.log and $W/braker/braker.log"

[ -s "$W/braker/braker.gtf" ] || die "BRAKER3 exited without braker.gtf; see $W/braker/braker.log"
log "BRAKER3 done in $(( ($(date +%s) - start) / 60 )) min: $(awk -F'\t' '$3=="gene"' "$W/braker/braker.gtf" | wc -l) genes"
log "next: bash 02_gene_calling/finalize_braker.sh"
