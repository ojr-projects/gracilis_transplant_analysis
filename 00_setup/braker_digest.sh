#!/usr/bin/env bash
# Record the BRAKER3 Docker image digest in 00_setup/envs/lock/versions.txt.
#     bash 00_setup/braker_digest.sh
# Re-runnable: replaces any earlier "braker3_image" line. Never pulls; if the image is not
# present yet (bootstrap.sh pulls it in the background) it says so and exits 0.
set -euo pipefail
source "$(dirname "$0")/lib.sh"
V="$GRAC_REPO/00_setup/envs/lock/versions.txt"
IMG=${BRAKER_IMAGE:-teambraker/braker3:latest}
mkdir -p "$(dirname "$V")"
dig=$(sudo docker image inspect --format '{{index .RepoDigests 0}}' "$IMG" 2>/dev/null || true)
if [ -z "$dig" ]; then
  log "$IMG not present (pull still running or failed? see $GRAC_WORK/logs/docker_pull.log); nothing recorded"
  exit 0
fi
touch "$V"
{ grep -v '^braker3_image ' "$V" || true; echo "braker3_image $IMG $dig"; } > "$V.tmp"
mv "$V.tmp" "$V"
log "recorded $dig"
